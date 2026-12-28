//! Reference FASTA access for `-r` (docs/design.md §11).
//!
//! Sequences are read through the FASTA index (`.fai`, plus `.gzi` for bgzip) in small fixed-size
//! blocks kept in a cache of bounded size. Memory stays bounded for sorted and unsorted input, and
//! no whole chromosome or genome is loaded. Blocks are small because unsorted input misses the
//! cache on nearly every read once the reference is larger than the cache, and each miss reads a
//! whole block (#139).
//!
//! CRAM decoding is the exception: the header's `M5` checksums, and noodles for slices with several
//! reference sequences, need each sequence whole, so [`Reference::cram_batch`] loads whole
//! sequences and clears them as the input moves on.

use std::collections::HashMap;
use std::fs::File;
use std::io;
use std::path::Path;
use std::sync::{Arc, Mutex, RwLock};

use noodles::core::Region;
use noodles::fasta;
use noodles::fasta::repository::Sequence;

/// Bases per cached block.
const BLOCK: usize = 1 << 12;
/// Blocks kept (64 MiB of sequence).
const CACHED_BLOCKS: usize = (64 << 20) / BLOCK;

pub struct Reference {
    reader: fasta::io::IndexedReader<fasta::io::BufReader<File>>,
    /// Sequence name and length, in index order.
    sequences: Vec<(String, usize)>,
    /// Sequence index by name, shared with the CRAM loader (#118).
    ids: Arc<Ids>,
    /// Slot of each cached block, by (sequence index, block number).
    blocks: HashMap<(usize, usize), usize>,
    slots: Vec<Slot>,
    /// Most blocks kept: [`CACHED_BLOCKS`], fewer in tests.
    capacity: usize,
    /// Next slot to look at for eviction.
    hand: usize,
    /// Set when decoding CRAM.
    cram: Option<CramCache>,
}

/// Whole sequences cached for CRAM decoding before the cache is cleared at the next change of
/// reference sequence (256 Mi bases; the longest human chromosome has 249 Mi).
const CRAM_CACHED_BASES: usize = 1 << 28;

struct CramCache {
    sequences: Arc<WholeSequences>,
    /// `sequences`, as noodles takes it.
    repository: fasta::Repository,
    last: Option<usize>,
}

/// The whole sequences loaded for CRAM decoding, by name. noodles' repository does not cache (it
/// did before noodles-fasta 0.71), and asks for a sequence once per slice or more often.
struct WholeSequences {
    cached: RwLock<Cached>,
    /// Held while a sequence is read, so that threads missing the same one load it once. The
    /// cache is not locked meanwhile, and threads that need only cached sequences keep going.
    loader: Mutex<Loader>,
}

#[derive(Default)]
struct Cached {
    by_name: HashMap<Vec<u8>, Sequence>,
    /// Bases in `by_name`.
    bases: usize,
}

impl WholeSequences {
    fn get(&self, name: &[u8]) -> Option<Sequence> {
        self.cached.read().unwrap().by_name.get(name).cloned()
    }

    /// The named sequence, from the cache or else read by `load`, and whether it was read.
    fn get_or_load(
        &self,
        name: &[u8],
        load: impl FnOnce(&mut Loader) -> io::Result<Vec<u8>>,
    ) -> io::Result<(Sequence, bool)> {
        if let Some(sequence) = self.get(name) {
            return Ok((sequence, false));
        }
        let mut loader = self.loader.lock().unwrap();
        // Another thread may have loaded it while this one waited.
        if let Some(sequence) = self.get(name) {
            return Ok((sequence, false));
        }
        let sequence = Sequence::from(load(&mut loader)?);
        let mut cached = self.cached.write().unwrap();
        cached.bases += sequence.len();
        cached.by_name.insert(name.to_vec(), sequence.clone());
        Ok((sequence, true))
    }
}

/// The repository's adapter. [`Reference::cram_batch`] loads most sequences beforehand; the rest
/// (of containers with several reference sequences) are loaded, and checked, when first asked for.
struct Adapter(Arc<WholeSequences>);

impl fasta::repository::Adapter for Adapter {
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        let (sequence, _) = self.0.get_or_load(name, |loader| loader.load(name))?;
        Ok(Some(sequence))
    }
}

/// A cached block. `used` is set on each use and cleared as the eviction hand passes: a block is
/// evicted when the hand finds it unused since its last pass (the clock algorithm, an
/// approximation of least recently used in constant time per use).
struct Slot {
    key: (usize, usize),
    bases: Vec<u8>,
    used: bool,
}

/// Reads whole sequences, uppercased as htslib does when it decodes CRAM. Otherwise read bases
/// copied from a soft-masked reference would come out in lowercase.
struct Loader {
    reader: fasta::io::IndexedReader<fasta::io::BufReader<File>>,
    /// The FASTA itself when it is not compressed: sequences are then read in one piece at their
    /// index offsets, which is several times faster than noodles' line-by-line reader.
    plain: Option<File>,
    /// The header's `M5` checksums (lowercase hex) by sequence name. noodles checks a slice
    /// against its reference only when the slice has one reference sequence; multi-reference
    /// slices carry no checksum, so each whole sequence is checked here when it is loaded.
    md5: Md5s,
    /// Index positions by sequence name, so a sequence is looked up rather than found by scanning
    /// the index (#118).
    ids: Arc<Ids>,
}

type Md5s = HashMap<Vec<u8>, String>;
type Ids = HashMap<String, usize>;

/// The header's `M5` checksums (lowercase hex) by sequence name.
fn md5s(header: &noodles::sam::Header) -> Md5s {
    use noodles::sam::header::record::value::map::reference_sequence::tag::MD5_CHECKSUM;
    header
        .reference_sequences()
        .iter()
        .filter_map(|(name, seq)| {
            let m5 = seq.other_fields().get(&MD5_CHECKSUM)?;
            Some((name.to_vec(), m5.to_string().to_ascii_lowercase()))
        })
        .collect()
}

impl Loader {
    fn open(path: &Path, md5: Md5s, ids: Arc<Ids>) -> io::Result<Self> {
        use std::io::Read;
        let mut plain = File::open(path)?;
        let mut magic = [0u8; 2];
        let compressed = plain.read(&mut magic)? == 2 && magic == [0x1f, 0x8b];
        Ok(Loader {
            reader: fasta::io::indexed_reader::Builder::default().build_from_path(path)?,
            plain: (!compressed).then_some(plain),
            md5,
            ids,
        })
    }

    /// Read and check a whole sequence (see [`Loader::read`] and [`check_md5`]).
    fn load(&mut self, name: &[u8]) -> io::Result<Vec<u8>> {
        let bases = self.read(name)?;
        if let Some(expected) = self.md5.get(name) {
            check_md5(name, &bases, expected)?;
        }
        Ok(bases)
    }

    /// Read a whole sequence, uppercased, without checking it.
    fn read(&mut self, name: &[u8]) -> io::Result<Vec<u8>> {
        let index: &[fasta::fai::Record] = self.reader.index().as_ref();
        let record = std::str::from_utf8(name)
            .ok()
            .and_then(|name| self.ids.get(name))
            .map(|&i| index[i].clone());
        let Some(record) = record else {
            // Not in the index: noodles' error names the sequence.
            return self
                .reader
                .query(&Region::new(name, ..))
                .map(|record| record.sequence().as_ref().to_ascii_uppercase());
        };
        let len = record.length() as usize;
        let mut bases = match &mut self.plain {
            Some(file) => read_checked(file, &record, 0, len)?,
            None => read_checked(self.reader.get_mut(), &record, 0, len)?,
        };
        bases.make_ascii_uppercase();
        Ok(bases)
    }
}

/// Check an uppercased sequence against the CRAM header's `M5` (lowercase hex).
fn check_md5(name: &[u8], bases: &[u8], expected: &str) -> io::Result<()> {
    use md5::Digest;
    let actual: String = md5::Md5::digest(bases)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    if actual != expected {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "reference sequence {} does not match the CRAM header's M5 checksum \
                 (is -r the reference the CRAM was written with?)",
                String::from_utf8_lossy(name)
            ),
        ));
    }
    Ok(())
}

/// The result of an `M5` check, which may run on the thread pool.
pub type Md5Check = std::sync::mpsc::Receiver<io::Result<()>>;

/// Read `len` bases of a sequence from 0-based `start`, at the byte offsets its index gives, with
/// case kept. Every line break must be where the index puts it, and a sequence's first base must
/// follow its header line; otherwise the FASTA has changed since it was indexed (e.g. rewrapped),
/// and the bases at those offsets would be the wrong ones.
fn read_checked<R: io::Read + io::Seek>(
    reader: &mut R,
    record: &fasta::fai::Record,
    start: usize,
    len: usize,
) -> io::Result<Vec<u8>> {
    use std::io::SeekFrom;
    if len == 0 {
        return Ok(Vec::new());
    }
    let (line_bases, line_width) = (
        record.line_base_count().get() as usize,
        record.line_width().get() as usize,
    );
    let mismatch = || {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "sequence {} does not have the line lengths its FASTA index gives (index it again \
                 with samtools faidx)",
                record.name()
            ),
        )
    };
    let offset =
        |i: usize| record.position() + (i / line_bases * line_width + i % line_bases) as u64;
    let after_header = start == 0 && record.position() > 0;
    let from = offset(start) - u64::from(after_header);
    let to = offset(start + len - 1) + 1;
    reader.seek(SeekFrom::Start(from))?;
    let mut raw = vec![0; (to - from) as usize];
    reader.read_exact(&mut raw).map_err(|e| {
        if e.kind() == io::ErrorKind::UnexpectedEof {
            mismatch()
        } else {
            e
        }
    })?;
    let mut raw = &raw[..];
    if after_header {
        if raw[0] != b'\n' {
            return Err(mismatch());
        }
        raw = &raw[1..];
    }
    // A line at a time: copy its bases, and check that its line ending is all line breaks. If, in
    // addition, the span has no other line breaks (counted in one pass), there are none among the
    // bases.
    let line_break = |b: &u8| *b == b'\n' || *b == b'\r';
    let breaks = raw.iter().filter(|b| line_break(b)).count();
    let mut endings = 0;
    let mut bases = Vec::with_capacity(len);
    let mut column = start % line_bases;
    while !raw.is_empty() {
        let in_bases = column < line_bases;
        let end = if in_bases { line_bases } else { line_width };
        let (part, rest) = raw.split_at((end - column).min(raw.len()));
        if in_bases {
            bases.extend_from_slice(part);
        } else if part.iter().all(line_break) {
            endings += part.len();
        } else {
            return Err(mismatch());
        }
        column += part.len();
        if column == line_width {
            column = 0;
        }
        raw = rest;
    }
    if breaks != endings {
        return Err(mismatch());
    }
    Ok(bases)
}

/// What [`Reference::cram_batch`] loaded for a batch of CRAM containers.
pub struct CramBatchReference {
    pub repository: fasta::Repository,
    /// `M5` checks, each with the index in `ids` of the first container that needs its sequence.
    pub checks: Vec<(usize, Md5Check)>,
    /// The sequence that could not be loaded (its index in `ids`), and why; loading stopped there.
    pub failed: Option<(usize, io::Error)>,
}

impl Reference {
    /// Open an indexed FASTA. Fails if the index is missing or unreadable.
    pub fn open(path: &Path) -> io::Result<Self> {
        let reader = fasta::io::indexed_reader::Builder::default().build_from_path(path)?;
        let sequences: Vec<(String, usize)> = reader
            .index()
            .as_ref()
            .iter()
            .map(|r| (r.name().to_string(), r.length() as usize))
            .collect();
        let ids = sequences
            .iter()
            .enumerate()
            .map(|(i, (name, _))| (name.clone(), i))
            .collect();
        Ok(Reference {
            reader,
            sequences,
            ids: Arc::new(ids),
            blocks: HashMap::new(),
            slots: Vec::new(),
            capacity: CACHED_BLOCKS,
            hand: 0,
            cram: None,
        })
    }

    /// Prepare for decoding CRAM from this FASTA (opened again from `path`). Sequences are
    /// checked against the `M5` checksums in the CRAM's `header` as they are loaded.
    pub fn enable_cram(&mut self, path: &Path, header: &noodles::sam::Header) -> io::Result<()> {
        let sequences = Arc::new(WholeSequences {
            cached: RwLock::default(),
            loader: Mutex::new(Loader::open(path, md5s(header), Arc::clone(&self.ids))?),
        });
        self.cram = Some(CramCache {
            repository: fasta::Repository::new(Adapter(Arc::clone(&sequences))),
            sequences,
            last: None,
        });
        Ok(())
    }

    /// The sequence repository for decoding a batch of CRAM containers whose single reference
    /// sequences are `ids` (in input order; containers with none or several are left out), with
    /// those sequences loaded. Loading here, before the containers are decoded in parallel, keeps
    /// the threads that decode them from all waiting for the same sequence.
    ///
    /// When the batch moves to another reference sequence, the cache is cleared once it holds more
    /// than `CRAM_CACHED_BASES`; sorted input then loads each sequence about once (the one the
    /// batch starts on is loaded again after a clear).
    ///
    /// The sequences loaded here are checked against the header's `M5` on the thread pool (with
    /// one thread, right away), so the reading thread is not held up; the batch must not be used
    /// until every returned check has passed. Each check comes with the index in `ids` of the
    /// first container that needs its sequence.
    ///
    /// If a sequence cannot be loaded, loading stops there: the error comes with the index in
    /// `ids` it is for, and the sequences before it are loaded and their checks returned, so the
    /// containers before it can be decoded first (#164).
    pub fn cram_batch(
        &mut self,
        header: &noodles::sam::Header,
        ids: &[usize],
    ) -> CramBatchReference {
        let c = self
            .cram
            .as_mut()
            .expect("CRAM input is opened with enable_cram");
        // A batch with no single-reference container (multi-reference slices, as samtools writes
        // for many small contigs, or unmapped reads) also clears it: those sequences are loaded
        // while decoding, so otherwise the cache would grow to the whole reference.
        if (ids.is_empty() || ids.iter().any(|&id| c.last != Some(id)))
            && c.sequences.cached.read().unwrap().bases > CRAM_CACHED_BASES
        {
            *c.sequences.cached.write().unwrap() = Cached::default();
        }
        if let Some(&last) = ids.last() {
            c.last = Some(last);
        }
        let mut checks = Vec::new();
        for (i, &id) in ids.iter().enumerate() {
            let mut expected = None;
            let mut load = || {
                let (name, _) = header.reference_sequences().get_index(id).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "container reference sequence ID is not in the header",
                    )
                })?;
                let (sequence, read) = c.sequences.get_or_load(name, |loader| {
                    expected = loader.md5.get(AsRef::<[u8]>::as_ref(name)).cloned();
                    loader.read(name)
                })?;
                Ok::<_, io::Error>((name, sequence, read))
            };
            let (name, sequence, read) = match load() {
                Ok(loaded) => loaded,
                Err(e) => {
                    return CramBatchReference {
                        repository: c.repository.clone(),
                        checks,
                        failed: Some((i, e)),
                    };
                }
            };
            if let (true, Some(expected)) = (read, expected) {
                let (tx, rx) = std::sync::mpsc::sync_channel(1);
                let name = name.to_vec();
                let check = move || {
                    let _ = tx.send(check_md5(&name, sequence.as_ref(), &expected));
                };
                if rayon::current_num_threads() > 1 {
                    rayon::spawn(check);
                } else {
                    check();
                }
                checks.push((i, rx));
            }
        }
        CramBatchReference {
            repository: c.repository.clone(),
            checks,
            failed: None,
        }
    }

    /// Length of the named sequence, if the reference has it.
    pub fn length(&self, name: &str) -> Option<usize> {
        self.ids.get(name).map(|&i| self.sequences[i].1)
    }

    /// Append `len` bases of `name` starting at 0-based `start` to `out`, as stored in the FASTA
    /// (case kept).
    pub fn fetch(
        &mut self,
        name: &str,
        start: usize,
        len: usize,
        out: &mut Vec<u8>,
    ) -> io::Result<()> {
        let invalid = |msg: String| io::Error::new(io::ErrorKind::InvalidData, msg);
        let &id = self
            .ids
            .get(name)
            .ok_or_else(|| invalid(format!("reference has no sequence named {name}")))?;
        let seq_len = self.sequences[id].1;
        let end = start.checked_add(len).filter(|&end| end <= seq_len);
        let Some(end) = end else {
            return Err(invalid(format!(
                "alignment ends at {} but reference sequence {name} has {seq_len} bases",
                start.saturating_add(len)
            )));
        };
        let mut pos = start;
        while pos < end {
            let block = pos / BLOCK;
            let from = pos - block * BLOCK;
            let to = (end - block * BLOCK).min(BLOCK);
            let bases = self.block(id, block)?;
            out.extend_from_slice(&bases[from..to]);
            pos = (block + 1) * BLOCK;
        }
        Ok(())
    }

    fn block(&mut self, id: usize, block: usize) -> io::Result<&[u8]> {
        let key = (id, block);
        if let Some(&i) = self.blocks.get(&key) {
            self.slots[i].used = true;
            return Ok(&self.slots[i].bases);
        }
        let seq_len = self.sequences[id].1;
        let first = block * BLOCK;
        let last = ((block + 1) * BLOCK).min(seq_len);
        let record = &self.reader.index().as_ref()[id];
        let record = record.clone();
        let bases = read_checked(self.reader.get_mut(), &record, first, last - first)?;
        let slot = Slot {
            key,
            bases,
            used: true,
        };
        let i = if self.slots.len() < self.capacity {
            self.slots.push(slot);
            self.slots.len() - 1
        } else {
            while self.slots[self.hand].used {
                self.slots[self.hand].used = false;
                self.hand = (self.hand + 1) % self.capacity;
            }
            let i = self.hand;
            self.hand = (i + 1) % self.capacity;
            self.blocks.remove(&self.slots[i].key);
            self.slots[i] = slot;
            i
        };
        self.blocks.insert(key, i);
        Ok(&self.slots[i].bases)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A FASTA with one sequence longer than two blocks (wrapped at 60 bases) and its index.
    fn fasta(dir: &Path) -> (std::path::PathBuf, Vec<u8>) {
        let seq: Vec<u8> = (0..2 * BLOCK + 123).map(|i| b"ACGTacgtN"[i % 9]).collect();
        let mut text = b">c1 description\n".to_vec();
        for line in seq.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
        text.extend_from_slice(b">c2\nAC\n");
        let path = dir.join("ref.fa");
        std::fs::write(&path, &text).unwrap();
        let index = fasta::fs::index(&path).unwrap();
        let mut w = fasta::fai::io::Writer::new(File::create(dir.join("ref.fa.fai")).unwrap());
        w.write_index(&index).unwrap();
        (path, seq)
    }

    /// Unsorted fetches over more blocks than the cache holds: every fetch gives the right bases,
    /// and no more blocks are kept than the cache's capacity.
    #[test]
    fn cache_evicts_blocks_and_keeps_its_bound() {
        let dir = std::env::temp_dir().join("pmdshodh_reference_evict_test");
        std::fs::create_dir_all(&dir).unwrap();
        let (path, seq) = fasta(&dir);
        let mut r = Reference::open(&path).unwrap();
        r.capacity = 2;
        let mut state = 12345u64;
        for _ in 0..500 {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let start = (state >> 33) as usize % (seq.len() - 200);
            let len = (state >> 20) as usize % 200;
            let mut out = Vec::new();
            r.fetch("c1", start, len, &mut out).unwrap();
            assert_eq!(out, &seq[start..start + len], "{start} {len}");
            assert!(r.slots.len() <= 2 && r.blocks.len() == r.slots.len());
            assert!(r.blocks.iter().all(|(key, &i)| r.slots[i].key == *key));
        }
    }

    #[test]
    fn fetch_spans_blocks_keeps_case_and_checks_bounds() {
        let dir = std::env::temp_dir().join("pmdshodh_reference_test");
        std::fs::create_dir_all(&dir).unwrap();
        let (path, seq) = fasta(&dir);
        let mut r = Reference::open(&path).unwrap();
        assert_eq!(r.length("c1"), Some(seq.len()));
        assert_eq!(r.length("c2"), Some(2));
        assert_eq!(r.length("c3"), None);
        for (start, len) in [
            (0, 10),
            (BLOCK - 5, 10),
            (2 * BLOCK + 100, 23),
            (7, 2 * BLOCK),
        ] {
            let mut out = Vec::new();
            r.fetch("c1", start, len, &mut out).unwrap();
            assert_eq!(out, &seq[start..start + len], "{start}+{len}");
        }
        let mut out = Vec::new();
        r.fetch("c2", 0, 2, &mut out).unwrap();
        assert_eq!(out, b"AC");
        assert!(r.fetch("c2", 1, 2, &mut Vec::new()).is_err());
        assert!(r.fetch("c3", 0, 1, &mut Vec::new()).is_err());
        // B3: a window length near usize::MAX is out of bounds, not an overflow.
        let e = r.fetch("c2", 1, usize::MAX, &mut Vec::new()).unwrap_err();
        assert!(
            e.to_string().contains("reference sequence c2 has 2 bases"),
            "{e}"
        );
    }

    /// Audit finding B1 (docs/audit-0.3.md §10): a FASTA that no longer matches its index was read
    /// with wrong bases from the second block on. Rewrapped lines, a changed header line and CRLF
    /// line ends under an LF index are now errors; a correctly indexed CRLF FASTA still works.
    #[test]
    fn fasta_that_does_not_match_its_index_is_an_error() {
        let dir = std::env::temp_dir().join("pmdshodh_reference_stale");
        std::fs::create_dir_all(&dir).unwrap();
        let (path, seq) = fasta(&dir);
        let fai = std::fs::read(dir.join("ref.fa.fai")).unwrap();
        let stale = |name: &str, text: &[u8]| {
            let p = dir.join(name);
            std::fs::write(&p, text).unwrap();
            std::fs::write(dir.join(format!("{name}.fai")), &fai).unwrap();
            p
        };
        let wrapped = |width: usize, end: &[u8], header: &[u8]| {
            let mut text = header.to_vec();
            text.extend_from_slice(end);
            for line in seq.chunks(width) {
                text.extend_from_slice(line);
                text.extend_from_slice(end);
            }
            text.extend_from_slice(b">c2");
            text.extend_from_slice(end);
            text.extend_from_slice(b"AC");
            text.extend_from_slice(end);
            text
        };
        for (name, text) in [
            ("rewrapped.fa", wrapped(70, b"\n", b">c1 description")),
            ("header.fa", wrapped(60, b"\n", b">c1 descr")),
            ("crlf.fa", wrapped(60, b"\r\n", b">c1 description")),
        ] {
            let p = stale(name, &text);
            for (start, len) in [(0, 10), (2 * BLOCK + 100, 23)] {
                let mut r = Reference::open(&p).unwrap();
                let e = r.fetch("c1", start, len, &mut Vec::new()).unwrap_err();
                assert!(
                    e.to_string()
                        .contains("does not have the line lengths its FASTA index gives"),
                    "{name} {start}: {e}"
                );
            }
        }
        // The original, and a CRLF FASTA indexed as it is, read correctly.
        let crlf = dir.join("crlf_indexed.fa");
        std::fs::write(&crlf, wrapped(60, b"\r\n", b">c1 description")).unwrap();
        let index = fasta::fs::index(&crlf).unwrap();
        fasta::fai::io::Writer::new(File::create(dir.join("crlf_indexed.fa.fai")).unwrap())
            .write_index(&index)
            .unwrap();
        for p in [&path, &crlf] {
            let mut r = Reference::open(p).unwrap();
            let mut out = Vec::new();
            r.fetch("c1", 2 * BLOCK + 100, 23, &mut out).unwrap();
            assert_eq!(out, &seq[2 * BLOCK + 100..2 * BLOCK + 123]);
        }
    }

    /// Whole sequences for CRAM come out uppercase and unwrapped, from a plain FASTA (fast path,
    /// with and without a final newline) and from a bgzip one (noodles' reader).
    #[test]
    fn cram_adapter_loads_whole_sequences_uppercase() {
        let dir = std::env::temp_dir().join("pmdshodh_reference_cram");
        std::fs::create_dir_all(&dir).unwrap();
        let (path, seq) = fasta(&dir);
        let load = |path: &Path, name: &[u8]| {
            let mut r = Reference::open(path).unwrap();
            r.enable_cram(path, &Default::default()).unwrap();
            let c = r.cram.as_ref().unwrap();
            let s = c.repository.get(name).unwrap().unwrap();
            let bases = c.sequences.cached.read().unwrap().bases;
            (s.as_ref().to_vec(), bases)
        };
        let (c1, loaded) = load(&path, b"c1");
        assert_eq!(c1, seq.to_ascii_uppercase());
        assert_eq!(loaded, seq.len());
        assert_eq!(load(&path, b"c2").0, b"AC");

        // A name the FASTA does not have: noodles' error names it (#118).
        let mut r = Reference::open(&path).unwrap();
        r.enable_cram(&path, &Default::default()).unwrap();
        let c = r.cram.as_ref().unwrap();
        let e = c.repository.get(b"c3").unwrap_err();
        assert_eq!(e.to_string(), "invalid reference sequence name: c3");

        // No final newline.
        let text = std::fs::read(&path).unwrap();
        let bare = dir.join("bare.fa");
        std::fs::write(&bare, &text[..text.len() - 1]).unwrap();
        std::fs::copy(dir.join("ref.fa.fai"), dir.join("bare.fa.fai")).unwrap();
        assert_eq!(load(&bare, b"c2").0, b"AC");

        // bgzip, through noodles' reader: one BGZF block, so the .gzi is empty, and the .fai is
        // the uncompressed file's.
        let small = b">s1
acgtNNacgt
AC
";
        std::fs::write(dir.join("small.fa"), small).unwrap();
        let index = fasta::fs::index(dir.join("small.fa")).unwrap();
        let gz = dir.join("small.fa.gz");
        let mut w = noodles::bgzf::io::Writer::new(File::create(&gz).unwrap());
        std::io::Write::write_all(&mut w, small).unwrap();
        w.finish().unwrap();
        let mut iw =
            fasta::fai::io::Writer::new(File::create(dir.join("small.fa.gz.fai")).unwrap());
        iw.write_index(&index).unwrap();
        noodles::bgzf::gzi::fs::write(dir.join("small.fa.gz.gzi"), &Default::default()).unwrap();
        assert_eq!(load(&gz, b"s1").0, b"ACGTNNACGTAC");
    }

    /// The CRAM cache is cleared past its limit also for a batch whose containers all have
    /// several reference sequences (no single-reference IDs), so it cannot grow to the whole
    /// reference.
    #[test]
    fn cram_cache_is_cleared_for_multi_reference_batches() {
        let dir = std::env::temp_dir().join("pmdshodh_reference_cram_clear");
        std::fs::create_dir_all(&dir).unwrap();
        let (path, _) = fasta(&dir);
        let mut r = Reference::open(&path).unwrap();
        let header = noodles::sam::Header::default();
        r.enable_cram(&path, &header).unwrap();
        let c = r.cram.as_ref().unwrap();
        c.repository.get(b"c2").unwrap().unwrap();
        assert_eq!(c.sequences.cached.read().unwrap().by_name.len(), 1);
        c.sequences.cached.write().unwrap().bases = CRAM_CACHED_BASES + 1;
        assert!(r.cram_batch(&header, &[]).failed.is_none());
        let c = r.cram.as_ref().unwrap();
        let cached = c.sequences.cached.read().unwrap();
        assert_eq!(cached.bases, 0);
        assert!(cached.by_name.is_empty());
    }

    #[test]
    fn missing_index_is_an_error() {
        let dir = std::env::temp_dir().join("pmdshodh_reference_noindex");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("ref.fa");
        std::fs::write(&path, ">c1\nACGT\n").unwrap();
        let _ = std::fs::remove_file(dir.join("ref.fa.fai"));
        assert!(Reference::open(&path).is_err());
    }
}
