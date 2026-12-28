//! CRAM input decoded container by container on the thread pool (docs/design.md §11).
//!
//! noodles' record reader decodes one container at a time on the reading thread. Containers are
//! independent, so the reading thread reads several raw containers (cheap) and the pool decodes
//! them at once; records keep their input order.

use std::io::{self, Read};
use std::ops::Range;
use std::sync::{Arc, OnceLock};

use noodles::core::region::Interval;
use noodles::cram;
use noodles::fasta;
use noodles::fasta::repository::Sequence;
use noodles::sam;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::cigar::{Op, op::Kind};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use rayon::prelude::*;

pub struct Reader {
    inner: cram::io::Reader<Box<dyn Read + Send>>,
    /// The end-of-file container was read; nothing after it is.
    eof: bool,
}

impl Reader {
    pub fn new(inner: Box<dyn Read + Send>) -> Self {
        Reader {
            inner: cram::io::Reader::new(inner),
            eof: false,
        }
    }

    /// The file definition and the header container are read here, so a cut anywhere in them says
    /// where the input ends; noodles then parses those bytes alone.
    pub fn read_header(&mut self) -> io::Result<sam::Header> {
        let input = self.inner.get_mut();
        let mut bytes = Vec::with_capacity(FILE_DEFINITION_LEN as usize);
        input
            .by_ref()
            .take(FILE_DEFINITION_LEN)
            .read_to_end(&mut bytes)?;
        if (bytes.len() as u64) < FILE_DEFINITION_LEN {
            return Err(cut_short(format!(
                "CRAM file definition is cut short: the input ends after {} of {FILE_DEFINITION_LEN} bytes",
                bytes.len()
            )));
        }
        let Some(container) = read_container_bytes(input)? else {
            return Err(cut_short(
                "the input ends before the CRAM header container; it is probably truncated".into(),
            ));
        };
        bytes.extend_from_slice(&container);
        cram::io::Reader::new(&bytes[..]).read_header()
    }

    /// Read up to `n` containers; fewer (none at all) at the end of the input.
    pub fn read_containers(&mut self, n: usize) -> io::Result<Vec<cram::io::reader::Container>> {
        let mut containers = Vec::with_capacity(n);
        while !self.eof && containers.len() < n {
            let Some(bytes) = read_container_bytes(self.inner.get_mut())? else {
                return Err(cut_short(
                    "the input ends without the CRAM end-of-file container; it is probably truncated"
                        .into(),
                ));
            };
            let mut container = cram::io::reader::Container::default();
            if cram::io::Reader::new(&bytes[..]).read_container(&mut container)? == 0 {
                self.eof = true;
            } else {
                containers.push(container);
            }
        }
        Ok(containers)
    }
}

/// The CRAM file definition: magic, version and file ID (CRAM 3 §6).
const FILE_DEFINITION_LEN: u64 = 26;

fn cut_short(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::UnexpectedEof, msg)
}

/// One container's bytes, header and body, for noodles to parse, or `None` if the input ends
/// before it. noodles' `read_container` allocates the body length the header claims before
/// reading it, so a corrupt header could cost up to 2 GB (audit finding B10); here the body is
/// read as it arrives, and a container longer than the input is an error that costs only the
/// bytes the input has.
fn read_container_bytes(input: &mut impl Read) -> io::Result<Option<Vec<u8>>> {
    let mut len = Vec::with_capacity(4);
    (&mut *input).take(4).read_to_end(&mut len)?;
    if len.is_empty() {
        return Ok(None);
    }
    let mut head = Recorded {
        inner: &mut *input,
        bytes: len.clone(),
    };
    read_container_header(&mut head, len.len()).map_err(|e| {
        if e.kind() == io::ErrorKind::UnexpectedEof {
            cut_short("CRAM container header is cut short: the input ends inside it".into())
        } else {
            e
        }
    })?;
    let mut bytes = head.bytes;
    let len: [u8; 4] = bytes[..4]
        .try_into()
        .expect("read_container_header read the length");
    // A negative length is left for noodles to reject.
    let len = u64::try_from(i32::from_le_bytes(len)).unwrap_or(0);
    let read = input.take(len).read_to_end(&mut bytes)?;
    if (read as u64) < len {
        return Err(cut_short(format!(
            "container of {len} bytes is cut short: the input ends after {read}"
        )));
    }
    Ok(Some(bytes))
}

/// The rest of a container header after the first `have` bytes of its length (CRAM 3 §7.3):
/// length, reference sequence ID, alignment start, span, records (ITF8), record counter, bases
/// (LTF8), blocks, landmarks (ITF8 array), CRC-32.
fn read_container_header(head: &mut impl Read, have: usize) -> io::Result<()> {
    head.read_exact(&mut [0; 4][have..])?;
    for _ in 0..4 {
        read_itf8(head)?;
    }
    for _ in 0..2 {
        read_ltf8(head)?;
    }
    read_itf8(head)?;
    for _ in 0..read_itf8(head)?.max(0) {
        read_itf8(head)?;
    }
    head.read_exact(&mut [0; 4])
}

/// A reader that keeps a copy of the bytes read through it.
struct Recorded<'a, R> {
    inner: &'a mut R,
    bytes: Vec<u8>,
}

impl<R: Read> Read for Recorded<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.bytes.extend_from_slice(&buf[..n]);
        Ok(n)
    }
}

fn read_u8(reader: &mut impl Read) -> io::Result<u8> {
    let mut b = [0];
    reader.read_exact(&mut b)?;
    Ok(b[0])
}

/// An ITF8 integer (CRAM 3 §2.3): the leading 1 bits of the first byte count the bytes after it,
/// at most 4; the fifth byte gives only its low 4 bits.
fn read_itf8(reader: &mut impl Read) -> io::Result<i32> {
    let b0 = read_u8(reader)?;
    let extra = b0.leading_ones().min(4);
    let mut n = if extra == 4 {
        u32::from(b0 & 0x0f)
    } else {
        u32::from(b0 & (0x7f >> extra))
    };
    for i in 0..extra {
        let b = u32::from(read_u8(reader)?);
        n = if i == 3 {
            n << 4 | b & 0x0f
        } else {
            n << 8 | b
        };
    }
    Ok(n as i32)
}

/// An LTF8 integer (CRAM 3 §2.3): as ITF8, up to 8 bytes after the first. Only its length matters.
fn read_ltf8(reader: &mut impl Read) -> io::Result<()> {
    for _ in 0..read_u8(reader)?.leading_ones() {
        read_u8(reader)?;
    }
    Ok(())
}

/// The reference sequence a container's records are all aligned to, if it has exactly one.
///
/// noodles 0.119 keeps the container header's reference sequence context type private, so the ID
/// is read from its `Debug` output (`Some(Context { reference_sequence_id: 3, .. })`). noodles is
/// pinned, and a test checks this; if the format changes this returns `None`, which only loses the
/// up-front reference loading in `Reference::cram_batch`, not correctness.
pub fn reference_sequence_id(container: &cram::io::reader::Container) -> Option<usize> {
    let context = format!("{:?}", container.header().reference_sequence_context());
    let digits = context.strip_prefix("Some(Context { reference_sequence_id: ")?;
    let end = digits.find(|c: char| !c.is_ascii_digit())?;
    digits[..end].parse().ok()
}

/// Decode containers on the pool and pass their records to `each`, one container per task, with
/// each record's reference window (alignment start, CIGAR reference span; uppercase; `None` if
/// unmapped) and that container's state, made by `new`. The states come back in input order.
/// The window is an error if it cannot be taken (the read runs past the end of its reference
/// sequence, or that sequence is not in the repository); `each` must not convert such a record,
/// as noodles panics rebuilding its bases (audit finding B9).
///
/// Records are handled where they are decoded, so a container's decoded records need not be kept
/// or copied (#121). Only the first `limit` records of all the containers are decoded and passed
/// to `each` (#133). `first` counts the records before these containers; errors name the record
/// (`record N (read NAME): …`), or the container if no single record is at fault.
pub fn decode<S: Send>(
    containers: &[cram::io::reader::Container],
    limit: usize,
    first: u64,
    repository: &fasta::Repository,
    header: &sam::Header,
    new: impl Fn() -> S + Sync,
    each: impl Fn(&mut S, &dyn sam::alignment::Record, io::Result<Option<&[u8]>>) -> io::Result<()>
    + Sync,
) -> io::Result<Vec<S>> {
    let mut before = 0;
    let tasks: Vec<_> = containers
        .iter()
        .map(|c| {
            let passed = limit.saturating_sub(before);
            let task = (c, passed, first + before as u64);
            before += c.header().record_count();
            task
        })
        .collect();
    // Collected in input order before the first error is taken: collecting straight into a
    // `Result` returns whichever error the pool meets first, which depends on timing and could
    // name a later record than one thread does (#164).
    let states: Vec<io::Result<S>> = tasks
        .into_par_iter()
        .map(|(c, passed, first)| {
            let mut state = new();
            decode_container(c, passed, first, repository, header, &mut state, &each)?;
            Ok(state)
        })
        .collect();
    states.into_iter().collect()
}

/// Passes a slice's lookups on, and keeps the part of a reference sequence it asks for: from the
/// start to the end its header claims (nothing for a slice with several reference sequences, or
/// with its reference embedded). noodles panics rebuilding the bases of a read outside that part.
struct SliceReference {
    repository: fasta::Repository,
    part: Arc<OnceLock<Interval>>,
}

impl fasta::repository::Adapter for SliceReference {
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        self.repository.get(name)
    }

    fn get_interval(&self, name: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        let _ = self.part.set(interval);
        self.repository.get_interval(name, interval)
    }
}

/// As noodles' `cram::io::BufReader` decodes a container, passing the first `passed` records on
/// and decoding no further. `first` counts the records before the container.
fn decode_container<S>(
    container: &cram::io::reader::Container,
    passed: usize,
    first: u64,
    repository: &fasta::Repository,
    header: &sam::Header,
    state: &mut S,
    each: &impl Fn(&mut S, &dyn sam::alignment::Record, io::Result<Option<&[u8]>>) -> io::Result<()>,
) -> io::Result<()> {
    if passed == 0 {
        return Ok(());
    }
    let in_container = |e: io::Error| {
        let count = container.header().record_count() as u64;
        io::Error::new(
            e.kind(),
            format!(
                "CRAM container of records {} to {}: {e}",
                first + 1,
                first + count
            ),
        )
    };
    let compression_header = container.compression_header().map_err(in_container)?;
    let mut sequence: Option<(usize, Sequence)> = None;
    let mut n = 0;
    for slice in container.slices() {
        let slice = slice.map_err(in_container)?;
        let (core, external) = slice.decode_blocks().map_err(in_container)?;
        let part = Arc::new(OnceLock::new());
        let slice_reference = fasta::Repository::new(SliceReference {
            repository: repository.clone(),
            part: Arc::clone(&part),
        });
        let records = slice
            .records(
                &slice_reference,
                header,
                &compression_header,
                &core,
                &external,
            )
            .map_err(in_container)?;
        for record in &records {
            if n == passed {
                return Ok(());
            }
            n += 1;
            let in_record = |e: io::Error| {
                use sam::alignment::Record;
                let name = Record::name(&record).map_or_else(|| "*".into(), |n| n.to_string());
                io::Error::new(
                    e.kind(),
                    format!("record {} (read {name}): {e}", first + n as u64),
                )
            };
            // The window comes first: it checks that a mapped read lies within its reference
            // sequence and its slice's part of it, and converting one that does not panics in
            // noodles (audit finding B9). `each` gets its error, and decides whether the read is
            // at fault (#165).
            let window = window(&record, header, repository, &mut sequence).and_then(|w| {
                match (&w, part.get()) {
                    (Some(w), Some(part)) if !contains(part, w) => Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "alignment is outside its CRAM slice",
                    )),
                    _ => Ok(w),
                }
            });
            let bases = window.map(|w| w.map(|w| &sequence.as_ref().unwrap().1.as_ref()[w]));
            each(state, &record, bases).map_err(in_record)?;
        }
    }
    Ok(())
}

/// Whether 1-based `part` contains 0-based `range`.
fn contains(part: &Interval, range: &Range<usize>) -> bool {
    part.start()
        .is_none_or(|start| usize::from(start) <= range.start + 1)
        && part.end().is_none_or(|end| range.end <= usize::from(end))
}

/// Add the MD and NM tags that the CRAM does not store, as samtools does when it decodes (#146).
/// htslib leaves these tags out when it can compute them. A tag that is stored is kept, also when
/// it is wrong. Unlike samtools, this also covers CRAMs written with `no_ref`. New tags go before a final RG, where samtools writes them. `reference` holds the
/// bases from the alignment start, as long as the CIGAR's reference span; the record has SEQ.
pub fn add_md_nm(record: &mut RecordBuf, reference: &[u8]) {
    let (md, nm) = (Tag::MISMATCHED_POSITIONS, Tag::EDIT_DISTANCE);
    let data = record.data();
    let missing = [md, nm].map(|tag| data.get(&tag).is_none());
    if missing == [false; 2] {
        return;
    }
    let (md_value, nm_value) = md_nm(
        record.cigar().as_ref(),
        record.sequence().as_ref(),
        reference,
    );
    let data = record.data_mut();
    let read_group = match data.keys().last() {
        Some(Tag::READ_GROUP) => data.remove(&Tag::READ_GROUP),
        _ => None,
    };
    if missing[0] {
        data.insert(md, Value::from(md_value));
    }
    if missing[1] {
        data.insert(nm, Value::from(nm_value));
    }
    if let Some((tag, value)) = read_group {
        data.insert(tag, value);
    }
}

/// MD and NM as samtools computes them: a read base matches if it equals the reference base and is
/// not N; insertions and deletions count in NM by their length.
fn md_nm(cigar: &[Op], read: &[u8], reference: &[u8]) -> (String, i32) {
    use std::fmt::Write;
    let (mut md, mut nm, mut matches) = (String::new(), 0, 0);
    let (mut i, mut j) = (0, 0);
    for op in cigar {
        let n = op.len();
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for (&base, &r) in read[i..i + n].iter().zip(&reference[j..j + n]) {
                    if base.eq_ignore_ascii_case(&r) && r != b'N' {
                        matches += 1;
                    } else {
                        // Writing to a String cannot fail.
                        let _ = write!(md, "{matches}{}", char::from(r));
                        matches = 0;
                        nm += 1;
                    }
                }
            }
            Kind::Deletion => {
                let _ = write!(md, "{matches}^");
                md.extend(reference[j..j + n].iter().map(|&r| char::from(r)));
                matches = 0;
                nm += n;
            }
            Kind::Insertion => nm += n,
            _ => {}
        }
        if op.kind().consumes_read() {
            i += n;
        }
        if op.kind().consumes_reference() {
            j += n;
        }
    }
    let _ = write!(md, "{matches}");
    (md, i32::try_from(nm).unwrap_or(i32::MAX))
}

/// A mapped record's reference bases, as a range of its reference sequence (`None` if unmapped).
/// `sequence` keeps the last sequence used, and holds the record's.
fn window(
    record: &impl sam::alignment::Record,
    header: &sam::Header,
    repository: &fasta::Repository,
    sequence: &mut Option<(usize, Sequence)>,
) -> io::Result<Option<Range<usize>>> {
    use sam::alignment::Record;
    if Record::flags(record)?.is_unmapped() {
        return Ok(None);
    }
    let invalid = |msg: String| io::Error::new(io::ErrorKind::InvalidData, msg);
    let id = Record::reference_sequence_id(record, header)
        .transpose()?
        .ok_or_else(|| invalid("mapped read has no reference sequence".into()))?;
    let start = Record::alignment_start(record)
        .transpose()?
        .ok_or_else(|| invalid("mapped read has no position".into()))?;
    let span = Record::alignment_span(record).transpose()?.unwrap_or(0);
    let (name, _) = header
        .reference_sequences()
        .get_index(id)
        .ok_or_else(|| invalid("reference sequence ID is not in the header".into()))?;
    if sequence.as_ref().is_none_or(|(i, _)| *i != id) {
        let s = repository
            .get(name)?
            .ok_or_else(|| invalid(format!("reference has no sequence named {name}")))?;
        *sequence = Some((id, s));
    }
    let bases_of = sequence.as_ref().unwrap().1.as_ref();
    let (from, to) = (usize::from(start) - 1, usize::from(start) - 1 + span);
    if to > bases_of.len() {
        return Err(invalid(format!(
            "alignment ends at {to} but reference sequence {name} has {} bases",
            bases_of.len()
        )));
    }
    Ok(Some(from..to))
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::core::Position;
    use noodles::sam::alignment::io::Write as _;

    /// A CRAM written by noodles with one container of reads on the second of two sequences.
    fn cram() -> (Vec<u8>, sam::Header, Vec<RecordBuf>, fasta::Repository) {
        let c1 = b"ACGTACGTACGTACGTACGT".to_vec();
        let c2 = b"TTGCAACGTTGCAACGTTGCAACGT".to_vec();
        let def = |n: &str| fasta::record::Definition::new(n, None);
        let repository = fasta::Repository::new(fasta::repository::adapters::Records::from(vec![
            fasta::Record::new(def("c1"), c1.into()),
            fasta::Record::new(def("c2"), c2.into()),
        ]));
        let text = "@SQ\tSN:c1\tLN:20\n@SQ\tSN:c2\tLN:25\n\
                    r1\t0\tc2\t2\t60\t10M\t*\t0\t0\tTGCAACGTTG\tIIIIIIIIII\n\
                    r2\t16\tc2\t5\t60\t4M1D6M\t*\t0\t0\tAACGTGCAAC\tIIIIIIIIII\n";
        let mut r = sam::io::Reader::new(text.as_bytes());
        let header = r.read_header().unwrap();
        let records: Vec<RecordBuf> = r.record_bufs(&header).map(Result::unwrap).collect();
        let mut w = cram::io::writer::Builder::default()
            .set_reference_sequence_repository(repository.clone())
            .build_from_writer(Vec::new());
        w.write_header(&header).unwrap();
        for record in &records {
            w.write_alignment_record(&header, record).unwrap();
        }
        w.try_finish(&header).unwrap();
        (w.into_inner(), header, records, repository)
    }

    /// MD and NM as samtools 1.25 gives them for these alignments, from a CRAM without them (#146).
    #[test]
    fn md_and_nm_equal_samtools() {
        let ops = |cigar: &str| -> Vec<Op> {
            let record = format!("r\t0\tc\t1\t60\t{cigar}\t*\t0\t0\t*\t*\n");
            let header = "@SQ\tSN:c\tLN:100\n".parse().unwrap();
            let mut reader = sam::io::Reader::new(record.as_bytes());
            let record = reader.record_bufs(&header).next().unwrap().unwrap();
            record.cigar().as_ref().to_vec()
        };
        for (cigar, read, reference, md, nm) in [
            ("12M", "ACGTACGTACGT", "ACGTACGTACGT", "12", 0),
            ("12M", "TCGTATGTACGA", "ACGTACGTACGT", "0A4C5T0", 3),
            // N never matches; other ambiguity codes match themselves.
            ("12M", "GTACGTNNACAT", "GTACGTNNACRT", "6N0N2R1", 3),
            ("10M", "GTNNACRTAC", "GTNNACRTAC", "2N0N6", 2),
            ("5M2I5M", "ACGTATTCGTAC", "ACGTACGTAC", "10", 2),
            ("5M3D5M", "ACGTAGCGTA", "ACGTACGTACGTA", "5^CGT0A4", 4),
            ("5M3D2I5M", "ACGTAGGACGTA", "ACGTACGTACGTA", "5^CGT5", 5),
            ("4M2D1M2D5M", "ACGTGCGTAC", "ACGTACGTACGTAC", "4^AC1^TA5", 4),
            ("3S8M2S", "GGGTAGTACGTTT", "TACTACGT", "2C5", 1),
            ("3H3=1X4=", "ACGGACGT", "ACGTACGT", "3T4", 1),
        ] {
            let got = md_nm(&ops(cigar), read.as_bytes(), reference.as_bytes());
            assert_eq!(got, (md.to_string(), nm), "{cigar} {read}");
        }
    }

    /// Missing tags go before a final RG; stored ones stay, also wrong ones.
    #[test]
    fn only_missing_md_and_nm_are_added() {
        let header = "@SQ\tSN:c\tLN:100\n".parse().unwrap();
        for (tags, expected) in [
            ("", "MD:Z:3T4\tNM:i:1"),
            ("XX:i:5\tRG:Z:g", "XX:i:5\tMD:Z:3T4\tNM:i:1\tRG:Z:g"),
            ("NM:i:7", "NM:i:7\tMD:Z:3T4"),
            ("MD:Z:8\tRG:Z:g", "MD:Z:8\tNM:i:1\tRG:Z:g"),
            ("RG:Z:g\tNM:i:7\tMD:Z:8", "RG:Z:g\tNM:i:7\tMD:Z:8"),
        ] {
            let line = |tags: &str| {
                let tags = if tags.is_empty() {
                    ""
                } else {
                    &format!("\t{tags}")
                };
                format!("r\t0\tc\t1\t60\t8M\t*\t0\t0\tACGGACGT\tIIIIIIII{tags}\n")
            };
            let text = line(tags);
            let mut reader = sam::io::Reader::new(text.as_bytes());
            let mut record = reader.record_bufs(&header).next().unwrap().unwrap();
            add_md_nm(&mut record, b"ACGTACGT");
            let mut w = sam::io::Writer::new(Vec::new());
            w.write_alignment_record(&header, &record).unwrap();
            assert_eq!(String::from_utf8(w.into_inner()).unwrap(), line(expected));
        }
    }

    #[test]
    fn containers_decode_in_order_and_name_their_reference() {
        let (bytes, header, records, repository) = cram();
        let mut reader = Reader::new(Box::new(io::Cursor::new(bytes)));
        let read = reader.read_header().unwrap();
        // The writer adds M5 checksums; the sequences are the same.
        assert!(
            read.reference_sequences()
                .keys()
                .eq(header.reference_sequences().keys())
        );
        let containers = reader.read_containers(4).unwrap();
        assert_eq!(containers.len(), 1);
        assert_eq!(reference_sequence_id(&containers[0]), Some(1));
        let decode = |limit: usize| {
            let states = decode(
                &containers,
                limit,
                0,
                &repository,
                &header,
                Vec::new,
                |state, record, window| {
                    let window = window?;
                    let record = RecordBuf::try_from_alignment_record(&header, record)?;
                    state.push((record, window.map(<[u8]>::to_vec)));
                    Ok(())
                },
            )
            .unwrap();
            states.into_iter().flatten().collect::<Vec<_>>()
        };
        let decoded = decode(usize::MAX);
        let names = |r: &[RecordBuf]| {
            r.iter()
                .map(|r| r.name().map(|n| n.to_string()))
                .collect::<Vec<_>>()
        };
        let got: Vec<RecordBuf> = decoded.iter().map(|(r, _)| r.clone()).collect();
        assert_eq!(names(&got), names(&records));
        assert_eq!(got[1].sequence(), records[1].sequence());
        // Windows: c2 from position 2 (10M, 10 bases) and from position 5 (4M1D6M, 11 bases).
        assert_eq!(decoded[0].1.as_deref(), Some(&b"TGCAACGTTG"[..]));
        assert_eq!(decoded[1].1.as_deref(), Some(&b"AACGTTGCAAC"[..]));
        // Only the first `limit` records are passed on.
        assert_eq!(decode(1).len(), 1);
        assert!(decode(0).is_empty());
        // After the end-of-file container, nothing more is read (a second read would fail).
        assert!(reader.read_containers(4).unwrap().is_empty());
        assert!(reader.read_containers(4).unwrap().is_empty());
    }

    /// A slice whose header claims a shorter span than its reads have, with correct checksums: reads outside it are errors. noodles takes only the slice's part of the
    /// reference, and panics rebuilding the bases of a read outside it.
    #[test]
    fn read_outside_its_slice_is_an_error() {
        let (bytes, _, _, repository) = cram();
        // The slice header's block: raw, type 2, content ID 0, its two sizes, then the slice's
        // reference sequence 1, start 2, span 14 (r1 is at 2-11, r2 at 5-15) and 2 records.
        let at = (0..bytes.len())
            .find(|&i| {
                bytes[i..].starts_with(&[0, 2, 0]) && bytes[i + 5..].starts_with(&[1, 2, 14, 2])
            })
            .unwrap();
        let end = at + 5 + usize::from(bytes[at + 3]);
        let first_error = |span: u8| {
            let mut bytes = bytes.clone();
            bytes[at + 7] = span;
            // The MD5 of the slice's reference bases ends the header; all zeros means unknown.
            bytes[end - 16..end].fill(0);
            let crc = crc32(&bytes[at..end]);
            bytes[end..end + 4].copy_from_slice(&crc.to_le_bytes());
            let mut reader = Reader::new(Box::new(io::Cursor::new(bytes)));
            let header = reader.read_header().unwrap();
            let containers = reader.read_containers(4).unwrap();
            let each = |_: &mut (),
                        record: &dyn sam::alignment::Record,
                        window: io::Result<Option<&[u8]>>| {
                window?;
                RecordBuf::try_from_alignment_record(&header, record).map(|_| ())
            };
            decode(
                &containers,
                usize::MAX,
                0,
                &repository,
                &header,
                || (),
                each,
            )
            .err()
            .map(|e| e.to_string())
        };
        assert_eq!(first_error(14), None);
        for (span, read) in [(9, "record 1 (read r1)"), (13, "record 2 (read r2)")] {
            let e = first_error(span).unwrap();
            assert_eq!(e, format!("{read}: alignment is outside its CRAM slice"));
        }
    }

    #[test]
    fn slice_part_contains_only_ranges_inside_it() {
        let position = |n: usize| Position::new(n).unwrap();
        // Bases 5 to 10, 0-based 4..10.
        let part = Interval::from(position(5)..=position(10));
        for (range, inside) in [(4..10, true), (6..8, true), (3..8, false), (6..11, false)] {
            assert_eq!(contains(&part, &range), inside, "{range:?}");
        }
        assert!(contains(&Interval::from(..), &(0..100)));
    }

    /// CRC-32 (IEEE), as CRAM 3 container headers carry.
    fn crc32(bytes: &[u8]) -> u32 {
        let mut crc = !0u32;
        for &b in bytes {
            crc ^= u32::from(b);
            for _ in 0..8 {
                crc = if crc & 1 == 1 {
                    (crc >> 1) ^ 0xedb8_8320
                } else {
                    crc >> 1
                };
            }
        }
        !crc
    }

    /// A container header with a correct checksum claims 2 GB, and 100 bytes follow it: an error,
    /// read as the bytes arrive. noodles allocates the claimed length before reading it, so a
    /// corrupt input of a few kilobytes cost 1.6 GB (audit finding B10).
    #[test]
    fn container_longer_than_the_input_is_cut_short() {
        let (_, header, _, repository) = cram();
        let mut w = cram::io::writer::Builder::default()
            .set_reference_sequence_repository(repository)
            .build_from_writer(Vec::new());
        w.write_header(&header).unwrap();
        let mut bytes = w.into_inner();
        // Length, then reference sequence 0, start 1, span 10, 1 record, record counter 0,
        // 10 bases, 1 block, no landmarks (ITF8 and LTF8 values below 128 are one byte).
        let mut container = i32::MAX.to_le_bytes().to_vec();
        container.extend([0, 1, 10, 1, 0, 10, 1, 0]);
        let crc = crc32(&container);
        container.extend(crc.to_le_bytes());
        bytes.extend(container);
        bytes.extend([0; 100]);
        let mut reader = Reader::new(Box::new(io::Cursor::new(bytes)));
        reader.read_header().unwrap();
        let err = reader.read_containers(4).err().unwrap();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        assert_eq!(
            err.to_string(),
            "container of 2147483647 bytes is cut short: the input ends after 100"
        );
    }
}
