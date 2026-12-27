//! BGZF reading and writing with (de)compression on the global rayon pool.
//!
//! Scoring runs on the same pool, so `-@ N` bounds all of it together (main.rs `init_threads`).
//! Framing and compression follow noodles-bgzf 0.52 (zlib-rs, level 6, blocks of at most
//! `MAX_BUF_SIZE` bytes), so the bytes written are the same as before and do not depend on the
//! thread count. Blocks are handed out and written in input order.

use std::collections::VecDeque;
use std::io::{self, BufRead, Read, Write};
use std::ops::Range;
use std::sync::{Arc, mpsc};

const HEADER_SIZE: usize = 18;
const TRAILER_SIZE: usize = 8;
const MAX_ISIZE: usize = 1 << 16;
/// Worst-case DEFLATE overhead at level 0 (as in noodles-bgzf).
const LEVEL_0_OVERHEAD: usize = 15;
/// Largest uncompressed block; its compressed frame always fits in 64 KiB.
const MAX_BUF_SIZE: usize = MAX_ISIZE - HEADER_SIZE - TRAILER_SIZE - LEVEL_0_OVERHEAD;
const LEVEL: i32 = 6;
const WINDOW_BITS: u8 = 15;
/// SAM spec §4.1.2 end-of-file marker.
const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, b'B', b'C', 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

pub static INFLATE_WAIT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// A block being compressed; its result arrives through the receiver.
type Pending = mpsc::Receiver<io::Result<Vec<u8>>>;

/// Run `f` on the pool when `parallel`, otherwise right away.
fn submit<T: Send + 'static>(
    parallel: bool,
    f: impl FnOnce() -> T + Send + 'static,
) -> mpsc::Receiver<T> {
    let (tx, rx) = mpsc::sync_channel(1);
    if parallel {
        rayon::spawn(move || {
            let _ = tx.send(f());
        });
    } else {
        let _ = tx.send(f());
    }
    rx
}

fn wait(rx: Pending) -> io::Result<Vec<u8>> {
    wait_for(&rx).unwrap_or_else(|| Err(io::Error::other("BGZF worker stopped")))
}

/// Receive from `rx`; `None` if its sender is gone. On a pool thread, run other pool jobs while
/// waiting instead of idling, so a thread that waits still counts as one doing work.
pub fn wait_for<T>(rx: &mpsc::Receiver<T>) -> Option<T> {
    loop {
        match rx.try_recv() {
            Ok(v) => return Some(v),
            Err(mpsc::TryRecvError::Disconnected) => return None,
            Err(mpsc::TryRecvError::Empty) => match rayon::yield_now() {
                Some(rayon::Yield::Executed) => {}
                // Nothing queued: wait briefly, then look for new jobs again.
                Some(rayon::Yield::Idle) => {
                    match rx.recv_timeout(std::time::Duration::from_micros(100)) {
                        Ok(v) => return Some(v),
                        Err(mpsc::RecvTimeoutError::Disconnected) => return None,
                        Err(mpsc::RecvTimeoutError::Timeout) => {}
                    }
                }
                None => return rx.recv().ok(),
            },
        }
    }
}

/// Blocks the writer keeps in flight: enough to keep every pool thread busy, and bounded.
fn depth(parallel: bool) -> usize {
    if parallel {
        2 * rayon::current_num_threads() + 2
    } else {
        1
    }
}

/// A frame that ends early: usually a file cut short by a failed copy or download.
const CUT_SHORT: &str = "BGZF block cut short: the file is probably truncated";

fn invalid(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// Blocks inflated together, by one pool job. One job per block woke idle threads tens of thousands of times
/// a second, each to look for work and find none (#119).
const GROUP: usize = 8;

/// Groups inflated ahead: enough to keep every pool thread busy, and bounded.
const MAX_GROUPS: usize = 64;

/// The data of one group's blocks, up to the first block that cannot be read, and its error.
type Inflated = (Vec<u8>, Option<io::Error>);

pub struct Reader<R> {
    inner: R,
    parallel: bool,
    pending: VecDeque<mpsc::Receiver<Inflated>>,
    /// The current group's data, used up to `pos`, and the error that follows it.
    data: Arc<Vec<u8>>,
    pos: usize,
    error: Option<io::Error>,
    done: bool,
    /// The last frame read holds no data, as the end-of-file marker does (SAM spec §4.1.2).
    last_empty: bool,
}

impl<R: Read> Reader<R> {
    pub fn new(inner: R, parallel: bool) -> Self {
        Reader {
            inner,
            parallel,
            pending: VecDeque::new(),
            data: Arc::default(),
            pos: 0,
            error: None,
            done: false,
            last_empty: false,
        }
    }

    fn fill(&mut self) {
        // Groups are the same for any number of threads: the input's format is told from the start
        // of the first.
        let ahead = if self.parallel {
            (rayon::current_num_threads() + 2).min(MAX_GROUPS)
        } else {
            1
        };
        while !self.done && self.pending.len() < ahead {
            // The frames back to back, and where each ends.
            let (mut frames, mut ends) = (Vec::new(), Vec::with_capacity(GROUP));
            // Reported after the data of the frames before it.
            let mut error = None;
            while !self.done && ends.len() < GROUP {
                match read_frame(&mut self.inner, &mut frames) {
                    Ok(true) => {
                        self.last_empty = frames.ends_with(&[0; 4]);
                        ends.push(frames.len());
                    }
                    Ok(false) => {
                        // Input cut at a block boundary would otherwise end silently, losing the
                        // rest.
                        if !self.last_empty {
                            error = Some(invalid(
                                "input ends without the BGZF end-of-file marker; it is probably truncated",
                            ));
                        }
                        self.done = true;
                    }
                    Err(e) => {
                        error = Some(e);
                        self.done = true;
                    }
                }
            }
            self.pending
                .push_back(submit(self.parallel && !ends.is_empty(), move || {
                    inflate_group(&frames, &ends, error)
                }));
        }
    }

    /// Whether there is data left; if so, `data[pos..]` is not empty.
    fn more(&mut self) -> io::Result<bool> {
        while self.pos == self.data.len() {
            if let Some(e) = self.error.take() {
                return Err(e);
            }
            self.fill();
            let Some(rx) = self.pending.pop_front() else {
                return Ok(false);
            };
            let t0 = std::time::Instant::now();
            let (data, error) = wait_for(&rx)
                .unwrap_or_else(|| (Vec::new(), Some(io::Error::other("BGZF worker stopped"))));
            INFLATE_WAIT.fetch_add(
                t0.elapsed().as_nanos() as u64,
                std::sync::atomic::Ordering::Relaxed,
            );
            self.data = Arc::new(data);
            self.pos = 0;
            self.error = error;
        }
        Ok(true)
    }

    /// Move the next BAM record, with the size it starts with, to the end of `cut`; false at the
    /// end of the input. Only the size is read here: the thread that reads the input is the one
    /// all others wait for, and data that another core has just written is slow to read when the
    /// two do not share a cache (#119). Errors are those of noodles' `read_record`, but for a
    /// record whose fields do not fit its size, which is found when the record is read from `cut`.
    pub fn cut_bam_record(&mut self, cut: &mut Cut) -> io::Result<bool> {
        if !self.more()? {
            return Ok(false);
        }
        let size = match self.data[self.pos..].first_chunk() {
            Some(size) => {
                let size = *size;
                self.cut(size.len(), cut)?;
                size
            }
            // Split between two groups.
            None => {
                let mut size = [0; 4];
                for b in &mut size {
                    self.cut(1, cut)?;
                    *b = self.data[self.pos - 1];
                }
                size
            }
        };
        let size = u32::from_le_bytes(size) as usize;
        if size < MIN_BAM_RECORD {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        self.cut(size, cut)?;
        Ok(true)
    }

    /// Move the next `n` bytes to the end of `cut`.
    fn cut(&mut self, mut n: usize, cut: &mut Cut) -> io::Result<()> {
        while n > 0 {
            if !self.more()? {
                // As `Read::read_exact`.
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "failed to fill whole buffer",
                ));
            }
            let start = self.pos;
            let len = n.min(self.data.len() - start);
            self.pos += len;
            n -= len;
            match cut.pieces.back_mut() {
                Some((data, range)) if range.end == start && Arc::ptr_eq(data, &self.data) => {
                    range.end = self.pos;
                }
                _ => cut
                    .pieces
                    .push_back((Arc::clone(&self.data), start..self.pos)),
            }
        }
        Ok(())
    }
}

/// The fixed-length fields of a BAM record (SAM spec §4.2).
const MIN_BAM_RECORD: usize = 32;

/// A stretch of the decompressed stream, read again where it lies: cutting it out of a [`Reader`]
/// copies no data ([`Reader::cut_bam_record`]).
#[derive(Default)]
pub struct Cut {
    pieces: VecDeque<(Arc<Vec<u8>>, Range<usize>)>,
}

impl Read for Cut {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let Some((data, range)) = self.pieces.front_mut() else {
            return Ok(0);
        };
        let n = buf.len().min(range.len());
        buf[..n].copy_from_slice(&data[range.start..range.start + n]);
        range.start += n;
        if range.start == range.end {
            self.pieces.pop_front();
        }
        Ok(n)
    }
}

impl<R: Read> Read for Reader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let data = self.fill_buf()?;
        let n = buf.len().min(data.len());
        buf[..n].copy_from_slice(&data[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl<R: Read> BufRead for Reader<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.more()?;
        Ok(&self.data[self.pos..])
    }

    fn consume(&mut self, n: usize) {
        self.pos += n;
    }
}

/// Append one whole BGZF frame to `frames`; false at the end of the input.
fn read_frame(r: &mut impl Read, frames: &mut Vec<u8>) -> io::Result<bool> {
    let mut frame = [0; HEADER_SIZE];
    let mut got = 0;
    while got < HEADER_SIZE {
        match r.read(&mut frame[got..]) {
            Ok(0) if got == 0 => return Ok(false),
            Ok(0) => return Err(invalid(CUT_SHORT)),
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    let valid = frame[0..4] == [0x1f, 0x8b, 0x08, 0x04]
        && frame[10..12] == [6, 0]
        && frame[12..14] == *b"BC"
        && frame[14..16] == [2, 0];
    if !valid {
        return Err(invalid("invalid BGZF header"));
    }
    let size = usize::from(u16::from_le_bytes([frame[16], frame[17]])) + 1;
    if size < HEADER_SIZE + TRAILER_SIZE {
        return Err(invalid("invalid BGZF block size"));
    }
    let start = frames.len();
    frames.extend_from_slice(&frame);
    frames.resize(start + size, 0);
    r.read_exact(&mut frames[start + HEADER_SIZE..])
        .map_err(|e| {
            if e.kind() == io::ErrorKind::UnexpectedEof {
                invalid(CUT_SHORT)
            } else {
                e
            }
        })?;
    Ok(true)
}

/// Inflate frames that lie back to back, each up to one of `ends`. The first that is invalid ends
/// the data; otherwise `error` follows it.
fn inflate_group(frames: &[u8], ends: &[usize], error: Option<io::Error>) -> Inflated {
    let mut data = Vec::with_capacity(ends.len() * MAX_ISIZE);
    let mut start = 0;
    for &end in ends {
        let from = data.len();
        if let Err(e) = inflate(&frames[start..end], &mut data) {
            data.truncate(from);
            return (data, Some(e));
        }
        start = end;
    }
    (data, error)
}

/// Append one frame's data to `out`; after an error, `out` can hold part of it.
fn inflate(frame: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let (body, trailer) = frame.split_at(frame.len() - TRAILER_SIZE);
    let crc = u32::from_le_bytes(trailer[..4].try_into().unwrap());
    let isize = u32::from_le_bytes(trailer[4..].try_into().unwrap()) as usize;
    if isize > MAX_ISIZE {
        return Err(invalid("invalid BGZF ISIZE"));
    }
    let from = out.len();
    out.resize(from + isize, 0);
    let data = &mut out[from..];
    let status = zlib_rs::Inflate::new(false, WINDOW_BITS)
        .decompress(&body[HEADER_SIZE..], data, zlib_rs::InflateFlush::Finish)
        .map_err(|_| invalid("invalid BGZF block data"))?;
    if status != zlib_rs::Status::StreamEnd {
        return Err(invalid("invalid BGZF block data"));
    }
    if zlib_rs::crc32::crc32(0, &out[from..]) != crc {
        return Err(invalid("block data checksum mismatch"));
    }
    Ok(())
}

pub struct Writer<W: Write> {
    inner: W,
    parallel: bool,
    buf: Vec<u8>,
    pending: VecDeque<Pending>,
}

impl<W: Write> Writer<W> {
    pub fn new(inner: W, parallel: bool) -> Self {
        Writer {
            inner,
            parallel,
            buf: Vec::with_capacity(MAX_BUF_SIZE),
            pending: VecDeque::new(),
        }
    }

    /// Write the finished blocks at the front; wait for the oldest while too many are in flight.
    fn drain(&mut self, keep: usize) -> io::Result<()> {
        while let Some(rx) = self.pending.front() {
            let frame = if self.pending.len() > keep {
                wait(self.pending.pop_front().unwrap())?
            } else {
                match rx.try_recv() {
                    Ok(result) => {
                        self.pending.pop_front();
                        result?
                    }
                    Err(mpsc::TryRecvError::Empty) => return Ok(()),
                    Err(mpsc::TryRecvError::Disconnected) => {
                        return Err(io::Error::other("BGZF worker stopped"));
                    }
                }
            };
            self.inner.write_all(&frame)?;
        }
        Ok(())
    }

    /// Write every remaining block and the end-of-file marker.
    pub fn finish(&mut self) -> io::Result<()> {
        self.flush()?;
        self.drain(0)?;
        self.inner.write_all(&EOF_BLOCK)?;
        self.inner.flush()
    }
}

impl<W: Write> Write for Writer<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = buf.len().min(MAX_BUF_SIZE - self.buf.len());
        self.buf.extend_from_slice(&buf[..n]);
        if self.buf.len() == MAX_BUF_SIZE {
            self.flush()?;
        }
        Ok(n)
    }

    /// Ends the current block, as noodles-bgzf does; the block is written once compressed.
    fn flush(&mut self) -> io::Result<()> {
        if !self.buf.is_empty() {
            let data = std::mem::replace(&mut self.buf, Vec::with_capacity(MAX_BUF_SIZE));
            self.pending
                .push_back(submit(self.parallel, move || deflate(&data)));
        }
        self.drain(depth(self.parallel))
    }
}

/// One BGZF frame holding `data` (at most `MAX_BUF_SIZE` bytes).
fn deflate(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut cdata = vec![0; zlib_rs::compress_bound(data.len())];
    let mut len = None;
    for level in [LEVEL, 0] {
        let mut encoder = zlib_rs::Deflate::new(level, false, WINDOW_BITS);
        let status = encoder
            .compress(data, &mut cdata, zlib_rs::DeflateFlush::Finish)
            .map_err(|_| io::Error::other("BGZF compression failed"))?;
        if status != zlib_rs::Status::StreamEnd {
            return Err(io::Error::other("BGZF compression failed"));
        }
        let n = encoder.total_out() as usize;
        if n <= MAX_BUF_SIZE + LEVEL_0_OVERHEAD {
            len = Some(n);
            break;
        }
    }
    let len = len.ok_or_else(|| io::Error::other("BGZF block does not fit"))?;
    let size = HEADER_SIZE + len + TRAILER_SIZE;
    let mut frame = Vec::with_capacity(size);
    frame.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0,
    ]);
    frame.extend_from_slice(&((size - 1) as u16).to_le_bytes());
    frame.extend_from_slice(&cdata[..len]);
    frame.extend_from_slice(&zlib_rs::crc32::crc32(0, data).to_le_bytes());
    frame.extend_from_slice(&(data.len() as u32).to_le_bytes());
    Ok(frame)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Records read through `cut_bam_record`, `per_cut` at a time, and through noodles' reader
    /// over the same stream: the bytes of each (as `Debug`), then the error, if any.
    fn records_both_ways(data: &[u8], per_cut: usize, parallel: bool) -> [Vec<String>; 2] {
        let mut out = [Vec::new(), Vec::new()];
        let mut record = noodles::bam::Record::default();
        let mut reader = Reader::new(data, parallel);
        'cuts: loop {
            let (mut cut, mut n, mut end) = (Cut::default(), 0, None);
            while n < per_cut && end.is_none() {
                match reader.cut_bam_record(&mut cut) {
                    Ok(true) => n += 1,
                    Ok(false) => end = Some("end".to_string()),
                    Err(e) => end = Some(e.to_string()),
                }
            }
            let mut from_cut = noodles::bam::io::Reader::from(cut);
            for _ in 0..n {
                match from_cut.read_record(&mut record) {
                    Ok(_) => out[0].push(format!("{record:?}")),
                    Err(e) => {
                        out[0].push(e.to_string());
                        break 'cuts;
                    }
                }
            }
            if let Some(end) = end {
                out[0].push(end);
                break;
            }
        }
        let mut reader = noodles::bam::io::Reader::from(Reader::new(data, parallel));
        loop {
            match reader.read_record(&mut record) {
                Ok(0) => out[1].push("end".into()),
                Ok(_) => {
                    out[1].push(format!("{record:?}"));
                    continue;
                }
                Err(e) => out[1].push(e.to_string()),
            }
            return out;
        }
    }

    /// Records cut out without reading them equal those read in order, for any block size (sizes
    /// and records then lie across blocks and groups), and so do the errors of cut or damaged data.
    #[test]
    fn cut_records_equal_records_read() {
        // Records of 0 to 6 bases: size, fixed fields, name, bases, quality scores.
        let mut data = Vec::new();
        for i in 0..200u32 {
            let bases = i % 7;
            let size = 32 + 2 + bases.div_ceil(2) + bases;
            data.extend_from_slice(&size.to_le_bytes());
            let mut fixed = [0xff; 32];
            fixed[8] = 2;
            fixed[12..16].copy_from_slice(&[0, 0, 4, 0]);
            fixed[16..20].copy_from_slice(&bases.to_le_bytes());
            fixed[28..].copy_from_slice(&i.to_le_bytes());
            data.extend_from_slice(&fixed);
            data.extend_from_slice(b"r\0");
            data.resize(data.len() + (size - 34) as usize, 0x11);
        }
        let compress = |data: &[u8], block: usize| {
            let mut w = Writer::new(Vec::new(), false);
            for block in data.chunks(block) {
                w.write_all(block).unwrap();
                w.flush().unwrap();
            }
            w.finish().unwrap();
            w.inner
        };
        for (block, parallel) in [
            (1, false),
            (3, true),
            (50, false),
            (1000, true),
            (65000, false),
        ] {
            let whole = compress(&data, block);
            let [cut, read] = records_both_ways(&whole, 7, parallel);
            assert_eq!(cut.len(), 201);
            assert_eq!(cut, read, "blocks of {block}");
            let mut small = data.clone();
            small[..4].copy_from_slice(&31u32.to_le_bytes());
            let mut huge = data.clone();
            huge[..4].copy_from_slice(&100_000_000u32.to_le_bytes());
            let mut name = data.clone();
            name[4 + 8] = 0xff; // a name longer than the record
            for damaged in [
                compress(&data[..data.len() - 1], block),
                compress(&data[..36 + 2 + 2], block),
                compress(&small, block),
                compress(&huge, block),
                compress(&name, block),
                whole[..whole.len() / 2].to_vec(),
                whole[..whole.len() - EOF_BLOCK.len()].to_vec(),
            ] {
                let [cut, read] = records_both_ways(&damaged, 7, parallel);
                assert_ne!(cut.last().unwrap(), "end");
                assert_eq!(cut, read, "blocks of {block}");
            }
        }
    }

    /// Same bytes as noodles-bgzf's writer, which wrote pmdshodh's BAMs before this module.
    #[test]
    fn output_matches_noodles_bgzf_for_any_thread_setting() {
        let data: Vec<u8> = (0..300_000u32)
            .flat_map(|i| (i * 7 % 251).to_le_bytes())
            .collect();
        let mut expected = noodles::bgzf::io::Writer::new(Vec::new());
        expected.write_all(&data[..1000]).unwrap();
        expected.flush().unwrap();
        expected.write_all(&data[1000..]).unwrap();
        let expected = expected.finish().unwrap();
        for parallel in [false, true] {
            let mut w = Writer::new(Vec::new(), parallel);
            w.write_all(&data[..1000]).unwrap();
            w.flush().unwrap();
            w.write_all(&data[1000..]).unwrap();
            w.finish().unwrap();
            assert!(w.inner == expected, "parallel = {parallel}");
            let mut back = Vec::new();
            Reader::new(&w.inner[..], parallel)
                .read_to_end(&mut back)
                .unwrap();
            assert!(back == data, "round trip, parallel = {parallel}");
        }
    }

    #[test]
    fn truncated_and_corrupt_input_is_an_error() {
        let mut w = Writer::new(Vec::new(), false);
        w.write_all(b"pmdshodh").unwrap();
        w.finish().unwrap();
        let good = w.inner;
        let read = |bytes: &[u8]| {
            let mut out = Vec::new();
            Reader::new(bytes, false)
                .read_to_end(&mut out)
                .map(|_| out)
                .map_err(|e| e.to_string())
        };
        assert_eq!(read(&good).unwrap(), b"pmdshodh");
        assert_eq!(read(&good[..10]).unwrap_err(), CUT_SHORT);
        assert_eq!(read(&good[..30]).unwrap_err(), CUT_SHORT);
        let mut bad = good.clone();
        bad[good.len() - 28 - 8] ^= 1; // CRC of the data block
        assert_eq!(read(&bad).unwrap_err(), "block data checksum mismatch");
        let mut bad = good.clone();
        bad[12] = b'X';
        assert_eq!(read(&bad).unwrap_err(), "invalid BGZF header");
        // Whole blocks but no end-of-file marker: the data is read, then the end is an error.
        let eof = "input ends without the BGZF end-of-file marker; it is probably truncated";
        assert_eq!(read(&good[..good.len() - 28]).unwrap_err(), eof);
        assert_eq!(read(&[]).unwrap_err(), eof);
    }
}
