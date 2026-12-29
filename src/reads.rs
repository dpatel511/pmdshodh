//! Classify one alignment record: skip it (with a reason), reject it (invalid data) or score it.

use noodles::sam::alignment::Record;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::{Tag, Value};

use crate::damage::{DamageCounts, PatternCounts};
use crate::sites::{
    CigarOp, ReadScore, Settings, md_from_reference, reference_along_read,
    reference_along_read_from_fasta, reference_along_read_pmdtools, score_read,
};

/// Read-level filters (PMDtools `-m`, `--noclips`, `--noindels`; and `--skip-flags`).
#[derive(Debug, Clone, Copy, Default)]
pub struct ReadFilters {
    pub min_mapq: u8,
    pub no_clips: bool,
    pub no_indels: bool,
    /// SAM flag bits from [`SKIP_FLAGS`]: a mapped read with any of them is skipped.
    pub skip_flags: u16,
}

/// The flags `--skip-flags` accepts and their SAM bits, in the order the summary lists them.
pub const SKIP_FLAGS: [(&str, u16); 4] = [
    ("secondary", 0x100),
    ("supplementary", 0x800),
    ("duplicate", 0x400),
    ("qcfail", 0x200),
];

impl ReadFilters {
    /// The names of the flags in `skip_flags`, in [`SKIP_FLAGS`] order.
    pub fn skip_flag_names(&self) -> Vec<&'static str> {
        SKIP_FLAGS
            .iter()
            .filter(|(_, bit)| self.skip_flags & bit != 0)
            .map(|(name, _)| *name)
            .collect()
    }
}

/// Why a read was not scored. Every skipped read is counted by reason.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum SkipReason {
    Unmapped,
    LowMapq,
    Clipped,
    Indel,
    UnsupportedCigar,
    NoSequence,
    NoQualities,
    /// `--pmdtools-compat` only: the rebuilt reference has no A, C, G or T (audit finding B5).
    NoReferenceBases,
    /// `--pmdtools-compat` only: SEQ is 1 base, which PMDtools drops (audit finding B8).
    TooShort,
    /// `--skip-flags`: a mapped read with a listed flag.
    Flags,
}

impl SkipReason {
    pub const ALL: [SkipReason; 10] = [
        SkipReason::Unmapped,
        SkipReason::LowMapq,
        SkipReason::Clipped,
        SkipReason::Indel,
        SkipReason::UnsupportedCigar,
        SkipReason::NoSequence,
        SkipReason::NoQualities,
        SkipReason::NoReferenceBases,
        SkipReason::TooShort,
        SkipReason::Flags,
    ];

    pub fn name(self) -> &'static str {
        match self {
            SkipReason::Unmapped => "unmapped",
            SkipReason::LowMapq => "min_mapq",
            SkipReason::Clipped => "clips",
            SkipReason::Indel => "indels",
            SkipReason::UnsupportedCigar => "unsupported_cigar",
            SkipReason::NoSequence => "no_sequence",
            SkipReason::NoQualities => "no_qualities",
            SkipReason::NoReferenceBases => "no_reference_bases",
            SkipReason::TooShort => "too_short",
            SkipReason::Flags => "skip_flags",
        }
    }
}

/// How a scored read's MD tag compared with the reference given with `-r`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MdCheck {
    /// No `-r`: reference bases came from MD.
    NotChecked,
    /// `-r` given; the read has no MD tag.
    Absent,
    /// `-r` given; MD gives the same reference bases.
    Agrees,
    /// `-r` given; MD is invalid or gives other reference bases (written before realignment, or
    /// against reference N bases that the aligner replaced, as bwa does).
    Disagrees,
}

/// Result of looking at one read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Outcome {
    /// Scored; `length` is the SEQ length.
    Scored {
        score: ReadScore,
        length: usize,
        md: MdCheck,
    },
    Skipped(SkipReason),
}

/// Look at one record. `Err` means the record is invalid input (e.g. a mapped read without MD).
/// Scored reads are also added to `damage` and `pattern`, if given.
pub fn process(
    record: &dyn Record,
    settings: &Settings,
    filters: &ReadFilters,
    reference: Option<&[u8]>,
    damage: Option<&mut DamageCounts>,
    pattern: Option<&mut PatternCounts>,
) -> Result<Outcome, String> {
    with_fields(record, |fields| {
        process_fields(fields, settings, filters, reference, damage, pattern)
    })
}

/// [`process`] for a BAM record, reading its fields directly instead of through the generic
/// record trait (no boxed per-base iterators). Same outcomes and messages.
pub fn process_bam(
    record: &noodles::bam::Record,
    settings: &Settings,
    filters: &ReadFilters,
    reference: Option<&[u8]>,
    damage: Option<&mut DamageCounts>,
    pattern: Option<&mut PatternCounts>,
) -> Result<Outcome, String> {
    with_bam_fields(record, |fields| {
        process_fields(fields, settings, filters, reference, damage, pattern)
    })
}

/// Whether [`process`] skips a mapped read without its reference bases or its SEQ bases: a
/// `--skip-flags` flag, or any skip reason it finds before scoring (#165). A read it rejects as
/// invalid is not skipped. (Unmapped reads never get a reference window.)
///
/// A skipped read needs no reference window, so with `-r` one whose window cannot be fetched (it
/// runs past the end of its reference sequence, or `-r` lacks that sequence) is skipped as it is
/// without `-r`. Reading only the SEQ length keeps this safe for CRAM reads past their reference
/// end, whose bases noodles cannot rebuild (audit finding B9).
pub fn skipped_before_scoring(
    record: &dyn Record,
    settings: &Settings,
    filters: &ReadFilters,
) -> bool {
    with_fields(record, |fields| skipped_fields(fields, settings, filters))
}

/// [`skipped_before_scoring`] for a BAM record, with the fields [`process_bam`] reads.
pub fn skipped_before_scoring_bam(
    record: &noodles::bam::Record,
    settings: &Settings,
    filters: &ReadFilters,
) -> bool {
    with_bam_fields(record, |fields| skipped_fields(fields, settings, filters))
}

fn skipped_fields(record: &Fields<'_>, settings: &Settings, filters: &ReadFilters) -> bool {
    let Ok(flags) = (record.flags)() else {
        return false;
    };
    flags.bits() & filters.skip_flags != 0
        || matches!(checks(record, settings, filters), Ok(Err(_)))
}

fn with_fields<T>(record: &dyn Record, f: impl FnOnce(&Fields<'_>) -> T) -> T {
    f(&Fields {
        flags: &|| record.flags(),
        mapping_quality: &|| record.mapping_quality().transpose(),
        cigar: &|| record.cigar().iter().collect(),
        sequence_len: &|| record.sequence().len(),
        sequence: &|| record.sequence().iter().collect(),
        quality_scores: &|| record.quality_scores().iter().collect(),
        md: &|| record.data().get(&Tag::MISMATCHED_POSITIONS),
    })
}

fn with_bam_fields<T>(record: &noodles::bam::Record, f: impl FnOnce(&Fields<'_>) -> T) -> T {
    f(&Fields {
        flags: &|| Ok(record.flags()),
        mapping_quality: &|| Ok(record.mapping_quality()),
        cigar: &|| record.cigar().iter().collect(),
        sequence_len: &|| record.sequence().len(),
        sequence: &|| bam_bases(record.sequence()),
        quality_scores: &|| Ok(record.quality_scores().as_ref().to_vec()),
        md: &|| record.data().get(&Tag::MISMATCHED_POSITIONS),
    })
}

/// A BAM record's bases, decoded two per byte from their 4-bit packing; the same bases as
/// noodles' iterator, which decodes one per call (#141).
fn bam_bases(sequence: noodles::bam::record::Sequence<'_>) -> Vec<u8> {
    const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let n = sequence.len();
    let packed = &sequence.as_bytes()[..n.div_ceil(2)];
    let mut bases = vec![0; 2 * packed.len()];
    for (out, &pair) in bases.as_chunks_mut::<2>().0.iter_mut().zip(packed) {
        out[0] = BASES[usize::from(pair >> 4)];
        out[1] = BASES[usize::from(pair & 0xf)];
    }
    bases.truncate(n);
    bases
}

type Field<'a, T> = &'a dyn Fn() -> T;

/// Field accessors, called only when needed, so a skipped read is not decoded further.
struct Fields<'a> {
    flags: Field<'a, std::io::Result<noodles::sam::alignment::record::Flags>>,
    mapping_quality:
        Field<'a, std::io::Result<Option<noodles::sam::alignment::record::MappingQuality>>>,
    cigar: Field<'a, std::io::Result<Vec<noodles::sam::alignment::record::cigar::Op>>>,
    /// The SEQ length, without decoding the bases.
    sequence_len: Field<'a, usize>,
    sequence: Field<'a, Vec<u8>>,
    quality_scores: Field<'a, std::io::Result<Vec<u8>>>,
    md: Field<'a, Option<std::io::Result<Value<'a>>>>,
}

/// `reference`: with `-r`, the reference bases from the alignment start, `reference_span` long.
///
/// Unmapped reads (flag 4) are skipped. PMDtools ignores flags, so with `--pmdtools-compat` a read
/// flagged unmapped that still has an alignment (bwa writes CIGAR and MD for reads overhanging a
/// reference end) is scored from its MD as PMDtools scores it; one with no alignment, or one that
/// cannot be scored, still counts as unmapped (audit finding B4). No reference window is fetched
/// for unmapped reads, since they may overhang the reference.
///
/// `--skip-flags` applies in both modes, after the unmapped check: a mapped read with a listed
/// flag counts as `skip_flags`; an unmapped one still counts as unmapped, and compat does not
/// score it.
fn process_fields(
    record: &Fields<'_>,
    settings: &Settings,
    filters: &ReadFilters,
    reference: Option<&[u8]>,
    damage: Option<&mut DamageCounts>,
    pattern: Option<&mut PatternCounts>,
) -> Result<Outcome, String> {
    let flags = (record.flags)().map_err(|e| format!("invalid FLAG: {e}"))?;
    let flagged = flags.bits() & filters.skip_flags != 0;
    if !flags.is_unmapped() {
        if flagged {
            return Ok(Outcome::Skipped(SkipReason::Flags));
        }
        return score_fields(record, settings, filters, reference, damage, pattern);
    }
    let placed =
        settings.pmdtools_compat && !flagged && (record.cigar)().is_ok_and(|c| !c.is_empty());
    if !placed {
        return Ok(Outcome::Skipped(SkipReason::Unmapped));
    }
    Ok(
        score_fields(record, settings, filters, None, damage, pattern)
            .unwrap_or(Outcome::Skipped(SkipReason::Unmapped)),
    )
}

fn score_fields(
    record: &Fields<'_>,
    settings: &Settings,
    filters: &ReadFilters,
    reference: Option<&[u8]>,
    damage: Option<&mut DamageCounts>,
    pattern: Option<&mut PatternCounts>,
) -> Result<Outcome, String> {
    let flags = (record.flags)().map_err(|e| format!("invalid FLAG: {e}"))?;
    let Checked { cigar, qual } = match checks(record, settings, filters)? {
        Ok(checked) => checked,
        Err(reason) => return Ok(Outcome::Skipped(reason)),
    };
    let seq = (record.sequence)();

    let reverse = flags.is_reverse_complemented();
    // `refs` is the correct reconstruction; with compat, scoring and the damage tables use
    // PMDtools' (`compat_refs`), and the pattern counters still use `refs`.
    let (refs, compat_refs, md_check) = match reference {
        // `-r`: the reference is the truth; MD, if present, is only compared with it.
        Some(window) => {
            let refs = reference_along_read_from_fasta(&seq, &cigar, window)?;
            let md_check = match (record.md)() {
                None => MdCheck::Absent,
                Some(Ok(Value::String(md))) => {
                    match reference_along_read(&seq, &cigar, md.as_ref()) {
                        // MD can only give a `=` read base back as `=`.
                        Ok(from_md)
                            if from_md
                                .iter()
                                .zip(&refs)
                                .zip(&seq)
                                .all(|((m, r), &b)| m == r || b == b'=') =>
                        {
                            MdCheck::Agrees
                        }
                        _ => MdCheck::Disagrees,
                    }
                }
                Some(_) => MdCheck::Disagrees,
            };
            // As `samtools calmd | pmdtools`: PMDtools' reconstruction of a calmd MD tag.
            let compat_refs = settings.pmdtools_compat.then(|| {
                let md = md_from_reference(&seq, &cigar, window);
                reference_along_read_pmdtools(&seq, &cigar, &md, reverse)
            });
            (refs, compat_refs, md_check)
        }
        None => {
            let md = match (record.md)() {
                None => {
                    return Err(
                        "mapped read has no MD tag (pass the reference with -r, or add MD with samtools calmd)"
                            .into(),
                    );
                }
                Some(Ok(Value::String(md))) => md.to_vec(),
                Some(Ok(_)) => return Err("MD tag is not a string".into()),
                Some(Err(e)) => return Err(format!("invalid MD tag: {e}")),
            };
            // Always validate with the correct reconstruction, so invalid records are rejected in both modes.
            let refs = reference_along_read(&seq, &cigar, &md)?;
            let compat_refs = settings
                .pmdtools_compat
                .then(|| reference_along_read_pmdtools(&seq, &cigar, &md, reverse));
            (refs, compat_refs, MdCheck::NotChecked)
        }
    };
    let scoring_refs = compat_refs.as_deref().unwrap_or(&refs);
    // PMDtools drops a read whose rebuilt reference has no uppercase A, C, G or T ("bad reference
    // sequence reconstruction"): all N, all `=` read bases, or lowercase MD letters (black-box
    // probes, docs/blackbox.md 1.6e). Default mode scores such a read: it has no sites.
    if settings.pmdtools_compat
        && !scoring_refs
            .iter()
            .any(|r| matches!(r, Some(b'A' | b'C' | b'G' | b'T')))
    {
        return Ok(Outcome::Skipped(SkipReason::NoReferenceBases));
    }
    // `=` read bases mean "same as the reference" (`samtools calmd -e` writes them). They are
    // resolved from `-r` for scoring; from MD alone their reference base is unknown. PMDtools
    // never counts them as C or G, and `--pmdtools-compat` keeps that. Kept records are written
    // unchanged.
    let seq = if settings.pmdtools_compat || !seq.contains(&b'=') {
        seq
    } else if reference.is_some() {
        seq.iter()
            .zip(&refs)
            .map(|(&b, r)| match (b, r) {
                (b'=', Some(r)) => *r,
                _ => b,
            })
            .collect()
    } else {
        return Err(
            "read has '=' bases, whose reference bases MD does not give (pass the reference with -r)"
                .into(),
        );
    };
    if let Some(d) = damage {
        d.add_read(&seq, &qual, scoring_refs, reverse, settings);
    }
    if let Some(p) = pattern {
        p.add_read(&seq, &qual, &refs, reverse, settings.min_baseq);
    }
    Ok(Outcome::Scored {
        score: score_read(&seq, &qual, scoring_refs, reverse, settings),
        length: seq.len(),
        md: md_check,
    })
}

/// A read that passed the checks before scoring: its CIGAR and QUAL.
struct Checked {
    cigar: Vec<CigarOp>,
    qual: Vec<u8>,
}

/// The longest CIGAR operation BAM can store: its lengths have 28 bits.
const MAX_CIGAR_LENGTH: usize = (1 << 28) - 1;

/// SAM text can hold any CIGAR length. One too long for BAM is invalid, as in samtools; adding such
/// lengths up could wrap round to a short alignment (#194).
pub fn check_cigar_length(n: usize) -> Result<(), String> {
    if n > MAX_CIGAR_LENGTH {
        return Err(format!(
            "CIGAR length {n} is above {MAX_CIGAR_LENGTH}, the longest BAM can store"
        ));
    }
    Ok(())
}

/// The checks before scoring, which need neither the reference nor the SEQ bases: the read's
/// CIGAR and QUAL to score it with, or why it is skipped. `Err` means invalid input.
fn checks(
    record: &Fields<'_>,
    settings: &Settings,
    filters: &ReadFilters,
) -> Result<Result<Checked, SkipReason>, String> {
    // A missing mapping quality (255) is kept by any threshold, as in PMDtools.
    let mapq = match (record.mapping_quality)().map_err(|e| format!("invalid MAPQ: {e}"))? {
        Some(m) => m.get(),
        None => 255,
    };
    if mapq < filters.min_mapq {
        return Ok(Err(SkipReason::LowMapq));
    }

    let mut cigar = Vec::new();
    for op in (record.cigar)().map_err(|e| format!("invalid CIGAR: {e}"))? {
        let n = op.len();
        check_cigar_length(n)?;
        cigar.push(match op.kind() {
            Kind::Match => CigarOp::Match(n),
            Kind::SequenceMatch => CigarOp::SequenceMatch(n),
            Kind::SequenceMismatch => CigarOp::SequenceMismatch(n),
            Kind::Insertion => CigarOp::Insertion(n),
            Kind::Deletion => CigarOp::Deletion(n),
            Kind::SoftClip => CigarOp::SoftClip(n),
            Kind::HardClip => CigarOp::HardClip(n),
            Kind::Skip | Kind::Pad => CigarOp::Unsupported,
        });
    }
    if cigar.contains(&CigarOp::Unsupported) {
        return Ok(Err(SkipReason::UnsupportedCigar));
    }
    let has = |f: fn(&CigarOp) -> bool| cigar.iter().any(f);
    if filters.no_clips && has(|op| matches!(op, CigarOp::SoftClip(_) | CigarOp::HardClip(_))) {
        return Ok(Err(SkipReason::Clipped));
    }
    // PMDtools drops every read with a hard clip, whatever its flags, with the message it gives
    // for `N` and `P` (docs/blackbox.md 1.6f, audit finding B6). Default mode scores them (D3).
    if settings.pmdtools_compat && has(|op| matches!(op, CigarOp::HardClip(_))) {
        return Ok(Err(SkipReason::UnsupportedCigar));
    }
    if filters.no_indels && has(|op| matches!(op, CigarOp::Insertion(_) | CigarOp::Deletion(_))) {
        return Ok(Err(SkipReason::Indel));
    }

    let seq_len = (record.sequence_len)();
    if seq_len == 0 {
        return Ok(Err(SkipReason::NoSequence));
    }
    let qual = (record.quality_scores)().map_err(|e| format!("invalid QUAL: {e}"))?;
    if qual.is_empty() || qual.iter().all(|&q| q == 255) {
        return Ok(Err(SkipReason::NoQualities));
    }
    if qual.len() != seq_len {
        return Err(format!(
            "QUAL has {} values but SEQ has {seq_len} bases",
            qual.len()
        ));
    }
    // PMDtools drops a read whose SEQ is 1 base, silently, whatever its CIGAR or flags
    // (docs/blackbox.md 1.6g, audit finding B8). Default mode scores it.
    if settings.pmdtools_compat && seq_len == 1 {
        return Ok(Err(SkipReason::TooShort));
    }
    Ok(Ok(Checked { cigar, qual }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::alignment::{io::Write as _, record_buf::RecordBuf};

    #[test]
    fn bam_bases_are_the_bases_noodles_decodes() {
        let header = noodles::sam::Header::default();
        let all = b"=ACMGRSVTWYHKDBN";
        for bases in [&b""[..], b"A", b"ACGTN", &all[..], &all[..15]] {
            let buf = RecordBuf::builder()
                .set_sequence(bases.to_vec().into())
                .build();
            let mut writer = noodles::bam::io::Writer::from(Vec::new());
            writer.write_alignment_record(&header, &buf).unwrap();
            let mut reader = noodles::bam::io::Reader::from(&writer.get_ref()[..]);
            let mut record = noodles::bam::Record::default();
            reader.read_record(&mut record).unwrap();
            let decoded: Vec<u8> = record.sequence().iter().collect();
            assert_eq!(bam_bases(record.sequence()), decoded);
            assert_eq!(decoded, bases);
        }
    }
}
