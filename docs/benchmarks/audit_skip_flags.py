"""Real-data check of --skip-flags (milestone 15, #94): skipping reads by flag inside pmdshodh must
give the same scores and kept reads as removing them beforehand with `samtools view -F`. Run under
WSL with samtools, bowtie2 and bwa on PATH:
    python3 -I docs/benchmarks/audit_skip_flags.py <pmdshodh binary> <workdir>
Prints one PASS/FAIL/INFO line per check and exits 1 if any check fails.

Inputs (bench machine paths, /root/bench; all real reads):
  markdup_se     UKY001 mtDNA (ERR3991018, ss), bwa aln, duplicates marked by samtools markdup
                 (aligner sweep, docs/audit-0.3.md section 7)
  bwa_mem_pe     the same reads paired, bwa mem: supplementary alignments (aligner sweep)
  na12878_mt     NA12878 mtDNA slice (ds, modern): duplicates marked by its own pipeline; scored
                 with -r rCRS, since a few reads have no MD tag
  wolf_bt2_k5    200,000 reads of wolf library MCJ066-2 (ss; docs/fit-validation.md section 6.1),
                 realigned here with bowtie2 -k 5 to CanFam3.1 chrM, chr33 and chr34: secondary
                 alignments. QC-fail (0x200) is set here on a seeded 5% of its records, since no
                 file we have carries it.
  wolf_bwa_mem   the same 200,000 reads, bwa mem: supplementary alignments

For each input, mode (default, --pmdtools-compat) and flag set present in it (each flag alone, and
all four), with SKIP = `--skip-flags <set>` and PRE = `samtools view -h -F <mask>` piped in:
  score        score TSV with SKIP equals score TSV of PRE, line for line
  filter       filter -t 3 records with SKIP equal those of PRE (header lines excluded)
  counts       JSON: scored and kept equal PRE's; reads.skipped.skip_flags equals the mapped reads
               with any of the flags (samtools view -c -F 4 --rf <mask>); filters.skip_flags lists
               the set; reads.input is unchanged
  threads      score TSV with SKIP and -@ 4 equals -@ 1
and without the option, reads.skipped.skip_flags is 0."""
import json, os, random, subprocess, sys

BIN, W = sys.argv[1], sys.argv[2]
B = "/root/bench"
os.makedirs(W, exist_ok=True)
counts = {"PASS": 0, "FAIL": 0}
FLAGS = {"secondary": 0x100, "supplementary": 0x800, "duplicate": 0x400, "qcfail": 0x200}


def out(kind, msg):
    if kind in counts:
        counts[kind] += 1
    print(f"{kind} {msg}", flush=True)


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, text=True, capture_output=True, **kw).stdout


def prepare():
    """Build the two wolf inputs from the wolf library (fit-validation.md section 6.1)."""
    src = f"{B}/m10w/lib.MCJ066-2.md.bam"
    k5, mem = f"{W}/wolf_bt2_k5.bam", f"{W}/wolf_bwa_mem.bam"
    if os.path.exists(k5) and os.path.exists(mem):
        return
    ref = f"{W}/canfam3.sub.fa"
    sh(f"cp {B}/m10w/canfam3.sub.fa {ref}")
    fq = f"{W}/wolf.fq"
    # samtools fastq writes reverse-strand reads as sequenced (reverse-complemented back).
    sh(f"samtools view -u -F 0x904 {src} chr33 | samtools fastq - 2>/dev/null | head -n 800000 > {fq}")
    idx = f"{W}/canfam3.sub"
    sh(f"bowtie2-build --threads 8 -q {ref} {idx}")
    sh(f"bwa index {ref} 2>/dev/null")
    # QC-fail on a seeded 5% of the bowtie2 records (by line position, so it is reproducible).
    sam = sh(f"bowtie2 -p 8 -k 5 --rg-id wolf --rg SM:MCJ066-2 -x {idx} -U {fq} 2>/dev/null")
    rng = random.Random(15)
    with open(f"{W}/k5.sam", "w") as f:
        for line in sam.splitlines():
            if not line.startswith("@") and rng.random() < 0.05:
                r = line.split("\t")
                r[1] = str(int(r[1]) | 0x200)
                line = "\t".join(r)
            f.write(line + "\n")
    sh(f"samtools sort -o {k5} {W}/k5.sam && samtools index {k5}")
    sh(f"bwa mem -t 8 {ref} {fq} 2>/dev/null | samtools sort -o {mem} - && samtools index {mem}")


def present(bam):
    have = []
    for name, bit in FLAGS.items():
        n = int(sh(f"samtools view -c -F 4 --rf {bit} {bam}"))
        if n:
            have.append(name)
    return have


def summary(path):
    with open(path) as f:
        return json.load(f)


def records(bam):
    return [l for l in sh(f"samtools view {bam}").splitlines()]


def run(name, bam, library, ref, mode):
    lib = ["--library", library] + (["-r", ref] if ref else [])
    m = ["--pmdtools-compat"] if mode == "compat" else []
    opts = " ".join(lib + m)
    tag = f"{name} {mode}"
    base = f"{W}/{name}.{mode}"
    sh(f"{BIN} score --quiet {opts} {bam} -o {base}.none.tsv --summary {base}.none.json")
    j0 = summary(f"{base}.none.json")
    if j0["reads"]["skipped"].get("skip_flags") == 0 and j0["filters"]["skip_flags"] == []:
        out("PASS", f"{tag} no option: skip_flags 0, filters.skip_flags []")
    else:
        out("FAIL", f"{tag} no option: {j0['reads']['skipped'].get('skip_flags')} {j0['filters'].get('skip_flags')}")
    have = present(bam)
    sets = [[f] for f in have] + ([list(FLAGS)] if have else [])
    out("INFO", f"{tag} reads {j0['reads']['input']}, flags present {have or 'none'}")
    for s in sets:
        mask = sum(FLAGS[f] for f in s)
        lst = ",".join(s)
        t = f"{tag} skip {lst}"
        a, p = f"{base}.{mask}.skip", f"{base}.{mask}.pre"
        pre = f"samtools view -h -F {mask} {bam} |"
        sh(f"{BIN} score --quiet {opts} --skip-flags {lst} {bam} -o {a}.tsv --summary {a}.json")
        sh(f"{pre} {BIN} score --quiet {opts} - -o {p}.tsv --summary {p}.json")
        same = open(f"{a}.tsv").read() == open(f"{p}.tsv").read()
        out("PASS" if same else "FAIL", f"{t}: score TSV equals samtools -F {mask}")
        sh(f"{BIN} filter --quiet {opts} -t 3 --skip-flags {lst} {bam} -o {a}.bam --summary {a}.f.json")
        sh(f"{pre} {BIN} filter --quiet {opts} -t 3 - -o {p}.bam --summary {p}.f.json")
        ra, rp = records(f"{a}.bam"), records(f"{p}.bam")
        out("PASS" if ra == rp else "FAIL", f"{t}: filter -t 3 keeps the same {len(ra)} records as samtools -F {mask} ({len(rp)})")
        ja, jp, jf = summary(f"{a}.json"), summary(f"{p}.json"), summary(f"{a}.f.json")
        flagged = int(sh(f"samtools view -c -F 4 --rf {mask} {bam}"))
        ok = (ja["reads"]["scored"] == jp["reads"]["scored"]
              and jf["reads"]["kept"] == summary(f"{p}.f.json")["reads"]["kept"]
              and ja["reads"]["skipped"]["skip_flags"] == flagged
              and ja["filters"]["skip_flags"] == [f for f in FLAGS if f in s]
              and ja["reads"]["input"] == j0["reads"]["input"])
        out("PASS" if ok else "FAIL",
            f"{t}: scored {ja['reads']['scored']} (pre {jp['reads']['scored']}), kept {jf['reads']['kept']}, "
            f"skip_flags {ja['reads']['skipped']['skip_flags']} (samtools {flagged})")
        sh(f"{BIN} score --quiet {opts} -@ 4 --skip-flags {lst} {bam} -o {a}.t4.tsv")
        same = open(f"{a}.t4.tsv").read() == open(f"{a}.tsv").read()
        out("PASS" if same else "FAIL", f"{t}: -@ 4 equals -@ 1")


def main():
    prepare()
    inputs = [
        ("markdup_se", f"{B}/sweep/aln/markdup_se.bam", "ss", None),
        ("bwa_mem_pe", f"{B}/sweep/aln/bwa_mem_pe.bam", "ss", None),
        # A few of its reads have no MD tag, so it is scored against the rCRS (its MT sequence).
        ("na12878_mt", "/root/study/real/dl/NA12878.MT.bam", "ds", "/root/study/m8sep/rCRS.fa"),
        ("wolf_bt2_k5", f"{W}/wolf_bt2_k5.bam", "ss", None),
        ("wolf_bwa_mem", f"{W}/wolf_bwa_mem.bam", "ss", None),
    ]
    out("INFO", f"pmdshodh: {sh(f'{BIN} --version').strip()}; samtools: {sh('samtools --version').splitlines()[0]}")
    for name, bam, library, ref in inputs:
        for mode in ("default", "compat"):
            run(name, bam, library, ref, mode)
    print(f"TOTAL PASS {counts['PASS']} FAIL {counts['FAIL']}")
    sys.exit(1 if counts["FAIL"] else 0)


if __name__ == "__main__":
    main()
