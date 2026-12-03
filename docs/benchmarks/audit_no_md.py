"""Real-data check of scoring BAMs without MD tags (milestone 18, #98). Aligners that write no MD tag
(strobealign; minimap2 without --MD) or whose MD tags were removed (bowtie2) are scored with
`-r <reference>`; the reference result is the same BAM after `samtools calmd`, scored from its MD
tags. Run under WSL with samtools, strobealign, minimap2 and bowtie2 on PATH:
    python3 -I docs/benchmarks/audit_no_md.py <pmdshodh binary> <workdir>
Prints one PASS/FAIL/INFO line per check and exits 1 if any check fails.

Input: UKY001 mtDNA reads (ERR3991018, single-stranded library), single-end and paired, against the
rCRS (the aligner sweep, docs/audit-0.3.md section 7; /root/bench/sweep).

For each aligner and layout (single-end, paired), with NOMD = the aligner's BAM without MD tags and
CALMD = NOMD after `samtools calmd`, in --library ds and ss, default and --pmdtools-compat:
  nomd      NOMD has no MD tag; CALMD has one on every mapped read
  score     score TSV of NOMD with -r equals score TSV of CALMD (no -r), line for line
  filter    filter -t 3 keeps the same records from both (each file's own records, MD tag aside)
  damage    damage tables and counts in the JSON summaries are equal
  md        CALMD scored with -r: no scored read's MD tag disagrees with the reference
Without -r, NOMD must fail with an error naming the missing MD tag."""
import json, os, subprocess, sys

BIN, W = sys.argv[1], sys.argv[2]
os.makedirs(W, exist_ok=True)
S = "/root/bench/sweep"
REF = f"{S}/ref/mt.fa"
SE, R1, R2 = f"{S}/reads/se.fq", f"{S}/reads/r1.fq", f"{S}/reads/r2.fq"
counts = {"PASS": 0, "FAIL": 0}


def out(kind, msg):
    counts[kind] = counts.get(kind, 0) + 1
    print(f"{kind} {msg}", flush=True)


def sh(cmd, check=True):
    return subprocess.run(cmd, shell=True, check=check, text=True, capture_output=True)


ALIGN = {
    "strobealign": {"se": f"strobealign -t 8 {REF} {SE}", "pe": f"strobealign -t 8 {REF} {R1} {R2}"},
    "minimap2": {"se": f"minimap2 -t 8 -ax sr {REF} {SE}", "pe": f"minimap2 -t 8 -ax sr {REF} {R1} {R2}"},
    # bowtie2 writes MD tags; they are removed below.
    "bowtie2": {"se": f"bowtie2 -p 8 -x {S}/ref/mt -U {SE}", "pe": f"bowtie2 -p 8 -x {S}/ref/mt -1 {R1} -2 {R2}"},
}


def prepare(aligner, layout):
    nomd, calmd = f"{W}/{aligner}_{layout}.nomd.bam", f"{W}/{aligner}_{layout}.calmd.bam"
    if not (os.path.exists(nomd) and os.path.exists(calmd)):
        sh(f"{ALIGN[aligner][layout]} 2>/dev/null | samtools view -u -x MD - | samtools sort -o {nomd} -")
        sh(f"samtools calmd -b {nomd} {REF} > {calmd} 2>/dev/null")
    return nomd, calmd


def mapped_with_md(bam):
    """(mapped records, mapped records with an MD tag)."""
    mapped = int(sh(f"samtools view -c -F 4 {bam}").stdout)
    with_md = int(sh(f"samtools view -c -F 4 -d MD {bam}").stdout)
    return mapped, with_md


def names(bam):
    return sh(f"samtools view {bam} | cut -f 1,2,3,4,6").stdout


def load(path):
    with open(path) as f:
        return json.load(f)


def strip(j):
    """The JSON summary without fields that name the input, the command or the reference."""
    for k in ("command", "input", "reference"):
        j.pop(k, None)
    return j


versions = [sh(f"{BIN} --version").stdout.strip(), sh("strobealign --version").stdout.strip(),
            "minimap2 " + sh("minimap2 --version").stdout.strip(),
            "bowtie2 " + sh("bowtie2 --version").stdout.splitlines()[0].split()[-1],
            sh("samtools --version").stdout.splitlines()[0]]
out("INFO", "; ".join(versions))
for aligner in ALIGN:
    for layout in ("se", "pe"):
        nomd, calmd = prepare(aligner, layout)
        tag0 = f"{aligner} {layout}"
        m0, d0 = mapped_with_md(nomd)
        m1, d1 = mapped_with_md(calmd)
        out("PASS" if d0 == 0 and m1 == d1 == m0 and m0 > 0 else "FAIL",
            f"{tag0} nomd: {m0} mapped records, {d0} with MD; after calmd {d1} of {m1}")
        r = sh(f"{BIN} score --quiet {nomd} -o /dev/null", check=False)
        out("PASS" if r.returncode != 0 and "MD" in r.stderr else "FAIL",
            f"{tag0} without -r: exit {r.returncode}, {r.stderr.strip()[:120]}")
        for library in ("ds", "ss"):
            for mode in ("default", "compat"):
                opts = f"--library {library}" + (" --pmdtools-compat" if mode == "compat" else "")
                tag = f"{tag0} --library {library} {mode}"
                base = f"{W}/{aligner}_{layout}.{library}.{mode}"
                sh(f"{BIN} score --quiet {opts} -r {REF} {nomd} -o {base}.r.tsv --summary {base}.r.json")
                sh(f"{BIN} score --quiet {opts} {calmd} -o {base}.md.tsv --summary {base}.md.json")
                a, b = open(f"{base}.r.tsv").read(), open(f"{base}.md.tsv").read()
                nl = a.count("\n") - 1
                diff = sum(x != y for x, y in zip(a.splitlines(), b.splitlines())) + abs(
                    len(a.splitlines()) - len(b.splitlines()))
                out("PASS" if a == b else "FAIL", f"{tag} score: {nl} reads, {diff} lines differ (-r vs calmd)")
                sh(f"{BIN} filter --quiet {opts} -t 3 -r {REF} {nomd} -o {base}.r.bam")
                sh(f"{BIN} filter --quiet {opts} -t 3 {calmd} -o {base}.md.bam")
                ka, kb = names(f"{base}.r.bam"), names(f"{base}.md.bam")
                out("PASS" if ka == kb else "FAIL",
                    f"{tag} filter -t 3: {ka.count(chr(10))} records kept (-r), {kb.count(chr(10))} (calmd)")
                ja, jb = strip(load(f"{base}.r.json")), strip(load(f"{base}.md.json"))
                out("PASS" if ja == jb else "FAIL", f"{tag} damage tables and counts equal")
                sh(f"{BIN} score --quiet {opts} -r {REF} {calmd} -o /dev/null --summary {base}.both.json")
                md = load(f"{base}.both.json")["reference"]["md_tags"]
                out("PASS" if md["disagree"] == 0 and md["absent"] == 0 else "FAIL",
                    f"{tag} md: calmd MD tags against -r {md}")
                for p in (f"{base}.r.bam", f"{base}.md.bam"):
                    os.remove(p)
print(f"TOTAL PASS {counts['PASS']} FAIL {counts['FAIL']}")
sys.exit(1 if counts["FAIL"] else 0)
