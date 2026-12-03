"""Real-data check of reads.kept_at_threshold (milestone 17, #97): for each library and mode, the
count reported by one `score --summary` run at T = 1, 2, 3 and 5 must equal reads.kept of
`filter -t T --summary`, and the records filter writes. Run under WSL with samtools on PATH:
    python3 -I docs/benchmarks/audit_thresholds.py <pmdshodh binary> <workdir>
Prints one PASS/FAIL/INFO line per check and exits 1 if any check fails.

Inputs (bench machine paths, /root/bench; all real reads). Large BAMs are cut to their first
1,000,000 records (samtools view | head) to keep the run short:
  UKY001_MT, ZKU002_MT, wolf_MCJ066-2, I19359_MT   ss
  BER11_L_NOuser, Motala3, JK2067                   ds
  NA12878_MT                                        ds, modern, scored with -r rCRS
Modes: default and --pmdtools-compat, each with the library's --library; also --library ds on the
ss libraries (a different score scale), and -@ 4 against -@ 1 for the JSON."""
import json, os, subprocess, sys

BIN, W = sys.argv[1], sys.argv[2]
os.makedirs(W, exist_ok=True)
B = "/root/bench"
LIBS = [
    ("UKY001_MT", f"{B}/data_ss/UKY001.B0102.MT.bam", None, "ss"),
    ("ZKU002_MT", f"{B}/data_ss/ZKU002_MT.bam", None, "ss"),
    ("wolf_MCJ066-2", f"{B}/data_ss/WOLF_MCJ066-2.bam", None, "ss"),
    ("I19359_MT", f"{B}/audit/enadata/ERR7195621.I19359.MT.bam", None, "ss"),
    ("BER11_L_NOuser", f"{B}/data/BER11_L_NOuser.bam", None, "ds"),
    ("Motala3", f"{B}/data/Motala3.bam", None, "ds"),
    ("JK2067", f"{B}/data/JK2067.bam", None, "ds"),
    ("NA12878_MT", "/root/study/real/dl/NA12878.MT.bam", "/root/study/m8sep/rCRS.fa", "ds"),
]
THRESHOLDS = ["1", "2", "3", "5"]
LIMIT = 1_000_000
counts = {"PASS": 0, "FAIL": 0}


def out(kind, msg):
    counts[kind] = counts.get(kind, 0) + 1
    print(f"{kind} {msg}", flush=True)


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, text=True, capture_output=True).stdout


def subset(name, bam):
    """The first LIMIT records, as a BAM (the whole file if smaller)."""
    path = f"{W}/{name}.bam"
    if not os.path.exists(path):
        sh(f"samtools view -h {bam} | head -n {LIMIT + 10000} | samtools view -b -o {path}.tmp - "
           f"&& mv {path}.tmp {path}")
    return path


def load(path):
    with open(path) as f:
        return json.load(f)


for name, bam, ref, lib in LIBS:
    bam = subset(name, bam)
    libs = [lib] + (["ds"] if lib == "ss" else [])
    for library in libs:
        for mode in ("default", "compat"):
            opts = f"--library {library}" + (f" -r {ref}" if ref else "")
            opts += " --pmdtools-compat" if mode == "compat" else ""
            tag = f"{name} --library {library} {mode}"
            base = f"{W}/{name}.{library}.{mode}"
            sh(f"{BIN} score --quiet {opts} {bam} -o /dev/null --summary {base}.json")
            sh(f"{BIN} score --quiet -@ 4 {opts} {bam} -o /dev/null --summary {base}.t4.json")
            j = load(f"{base}.json")
            got = j["reads"]["kept_at_threshold"]
            out("INFO", f"{tag}: scored {j['reads']['scored']}, kept_at_threshold {got}")
            j4 = load(f"{base}.t4.json")
            j4["command"] = j["command"]
            out("PASS" if j4 == j else "FAIL", f"{tag}: -@ 4 JSON equals -@ 1")
            for t in THRESHOLDS:
                sh(f"{BIN} filter --quiet {opts} -t {t} {bam} -o {base}.t{t}.bam --summary {base}.t{t}.json")
                kept = load(f"{base}.t{t}.json")["reads"]["kept"]
                records = int(sh(f"samtools view -c {base}.t{t}.bam"))
                ok = got[t] == kept == records
                out("PASS" if ok else "FAIL",
                    f"{tag} -t {t}: kept_at_threshold {got[t]}, filter kept {kept}, records {records}")
                os.remove(f"{base}.t{t}.bam")
print(f"TOTAL PASS {counts['PASS']} FAIL {counts['FAIL']}")
sys.exit(1 if counts["FAIL"] else 0)
