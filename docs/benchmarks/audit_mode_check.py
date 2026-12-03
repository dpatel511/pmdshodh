"""Real-data check of the damage-pattern note (milestone 16, #96). Run under WSL with samtools on PATH:
    python3 -I docs/benchmarks/audit_mode_check.py <pmdshodh binary> <workdir>
Prints one PASS/FAIL/INFO line per check and exits 1 if any check fails.

Each library is run with `damage -n 2000000` in all six --library x --treatment modes, and once with
--pmdtools-compat. Checks, per library and mode:
  pattern  mode_check.library.pattern and .treatment.pattern equal the library's known type
           (null where no call is expected)
  agrees   mode_check agrees is false exactly where the mode differs from the known type
  note     stderr has a --library or --treatment note exactly in those modes
and per library: the same pattern in all six modes and with compat.

Inputs (bench machine paths, /root/bench; all real reads):
  UKY001_1240K, UKY001_MT   UKY001 (ERR3991018), ss, untreated
  ZKU002_MT                 ZKU002 mtDNA, ss, untreated
  wolf_MCJ066-2             wolf library MCJ066-2 (docs/fit-validation.md section 6.1), ss, untreated
  I19359_MT                 I19359 mtDNA (ERR7195621), ss USER library: damage at the first base
                            only, so the UDG-half pattern
  BER11_L_NOuser            ancient horse (ERR1892229), its libraries without USER: ds, untreated
  BER11_L_USER              the same BAM's USER-treated libraries (read groups with "_user_"), ds,
                            full UDG; scored with -r equCab2, since their MD tags do not match
  Motala3                   Mesolithic human (ERR577494), ds, presumed UDG-treated: full pattern
  JK2067                    eager test BAM (nf-core/test-datasets), ds, presumed UDG-treated, too
                            little damage for a treatment call
  NA12878_MT                modern human mtDNA, scored with -r rCRS: no call for either"""
import json, os, subprocess, sys

BIN, W = sys.argv[1], sys.argv[2]
os.makedirs(W, exist_ok=True)
B = "/root/bench"
# name, bam, reference, known library, known treatment (None: no call expected)
LIBS = [
    ("UKY001_1240K", f"{B}/data_ss/UKY001.B0102.1240K.bam", None, "ss", "none"),
    ("UKY001_MT", f"{B}/data_ss/UKY001.B0102.MT.bam", None, "ss", "none"),
    ("ZKU002_MT", f"{B}/data_ss/ZKU002_MT.bam", None, "ss", "none"),
    ("wolf_MCJ066-2", f"{B}/data_ss/WOLF_MCJ066-2.bam", None, "ss", "none"),
    ("I19359_MT", f"{B}/audit/enadata/ERR7195621.I19359.MT.bam", None, "ss", "half"),
    ("BER11_L_NOuser", f"{B}/data/BER11_L_NOuser.bam", None, "ds", "none"),
    ("BER11_L_USER", f"{W}/BER11_USER.bam", f"{B}/refs/equCab2.fa", "ds", "full"),
    ("Motala3", f"{B}/data/Motala3.bam", None, "ds", "full"),
    ("JK2067", f"{B}/data/JK2067.bam", None, "ds", None),
    ("NA12878_MT", "/root/study/real/dl/NA12878.MT.bam", "/root/study/m8sep/rCRS.fa", None, None),
]
counts = {"PASS": 0, "FAIL": 0}


def prepare():
    """Split the USER-treated read groups out of BER11_L."""
    ber = f"{W}/BER11_USER.bam"
    if not os.path.exists(ber):
        header = subprocess.run(["samtools", "view", "-H", f"{B}/data/BER11_L.bam"], text=True,
                                capture_output=True, check=True).stdout
        groups = [f.split(":", 1)[1] for l in header.splitlines() if l.startswith("@RG")
                  for f in l.split("\t") if f.startswith("ID:") and "_user_" in f]
        with open(f"{W}/ber_user_rg.txt", "w") as f:
            f.write("\n".join(groups) + "\n")
        subprocess.run(["samtools", "view", "-b", "-@", "4", "-R", f"{W}/ber_user_rg.txt",
                        f"{B}/data/BER11_L.bam", "-o", f"{ber}.tmp"], check=True)
        os.replace(f"{ber}.tmp", ber)


def out(kind, msg):
    counts[kind] = counts.get(kind, 0) + 1
    print(f"{kind} {msg}", flush=True)


def run(bam, ref, lib, treat, js, extra=()):
    cmd = [BIN, "damage", *extra, "--library", lib, "--treatment", treat, "-n", "2000000", bam, "-o", js]
    if ref:
        cmd += ["-r", ref]
    p = subprocess.run(cmd, text=True, capture_output=True, check=True)
    return p.stderr


prepare()
for name, bam, ref, klib, ktreat in LIBS:
    patterns = set()
    for lib in ("ds", "ss"):
        for treat in ("none", "half", "full"):
            js = f"{W}/{name}.{lib}.{treat}.json"
            err = run(bam, ref, lib, treat, js)
            mc = json.load(open(js))["mode_check"]
            pl, pt = mc["library"]["pattern"], mc["treatment"]["pattern"]
            patterns.add((pl, pt))
            notes = [l for l in err.splitlines() if "note" in l]
            lib_note = any("--library" in l for l in notes)
            treat_note = any("--treatment" in l for l in notes)
            want_l = klib is not None and lib != klib
            want_t = ktreat is not None and treat != ktreat
            ok = (pl == klib and pt == ktreat and lib_note == want_l and treat_note == want_t
                  and mc["library"]["agrees"] == (None if klib is None else lib == klib)
                  and mc["treatment"]["agrees"] == (None if ktreat is None else treat == ktreat))
            out("PASS" if ok else "FAIL",
                f"{name} --library {lib} --treatment {treat}: pattern {pl}/{pt}, "
                f"notes library={lib_note} treatment={treat_note}")
    js = f"{W}/{name}.compat.json"
    run(bam, ref, "ds", "full", js, ["--pmdtools-compat"])
    mc = json.load(open(js))["mode_check"]
    patterns.add((mc["library"]["pattern"], mc["treatment"]["pattern"]))
    out("PASS" if len(patterns) == 1 else "FAIL",
        f"{name}: same pattern in all six modes and compat {sorted(map(str, patterns))}")
    mc = json.load(open(f"{W}/{name}.ds.none.json"))["mode_check"]
    out("INFO", f"{name}: {json.dumps(mc)}")
print(f"TOTAL PASS {counts['PASS']} FAIL {counts['FAIL']}")
sys.exit(1 if counts["FAIL"] else 0)
