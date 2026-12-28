# A reader opens a FIFO in a thread, another process writes to it and exits. No pmdshodh.
import collections, os, random, subprocess, tempfile, threading, time
d = tempfile.mkdtemp()
def trial(f, src, size, c):
    os.mkfifo(f); st = {"at": "open", "n": 0}
    def read():
        fd = os.open(f, os.O_RDONLY); st["at"] = "read"
        while True:
            b = os.read(fd, 65536)
            if not b: break
            st["n"] += len(b)
        st["at"] = "done"; os.close(fd)
    t = threading.Thread(target=read, daemon=True); t.start()
    time.sleep(random.choice((0, 0, 0.001, 0.003)))
    try: w = subprocess.run(["dd", "if=" + src, "of=" + f, "bs=300000"], stderr=subprocess.DEVNULL, timeout=20).returncode
    except subprocess.TimeoutExpired: w = "timeout"
    t.join(5)
    if t.is_alive():
        c["hang"] += 1; print("hang: reader is in", st["at"], "after", st["n"], "bytes; writer exit", w, "size", size, flush=True)
    else: c["ok" if st["n"] == size else "short"] += 1
for size in (100, 40000, 200000):
    src = "%s/src%d" % (d, size); open(src, "wb").write(b"x" * size)
    c = collections.Counter(); end = time.time() + 100
    def worker(w):
        k = 0
        while time.time() < end and c["hang"] < 5:
            k += 1; trial("%s/p%d_%d_%d" % (d, size, w, k), src, size, c)
    ts = [threading.Thread(target=worker, args=(w,)) for w in range(6)]
    for t in ts: t.start()
    for t in ts: t.join()
    print("RESULT size", size, dict(c), flush=True)
os._exit(0)
