# The second pipe step of the test, without pmdshodh: a child opens a FIFO to read while this
# process opens it to write; then the child is ended by a signal.
import collections, os, random, signal, subprocess, tempfile, threading, time
d = tempfile.mkdtemp(); c = collections.Counter(); end = time.time() + 240
def trial(f):
    os.mkfifo(f); st = {"at": "spawn"}
    def body():
        p = subprocess.Popen(["cat", f], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE); st["p"] = p
        time.sleep(random.choice((0, 0, 0.001, 0.003, 0.006)))
        st["at"] = "open for writing"; fd = os.open(f, os.O_WRONLY)
        st["at"] = "write"; os.write(fd, b"{"); time.sleep(random.choice((0, 0.001)))
        p.send_signal(signal.SIGTERM); st["at"] = "wait"; p.wait(); os.close(fd); st["at"] = "done"
    t = threading.Thread(target=body, daemon=True); t.start(); t.join(8)
    if t.is_alive(): c["hang"] += 1; print("hang at", st["at"], "child", st["p"].poll(), flush=True); st["p"].kill()
    else: c["ok"] += 1
def worker(w):
    k = 0
    while time.time() < end and c["hang"] < 5:
        k += 1; trial("%s/p_%d_%d" % (d, w, k))
ts = [threading.Thread(target=worker, args=(w,)) for w in range(6)]
for t in ts: t.start()
for t in ts: t.join()
print("RESULT second step", dict(c), flush=True); os._exit(0)
