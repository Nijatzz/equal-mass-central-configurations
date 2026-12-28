"""Pieces of the 10-body ledger again: (1) without vector instructions, (2) with array checks; the lines must be the same.   python plain.py [boxes for (1)] [boxes for (2)]"""
import os, random, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.dirname(os.path.abspath(__file__))); I = "../../independent/"; F = ["--add-modules", "jdk.incubator.vector,jdk.management"]; r = random.Random(7)
subprocess.run(["javac", "-nowarn", "-d", "cls", "-cp", "cls", *F, "Plain.java"], check=True, capture_output=True)
L = open(I + "ledgers/n10.ledger").read().split("\n")[:-1]; line = {int(s.split()[1]): s for s in L[1:] if s.endswith(" .")}; size = {i: int(s.split()[3]) for i, s in line.items()}
print(L[0][:200], "|", len(line), "pieces in the ledger")
def pick(budget, most):          # the smallest pieces with a solution first, then random ones
    ids = sorted((i for i in line if "|" in line[i]), key=size.get); ids = [i for i in ids if size[i] <= budget // 3][:3]; rest = [i for i in line if 5 <= size[i] <= most and i not in ids]; r.shuffle(rest); n = sum(size[i] for i in ids)
    for i in rest:
        if n >= budget: break
        ids.append(i); n += size[i]
    return ids
A, B = pick(int(sys.argv[1]) if len(sys.argv) > 1 else 12000, 400), pick(int(sys.argv[2]) if len(sys.argv) > 2 else 1200000, 100000)
java = lambda extra, *a: subprocess.run([sys.executable, I + "low.py", "java", *F, "-Xbootclasspath/a:cls", *extra, "Plain", *map(str, a)], capture_output=True, text=True, check=True).stdout.splitlines()
t = time.time(); java([], "save", 10, 12, "plain.bin", ",".join(map(str, A + B))); print("boxes of the pieces written in %.0f s" % (time.time() - t), flush=True)
rec = 8 + 160; data = open("plain.bin", "rb").read(); os.remove("plain.bin"); cut = rec * len(A); open("plain_a.bin", "wb").write(data[:cut]); open("plain_b.bin", "wb").write(data[cut:]); assert len(data) == rec * len(A + B)
def test(name, ids, f, extra):
    t = time.time(); out = java(extra, "work", 10, f); os.remove(f); ok = out == [line[i] for i in ids]
    return ok, "%s: %d pieces, %d with a solution, %d boxes, %.0f s, %s" % (name, len(ids), sum("|" in line[i] for i in ids), sum(size[i] for i in ids), time.time() - t, "same lines" if ok else "DIFFERENT")
with ThreadPoolExecutor(2) as ex: R = list(ex.map(lambda z: test(*z), [("no vector instructions", A, "plain_a.bin", ["-XX:+UnlockExperimentalVMOptions", "-XX:-EnableVectorSupport"]), ("array checks on", B, "plain_b.bin", [])]))
for ok, s in R: print(s)
sys.exit(not all(ok for ok, _ in R))
