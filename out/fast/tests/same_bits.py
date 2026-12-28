"""python tests/same_bits.py n depth ids|count [threads=2] [ledger=file, compares the whole lines with solutions too]: the same pieces with the GPU program and with its Java reference (class Tree2).
All counters must agree and a checksum over the bits of every test value S and of every box that goes on the stack.  Exit code 1 if anything differs"""
import os, shutil, subprocess, sys, time
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(HERE)
BASH = next(b for b in (shutil.which("bash"), r"C:\Program Files\Git\bin\bash.exe") if b and "system32" not in b.lower() and "windowsapps" not in b.lower())      # Git Bash, not the one of WSL
a = [x for x in sys.argv[1:] if "=" not in x]; opt = dict(x.split("=") for x in sys.argv[1:] if "=" in x); T = int(opt.get("threads", 2)); led = {s.split()[1]: s for s in open(opt["ledger"]).read().split("\n")[1:] if s} if "ledger" in opt else {}; n, depth, w = a
g = subprocess.run([sys.executable, "-W", "ignore", "fast.py", "some", n, depth, w, "chk=1", "slots=" + str(min(65536, 1 << int(n) + 6))], capture_output=True, text=True)
if g.returncode: sys.exit("GPU program failed: " + g.stderr[-600:])
G = {s.split()[0]: s.split()[1:] for s in g.stdout.splitlines() if s[:1].isdigit() and len(s.split()) == 6}; ids = sorted(G, key=lambda i: -int(G[i][0])); t0 = time.time()
J = [subprocess.Popen([BASH, "j.sh", "Cci", "replay", n, "depth=" + depth, "chk=1", "ids=" + ",".join(ids[k::T])], stdout=subprocess.PIPE, text=True, env=dict(os.environ, CLS=os.environ.get("CLS", "cls"))) for k in range(min(T, len(ids)))]
R = {}
for p in J:
    for s in p.communicate()[0].splitlines(): f = s.split(); R[f[1]] = f[3:7] + [f[-1]] if not led or led.get(f[1]) == s.rsplit(" ", 1)[0] else "line differs from the ledger"
bad = [i for i in ids if R.get(i) != G[i]]
print(f"n = {n}: {len(ids)} pieces, {sum(int(x[0]) for x in G.values())} boxes, different: {len(bad)}", [(i, R.get(i), G[i]) for i in bad[:3]], f"(Java {time.time() - t0:.0f} s)"); sys.exit(bool(bad) or not ids)
