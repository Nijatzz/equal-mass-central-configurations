"""Does tests/same_bits.py notice mistakes in fast.cu?  Copies with one small planted error each run n = 6 completely; the checksums must differ from those of the unchanged program (which equal the Java reference).
python tests/planted_gpu.py [only cases with this text]"""
import os, subprocess, sys
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(HERE); ONLY = sys.argv[1] if len(sys.argv) > 1 else ""
CASES = [("unchanged", "", ""), ("rounding margin of the sum left out", "-B.res[2]*E_-1e-6f", "-1e-6f"), ("last margin of the sum left out", "*E_-1e-6f", "*E_"), ("margin of the cuts left out", "ly = quo(-S, mx(1e-20f, fabsf(gy)-B.s.ga[2*u+1]*0x1p-19f))*(1+0x1p-20f)+PAD1", "ly = quo(-S, mx(1e-20f, fabsf(gy)))"),
    ("remainder 1% too small", "0.02606f", "0.0258f"), ("arc of the circle: margin left out", "+size*0x1p-16f", ""), ("first stage: margin of the force left out", "FM[w]*PAD+PAD", "0.0f"), ("first stage: margin of the centre of mass left out", "a-sl+0x1p-15f", "a-sl"),
    ("rectangle: padding left out", "y1 = u.w-v.z+PAD1; if (same) y0 = mx(y0, 0.0f);\n  float px", "y1 = u.w-v.z; if (same) y0 = mx(y0, 0.0f);\n  float px"), ("remainder of the pair without the centre term", "+rem+G.rho0 : ", "+rem : "), ("last pair forgotten in the magnitude", "fabsf(top)+ra+ab*4.0f", "(task%NP == NP-1 ? 0.0f : fabsf(top)+ra+ab*4.0f)")]
def go(src):
    open("fast_planted.cu", "w", newline="\n").write(src)
    p = subprocess.run([sys.executable, "-W", "ignore", "fast.py", "some", "6", "4", "1000", "chk=1", "slots=4096", "src=fast_planted.cu"], capture_output=True, text=True); return p.stdout if p.returncode == 0 else "stopped: " + p.stderr[-200:]
base = open("fast.cu").read(); good = go(base); ok = "stopped" not in good
try:
    for name, a, b in CASES:
        if ONLY not in name: continue
        assert not a or base.count(a) == 1, (name, base.count(a)); out = go(base.replace(a, b) if a else base); x, y = good.splitlines(), out.splitlines(); d = sum(p != q for p, q in zip(x, y)) + abs(len(x) - len(y)); c = sum(p.split()[:-1] != q.split()[:-1] for p, q in zip(x, y)); fine = (d == 0) == (not a); ok &= fine
        print(("ok      " if fine else "MISSED  ") + f"{name}: {d} of {len(x)} pieces differ, {c} already in the counters", flush=True)
finally: os.remove("fast_planted.cu")
print("PASS" if ok else "FAIL"); sys.exit(not ok)
