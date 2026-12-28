"""Do the tests of Attack.java notice mistakes in the new tree?  As ../independent/tests/planted.py: copies of Cci.java with one planted error each, Attack must find every one, and the unchanged program must pass.
python tests/planted.py [seconds per run] [only cases with this text]"""
import os, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASH = next(b for b in (shutil.which("bash"), r"C:\Program Files\Git\bin\bash.exe") if b and "system32" not in b.lower() and "windowsapps" not in b.lower())      # Git Bash, not the one of WSL
SEC = sys.argv[1] if len(sys.argv) > 1 else "15"; ONLY = sys.argv[2] if len(sys.argv) > 2 else ""
WHAT = "Cci.java"; SRC = open(os.path.join(HERE, WHAT), encoding="utf-8").read(); TESTS = (os.path.dirname(WHAT) or ".") + "/tests"
CASES = [  # name, which attack, text, replacement
    ("unchanged", "points", "", ""), ("unchanged", "keep", "", ""),
    ("no remainder on the edges", "points", ".mul(0.02606f)", ".mul(0f)"),
    ("remainder 15% too small", "points", ".mul(0.02606f)", ".mul(0.0222f)"),
    ("circle left out", "points", "in = in.or(gl.compare(LE, size.mul(0x1p-11f)));", "in = in.and(gl.compare(LT, k(0f)));"),
    ("crossing with the circle 1% off", "points", "g = sq(mx(zero, d)), gn", "g = sq(mx(zero, d)).mul(1.01f), gn"),
    ("wrong weight of an inner node", "points", "w3.mul(s).fma(k(2f), rs)", "w3.mul(s).fma(k(1.9f), rs)"),
    ("wrong position of an inner node", "points", "t.sub(w3.mul(rt).mul(i2))", "t.sub(w3.mul(rt).mul(i2).mul(1.05f))"),
    ("body terms 2% too small", "points", ".sub(aa); st(e.add", ".sub(aa.mul(0.98f)); st(e.add"),
    ("cuts 10% too deep", "points", ".mul(1 + 0x1p-20f).add(PAD1), a = ld(nlo, w)", ".mul(0.9f).add(PAD1), a = ld(nlo, w)"),
    ("force: wrong place of the maximum", "points", "mx(a, sq(s0.mul(0.5f)))", "mx(a, sq(s0.mul(0.4f)))"),
    ("force: case x < 0 wrong", "points", "neg = mx(x0.div(q0.mul(sq(q0))), x1.div(q1.mul(sq(q1))))", "neg = x1.div(q1.mul(sq(q1)))"),
    ("radius 1% too small", "keep", "R2 = R.mul(R)", "R2 = R.mul(R).mul(0.98f)"),
    ("order in the strips reversed", "keep", "if (same[i]) st(mx(ld(lo, 2 * i + 1), ld(lo, 2 * i - 1)), lo, 2 * i + 1);", "if (same[i]) st(mx(ld(lo, 2 * i - 1), ld(lo, 2 * i + 1)), lo, 2 * i - 1);"),
    ("reflection rule too strong", "keep", "ld(hi, ya).neg()), lo, ye)", "ld(hi, ya).neg().add(0.01f)), lo, ye)"),
    ("centre of mass 0.001 off", "keep", "b.sub(sh).sub(0x1p-15f)", "b.sub(sh).add(0x1p-10f)"),
    ("forces 0.1% too small", "keep", "b = mn(ld(hi, w), ld(FH, w).add(pad))", "b = mn(ld(hi, w), ld(FH, w).mul(0.999f))"),
    ("finishing: a wrong derivative", "keep", "Je[row][eq(i + e)] -= z * D[q][e];", "Je[row][eq(i + e)] -= 1.01 * z * D[q][e];"),
    ("end: sign in the quadratic form", "keep", "quad[eq(j + e)][k * m + l] -= z;", "quad[eq(j + e)][k * m + l] += z;"),
    ("end: quadratic form five times too small", "keep", "double w = row[r]; double[] q = quad[r];", "double w = 0.2 * row[r]; double[] q = quad[r];"),
    ("end: cut with the original box 2% too deep", "points", "T[k] = Math.max(h - t, t - l) * (1 + W) + 1e-12; for", "T[k] = Math.max(h - t, t - l) * 0.98; for"),
    ("end: sign in the quadratic form", "points", "quad[eq(j + e)][k * m + l] -= z;", "quad[eq(j + e)][k * m + l] += z;"),
    ("end: third order remainder left out", "points", "(4 * eh / (rn * rn * rn * rn * rn) + W", "(0 * eh / (rn * rn * rn * rn * rn) + W"),
    ("end: second order terms pair by pair 20% too small", "points", "dh += (0.5 * (Math.max(0, hxx)", "dh += (0.4 * (Math.max(0, hxx)"),
    ("end: Newton step without its rounding margin and error of the inverse", "keep", "e = (e + defect(row, G, 2 * eJ, v, T)) * (1 + W);", "e = 0;"),
    ("halving loses a little", "keep", "if (s == 0) Q.hi[x] = mid;", "if (s == 0) Q.hi[x] = mid - 0.02f * (mid - Q.lo[x]);"),
    ("new: remainder taken from another kind of pair", "points", "st(ld(acc, 1).blend(ld(rho, p), VectorMask.fromLong(S, mask[4 * p + k])), acc, 1);", "st(ld(rho, p), acc, 1);"),
    ("new: sums of a pair stored for the wrong box", "points", "VectorMask<Float> m = VectorMask.fromLong(S, who);", "VectorMask<Float> m = VectorMask.fromLong(S, who << 1 & 255);"),
    ("new: near pairs treated as far ones", "points", "mask[4 * p + 3] = (int) (~far & 255);", "mask[4 * p + 3] = 0; mask[4 * p + 2] |= (int) (~far & 255);"),
    ("new: maximum rounded to 16 bits", "points", "top = ld(acc, 0);", "top = r16(ld(acc, 0));"),
    ("new: narrowing of the first stage 0.01 too deep", "keep", "mx(xli, xlj.add(x0).sub(PAD1))", "mx(xli, xlj.add(x0).add(0.01f))"),
    ("new: small boxes of a piece forgotten", "keep", "ends.add(lane(K.nlo, K.nhi, l));", "if (ends.isEmpty()) ends.add(lane(K.nlo, K.nhi, l));"),
    ("new: a box counted as finished when its place is given away", "keep", "if (!act[l] && sp > 0) { pop(l);", "if (!act[l] && sp > 0) { pop(l); if (sp > 6) sp--;"),
]
ok = True
with tempfile.TemporaryDirectory(dir=HERE, prefix="planted_") as tmp:
    for name, mode, old, new in (c for c in CASES if ONLY in c[0]):
        assert SRC.count(old) == 1 or not old, (name, SRC.count(old))
        open(os.path.join(tmp, "Cci.java"), "w", encoding="utf-8").write(SRC.replace(old, new) if old else SRC)
        env = dict(os.environ, SRC=os.path.basename(tmp) + "/Cci.java", CLS=os.path.basename(tmp) + "/cls", TESTS=TESTS); env.pop("NOBUILD", None)
        p = subprocess.run([BASH, "run.sh", "Attack", mode, "6", SEC], cwd=HERE, env=env, capture_output=True, text=True, creationflags=0x40)
        want = 0 if not old else 1; good = p.returncode == want and "Attack " + mode in p.stdout; ok &= good
        wrong = [s.split()[0] for s in p.stdout.splitlines() if "comparisons" in s and ", 0 wrong" not in s]
        print(("ok      " if good else "MISSED  ") + f"{name} ({mode}): " + (("found by " + ", ".join(wrong)) if wrong else "nothing wrong reported") + ("" if good else "\n" + p.stdout[-1500:] + p.stderr[-1500:]), flush=True)
print("PASS" if ok else "FAIL"); sys.exit(not ok)
