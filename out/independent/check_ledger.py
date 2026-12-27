"""Check ledgers written by `Cci run` and list the shapes.   python check_ledger.py LEDGER [LEDGER ...] [replay=20]
1. Cci.java is compiled again; it prints header, constants and all pieces. The constants are checked in exact arithmetic (Lemmas 2 and 8, strips).
2. The ledgers together must hold every piece exactly once, with the same box (CRC) and the same header (it contains the hash of the compiled program), nothing UNDECIDED.
3. Some pieces drawn at random are computed again and must give the same line, character by character.
4. verify/check.py proves in 50-digit arithmetic that every cube holds exactly one zero, and sorts the zeros into shapes.
5. Not a proof, but a strong independent hint that no shape is missing: the signed count of all critical points of V = I/2 + U must be (-1)^n (n-2)!.
Exit code 0 only if 1-4 hold. No expected numbers are built in."""
import math, os, random, re, shutil, subprocess, sys, tempfile, time
from decimal import Decimal as D
from fractions import Fraction as Q
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(HERE, "..", "..", "verify"))
import check
need = check.need
BASH = next(b for b in (shutil.which("bash"), r"C:\Program Files\Git\bin\bash.exe") if b and "system32" not in b.lower() and "windowsapps" not in b.lower())      # Git Bash, not the one of WSL
files = [a for a in sys.argv[1:] if "=" not in a]; replay = int(dict(a.split("=") for a in sys.argv[1:] if "=" in a).get("replay", 20))

def cci(cls, build, *a):
    env = dict(os.environ, CLS=cls); env.pop("NOBUILD", None); env.update({} if build else {"NOBUILD": "1"})
    p = subprocess.run([BASH, "run.sh", "Cci", *a], cwd=HERE, env=env, capture_output=True, text=True, creationflags=0x40)
    need(p.returncode == 0, "Cci failed: " + p.stdout[-500:] + p.stderr[-500:]); return p.stdout.splitlines()

def index(z):
    """number of negative eigenvalues of the second derivative of V = |x|^2/2 + sum 1/r (the zero of the rotation is moved to +1e-9)"""
    m = 2 * len(z); H = [[D(int(i == j)) * (1 + D("1e-9")) for j in range(m)] for i in range(m)]
    for i in range(len(z)):
        for j in range(i):
            d = (z[i][0] - z[j][0], z[i][1] - z[j][1]); r2 = d[0] ** 2 + d[1] ** 2; r = r2.sqrt()
            for a in range(2):
                for b in range(2):
                    t = 3 * d[a] * d[b] / (r2 * r2 * r) - int(a == b) / (r2 * r)
                    H[2 * i + a][2 * i + b] += t; H[2 * j + a][2 * j + b] += t; H[2 * i + a][2 * j + b] -= t; H[2 * j + a][2 * i + b] -= t
    neg = 0
    for k in range(m):                                         # symmetric elimination: signs of the pivots
        neg += H[k][k] < 0
        for i in range(k + 1, m):
            f = H[i][k] / H[k][k]
            for j in range(k, m): H[i][j] -= f * H[k][j]
    return neg

def main():
    text = [open(f, encoding="ascii").read() for f in files]; need(all(t.endswith("\n") for t in text), "unfinished last line")
    text = [t.splitlines() for t in text]; head = text[0][0]; need(all(t[0] == head for t in text), "ledgers with different headers")
    opt = dict(s.split("=") for s in head.split()[1:]); n = int(opt.pop("n")); opt.pop("program"); args = [f"{k}={v}" for k, v in opt.items()]
    with tempfile.TemporaryDirectory(dir=HERE, prefix="check_") as tmp:
        cls = os.path.basename(tmp); out = cci(cls, True, "pieces", str(n), *args); out = out[next(i for i, s in enumerate(out) if s.startswith("H ")):]
        need(out[0] == head, "the ledger was written by another program or with other settings:\n" + head + "\n" + out[0])
        val = lambda k: [Q(s.split()[1]) for s in out if s.startswith(k + " ")]
        (lo,), (hi,), (m,), z, cut = val("Rlo"), val("Rhi"), val("M"), val("z"), val("cut")
        need(8 * n * lo ** 6 < (n - 1) ** 3, "Rlo"); need(len(z) == n and all(z[i] > z[i + 1] for i in range(n - 1)) and all(z[i] == -z[n - 1 - i] for i in range(n)), "comparison vector")
        need(all(sum(z[:k]) > sum(1 / (s - t) ** 2 for s in z[:k] for t in z[k:]) for k in range(1, n)) and z[0] <= hi, "Lemma 2(ii)"); need(0 < m and m * sum(z[:n // 2]) < 1, "Lemma 8")
        need(cut[0] == -hi and cut[-1] == hi and all(a < b for a, b in zip(cut, cut[1:])) and len(cut) == int(opt["strips"]) + 1, "strips")
        crc = [s.split()[2] for s in out if s.startswith("p ")]; above = int(next(s for s in out if s.startswith("above ")).split()[1])
        seen, sols, tot = {}, [], [0] * 4
        for s in (s for t in text for s in t[1:]):
            g = re.fullmatch(r"P (\d+) ([0-9a-f]{8}) (\d+) (\d+) (\d+) (\d+)((?: \|(?: -?[\d.]+(?:E-?\d+)?){%d})*) \." % (2 * n - 1), s); need(g, "bad or undecided line: " + s[:300])
            i = int(g[1]); need(i < len(crc) and i not in seen and g[2] == crc[i], f"piece {i}: unknown, twice, or another box"); seen[i] = s
            tot = [a + int(b) for a, b in zip(tot, g.groups()[2:6])]; sols += [tuple(map(float, q.split())) for q in g[7].split("|")[1:]]
        need(len(seen) == len(crc), f"{len(crc) - len(seen)} of {len(crc)} pieces are missing")
        print(f"n = {n}: {len(crc)} pieces, all done; {above + tot[0]:,} boxes, discarded by the first stage {tot[1]:,}, by the test {tot[2]:,}; {tot[3]:,} small boxes, {len(sols)} solution cubes")
        ids = random.sample(sorted(seen), min(replay, len(seen))); t0 = time.time()
        if ids: need(cci(cls, False, "replay", str(n), *args, "ids=" + ",".join(map(str, ids))) == [seen[i] for i in ids], "a piece computed again gives another result")
        print(f"{len(ids)} pieces computed again in {time.time() - t0:.0f} s, same results")
    reps = {}
    for u in sols:
        k = tuple(round(x, 6) for x in u)
        if k in reps and max(abs(a - b) for a, b in zip(u, reps[k][0])) >= 1e-9: k = u
        reps.setdefault(k, [u, 0])[1] += 1
    at, rows = check.chart(n, -1); zero = []
    for u, k in reps.values():                                 # cubes of radius 1e-7 whose centres agree to 1e-9 hold the same zero, because the cube of radius 1.02e-7 holds only one
        u = [D(x) for x in u]; need(k == 1 or check.krawczyk(u, at, rows, D("1.02e-7")), "cubes could not be merged"); zero.append((n, -1, u))
    shapes = check.classify(zero); mirror = sum(s[1] for s in shapes); print(f"{len(zero)} different cubes, {len(shapes)} shapes, {mirror} of them with a mirror axis")
    signed = 0
    for z, ax, u in shapes:
        turn = sum(check.matches(z, v, check.SAME) for v in check.views(z, check.SAME, (False,))); ind = index(z); signed += (-1) ** ind * math.factorial(n) // turn * (1 if ax else 2)
        print(f"    sum 1/r = {u:.10f}  R = {z[0][0]:.10f}  index {ind}  rotations {turn}  {'mirror axis' if ax else 'NO mirror axis'}")
    want = (-1) ** n * math.factorial(n - 2); print(f"signed count of critical points {signed}, topology demands {want}: {'fits' if signed == want else 'DOES NOT FIT'}")
    print("LEDGER OK")
if __name__ == "__main__":
    try: main()
    except check.Fail as e: print("FAIL:", e); sys.exit(1)
