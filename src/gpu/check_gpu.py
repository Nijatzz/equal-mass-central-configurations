"""check_gpu.py n cells run1 run2 size seconds [-Dk=strips]: check a complete GPU search made twice. Exit 0 only if everything holds.

run1: gpu.py n cells run1 chunks                        every cell of the top of the tree
run2: FC refine (large cells cut into about nodes/size smaller ones), then gpu.py on those
Needed from the runs: run1.counts, run2.counts, run2.*.hand. The cells themselves are made again here.
seconds = time for recomputing random cells on the CPU. 0 = recompute every cell, in up to 100 parts; finished parts are kept in run2.recount, so this can be stopped and started again.
KERNEL = folder of the kernel (core.inc, shell.java), default this one; for the second kernel: src/gpu2.
Not part of verify/: problem.md lets a new kernel move there only after the audit and with the human's agreement."""
import glob, hashlib, os, random, re, struct, subprocess, sys, tempfile
from decimal import Decimal
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent.parent; KERNEL = Path(os.environ.get("KERNEL", HERE)); sys.path.insert(0, str(ROOT / "verify"))
import check
from check import need

SYMMETRIC = {3: 2, 4: 4, 5: 5, 6: 9, 7: 14, 8: 18, 9: 39, 10: 55}       # proved separately: python verify/check.py --symmetric n


def bounds(n, defs, data):
    """Lemmas 2, 8 and 10 in exact arithmetic: the minimum distance, the range of R, and one root box for every non-decreasing sequence of strips."""
    z = [Fraction(float(x)) for x in check.kernel("bounds", n, -1).split()[3:]]          # check_bounds() has proved Lemma 2 for this vector
    m = next(x.split()[2] for x in defs.splitlines() if x.split()[1] == "RMIN2")
    need(Fraction(float.fromhex(m.rstrip("f"))) * sum(z[:n // 2]) < 1, "the minimum distance is not proved")
    rows = {*struct.iter_unpack(f"<{4 * n + 1}f", data)}; one = next(iter(rows)); lo, R = one[0], one[2 * n]; cut = sorted({r[2] for r in rows}) + [R]
    need(8 * n * Fraction(lo) ** 6 < (n - 1) ** 3 and z[0] < Fraction(R) and cut[0] == -R, "the range of R is not proved")
    for s in combinations_with_replacement(range(len(cut) - 1), n - 1):
        mask = sum(1 << i for i in range(1, n - 1) if s[i - 1] == s[i])
        need((lo, 0, *(v for k in s for v in (cut[k], -R)))[:-1] + (0, R, 0, *(v for k in s for v in (cut[k + 1], R)), mask) in rows, f"no root box for the strips {s}")
    print(f"  root boxes: {len(rows)}, {len(cut) - 1} strips, {lo:.6f} <= R <= {R:.6f}, r^2 > {float.fromhex(m.rstrip('f')):.6f}, all proved")


def table(path, cells, n):
    rows = [tuple(map(int, s.split())) for s in open(path)]
    need(len(rows) * 4 * (4 * n + 1) == os.path.getsize(cells) and all(len(r) == 3 and r[0] > 0 for r in rows), f"{path}: a cell has no result")
    return rows


def gpu(n, want, run1, run2, size, seconds, opts):
    need(all(re.fullmatch(r"-Dk=\d+", o) for o in opts), "only the number of strips may be changed"); check.check_bounds(n)
    with tempfile.TemporaryDirectory() as t:
        core = (KERNEL / "core.inc").read_text().replace("FN ", "static ").replace("IARR ", "int[] ").replace("ARR ", "float[] ").replace("UNROLL ", "")
        Path(t, "FC.java").write_text((KERNEL / "shell.java").read_text().replace("//CORE", core))
        subprocess.run(["javac", "-d", t, str(ROOT / "verify" / "CC.java"), str(Path(t, "FC.java"))], check=True)

        def fc(*a, quiet=False):
            p = subprocess.run(["java", f"-Dn={n}", *opts, "-cp", t, "FC", *map(str, a)], capture_output=True, text=True)
            need(p.returncode == 0, f"FC {a[0]} crashed: {p.stderr[-800:]}")
            if not quiet: print("  " + p.stdout.strip().replace("\n", "\n  "), flush=True)
            return p.stdout

        a, b = Path(t, "a"), Path(t, "b")
        fc("roots", Path(t, "r")); bounds(n, fc("defs", quiet=True), Path(t, "r").read_bytes())
        fc("cells", want, a); A = table(f"{run1}.counts", a, n)
        fc("refine", a, f"{run1}.counts", size, b); B = table(f"{run2}.counts", b, n)
        top = [tuple(map(int, s.split())) for s in open(f"{b}.map")]; need(len(top) == len(A) and sum(r[0] for r in top) == len(B), "the cells of the second run do not fit")
        k = 0
        for x, (c, nodes, h, d) in zip(A, top):
            r = B[k:k + c]; k += c
            need(x == (nodes + sum(y[0] for y in r), (h + sum(y[1] for y in r)) % 2 ** 64, d + sum(y[2] for y in r)), "the two runs differ")
        print(f"  {sum(r[0] for r in A):,} boxes in {len(A):,} cells; the second run, with {len(B):,} cells, agrees in every one of them", flush=True)
        hands = sorted(f for f in glob.glob(glob.escape(run2) + ".*.hand") if not f.endswith(".cells.hand"))
        need(sum(r[2] for r in B) * 4 * (4 * n + 1) == sum(map(os.path.getsize, hands)), "handover boxes are missing")
        log = fc("hands", b, f"{run2}.counts", check.THREADS, *hands)
        need(" mismatches=0 " in log and " identical " in log, "a cell with a handover does not repeat on the CPU")
        need(max(r[0] for r in B) <= 10**7, "a cell of the second run is too large to be recomputed: refine more")

        def recount(cells, counts, seconds, least, quiet=False):
            log = fc("recount", cells, counts, seconds, 10**7, random.SystemRandom().randrange(2**40), check.THREADS, quiet=quiet)
            m = re.search(r"cells=(\d+) nodes=(\d+) mismatches=0 skipped as too large=0 of (\d+)", log); need(m and int(m[1]) >= min(int(m[3]), least), "a cell does not repeat on the CPU, or too few were tried"); return int(m[2])

        if seconds > 0: recount(b, f"{run2}.counts", seconds, 1000)
        else:
            size1, X, L, done, parts = 4 * (4 * n + 1), b.read_bytes(), open(f"{run2}.counts").read().splitlines(), Path(f"{run2}.recount"), min(100, len(B) // 1000 + 1); done.mkdir(exist_ok=True); code = hashlib.sha256((Path(t, "FC.java").read_text() + str(opts)).encode())
            for k in range(parts):
                x = b"".join(X[i * size1:(i + 1) * size1] for i in range(k, len(L), parts)); y = "\n".join(L[k::parts]) + "\n"; h = code.copy(); h.update(x + y.encode()); f = done / h.hexdigest()
                if x and not f.exists(): Path(t, "x").write_bytes(x); Path(t, "y").write_text(y); f.write_text(f"part {k} nodes {recount(Path(t, 'x'), Path(t, 'y'), 1e9, len(L), True)}\n"); print(f"  part {k + 1} of {parts} recomputed", flush=True)
            print(f"  every one of the {len(L):,} cells was recomputed on the CPU without a difference", flush=True)
        fc("finish", Path(t, "s"), f"{a}.hand", f"{b}.hand", *hands)
        out = check.classify([(n, -1, [Decimal(x) for x in s.split()]) for s in open(Path(t, "s"))])
        need(sum(m for _, m, _ in out) == SYMMETRIC[n], f"verify/check.py --symmetric {n} proves {SYMMETRIC[n]} configurations with a mirror axis, not {sum(m for _, m, _ in out)}"); return out


if __name__ == "__main__":
    try:
        n = int(sys.argv[1]); out = gpu(n, int(sys.argv[2]), sys.argv[3], sys.argv[4], float(sys.argv[5]), float(sys.argv[6]), sys.argv[7:])
    except check.Fail as e:
        print("FAIL:", e); sys.exit(1)
    check.show(out); print(f"GPU SEARCH OK: {len(out)} planar central configurations of {n} equal masses, {sum(m for _, m, _ in out)} of them with a mirror axis")
