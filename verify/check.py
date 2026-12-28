"""Ground truth for Run 10: planar central configurations of n equal masses (statement and proofs: problem.md).

  python verify/check.py                  check the claim in out/candidate.json; exit 0 only if it is proved
  python verify/check.py --symmetric N    prove the list of mirror-symmetric configurations for N masses from scratch
  python verify/check.py --self-test      solved cases (n = 3..6 all, n = 7 symmetric), fuzzing, negative tests

Two independent parts. verify/CC.java searches the whole space and returns every place a solution can be, each inside a
cube proved to hold exactly one zero. This file (standard library only) checks that the search tree is complete, recomputes
part of it, and then identifies the solutions in 50-digit arithmetic: existence, uniqueness, which are the same up to
rotation, reflection, scaling and relabelling, and which have a mirror axis.

A claim with a "ledger" passes after REPLAY_SECONDS of recomputing (60 by default); a final one needs REPLAY_SECONDS=1e9.
If the first line of the ledger starts with "H n=", it comes from verify/Cci.java. That is a second kernel, much faster (single
precision, eight boxes at a time, a stronger test; proofs in notes/cci_proof.md), made for n <= 10. Then PASS and exit 0 need
REPLAY_SECONDS=1e9; with less time the best result is exit 2, "nothing wrong found, but not everything was computed again".
With 1e9 the ledger may be unfinished: the missing pieces are computed first, and <ledger>.complete is the finished ledger.

A full claim can also rest on two complete searches made on the GPU by src/gpu2/gpu.py:
  {"n": 9, "claim": "full", "runs": [run1, run2], "cells": 250000, "size": 20000, "classes": 42, "with_mirror_axis": 39}
run1 has at least "cells" cells, run2 cuts those of more than "size" boxes into smaller ones. verify/core.inc and verify/shell.java
are the same kernel in Java (single precision, proofs in notes/gpu_proof.md and notes/gpu2_proof.md). Such a claim gets PASS and
exit 0 only if every box was computed again in this run, with REPLAY_SECONDS=1e9; then the GPU need not be trusted.
Exit 2 means: nothing wrong found, but not everything was computed again. That is the case
  - with less time: only every cell that reports a possible solution, and random others for REPLAY_SECONDS;
  - with RESUME=1: goes on after an interruption and believes the notes about finished parts in run2.recount.
"""
import glob, hashlib, json, os, random, re, shutil, struct, subprocess, sys, tempfile
from decimal import Decimal as D, getcontext
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

getcontext().prec = 50
ROOT = Path(__file__).resolve().parent.parent
THREADS = os.environ.get("THREADS") or str(max(1, (os.cpu_count() or 4) - 2))
RHO, TIGHT = D("1e-7"), D("1e-20")        # radius of the cubes from CC.java; how closely each solution is located here
WIDE, SAME = D("1e-12"), D("1e-15")      # only one solution within WIDE of a representative; copies that agree to SAME are that one
KNOWN = {3: 2, 4: 4, 5: 5, 6: 9, 7: 14}  # Moczurad-Zgliczynski (arXiv 1812.07279), straight line included, all symmetric
SYMMETRIC = {**KNOWN, 8: 18, 9: 39, 10: 55}  # each proved by --symmetric N


class Fail(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Fail(why)


_classes = None


def kernel(*args):
    global _classes
    if _classes is None:
        _classes = tempfile.mkdtemp(prefix="cc_")
        subprocess.run(["javac", "-d", _classes, str(ROOT / "verify" / "CC.java")], check=True)
    p = subprocess.run(["java", "-cp", _classes, "CC", *map(str, args)], capture_output=True, text=True)
    need(p.returncode == 0, f"CC {' '.join(map(str, args))} crashed: {p.stderr[-800:]}")
    return p.stdout


def check_bounds(n):
    """Lemma 2 for the search domain used by CC.java, in exact arithmetic."""
    lo, hi, *z = (Fraction(float(s)) for s in kernel("bounds", n, -1).split()[1:])
    need(8 * n * lo ** 6 < (n - 1) ** 3, "lower bound on R is not proved")
    need(len(z) == n and all(z[i] > z[i + 1] for i in range(n - 1)) and all(z[i] == -z[n - 1 - i] for i in range(n)), "bad comparison vector")
    need(all(sum(z[:k]) > sum(1 / (s - t) ** 2 for s in z[:k] for t in z[k:]) for k in range(1, n)) and z[0] <= hi, "upper bound on R is not proved")


# ---------- ledger: the search tree
def read_ledger(path):
    lines = Path(path).read_text().splitlines()
    need(lines and re.fullmatch(r"H \d+ -?\d+ \d+", lines[0]), f"{path}: bad header")
    n, a, cap = map(int, lines[0].split()[1:])
    entries, sols = {}, []
    for s in lines[1:]:
        m = re.fullmatch(r'E "([01]*)" (\d+) "([01]+|-)"((?: \|(?: [-+.\dE]+)+)*)', s)
        need(m, f"{path}: malformed or undecided entry: {s[:120]}")
        need(m[1] not in entries, f"{path}: duplicate entry {m[1]}")
        need(m[3] == "-" or m[3].startswith(m[1]) and len(m[3]) > len(m[1]), f"{path}: entry {m[1]} makes no progress")
        entries[m[1]] = (int(m[2]), m[3])
        sols += [[D(float(x)) for x in part.split()] for part in m[4].split("|")[1:]]
    return n, a, cap, entries, sols


def open_nodes(entries):
    """Nodes of the search tree that no entry covers. Empty means the whole space was searched."""
    todo, left, used = [""], [], 0
    while todo:
        p = todo.pop()
        if p not in entries:
            left.append(p)
            continue
        used += 1
        q = entries[p][1]
        if q != "-":  # depth first, lower half first: still open are q and the upper siblings of its lower steps below p
            todo += [q] + [q[:k] + "1" for k in range(len(p), len(q)) if q[k] == "0"]
    need(used == len(entries), "the ledger has entries that do not belong to the tree")
    return left


# ---------- solutions: exact identification
def chart(n, a):
    """Lemma 1. at[2i+q] = (k, sign) if coordinate q of body i is sign*u[k], None if it is 0; rows = the coordinates whose equations remain."""
    if a < 0:
        return [(0, 1), None] + [(k, 1) for k in range(1, 2 * n - 1)], [0] + list(range(2, 2 * n))
    at, rows = [], []
    for i in range(a):
        at += [(i, 1), None]
        rows += [2 * i]
    for i in range(a, n, 2):
        at += [(i, 1), (i + 1, 1), (i, 1), (i + 1, -1)]
        rows += [2 * i, 2 * i + 1]
    return at, rows


def points(u, at):
    c = [k[1] * u[k[0]] if k else D(0) for k in at]
    return list(zip(c[::2], c[1::2]))


def turned(z, b, mirror):
    """Rotate (after an optional reflection) so that body b lies at (R, 0); body b comes first."""
    if mirror:
        z = [(x, -y) for x, y in z]
    (p, q), r = z[b], (z[b][0] ** 2 + z[b][1] ** 2).sqrt()
    w = [((x * p + y * q) / r, (y * p - x * q) / r) for x, y in z]
    return [(w[b][0], D(0))] + w[:b] + w[b + 1:]


def views(z, tol, mirrors):
    """z turned onto every body that is within tol of being a furthest one."""
    r = [(x * x + y * y).sqrt() for x, y in z]
    return [turned(z, b, f) for b in range(len(z)) if r[b] > max(r) - tol for f in mirrors]


def matches(z, w, tol):
    """Is w the same labelled-up-to-permutation point set as z, body 0 to body 0, every coordinate within tol?"""
    near = lambda s, t: abs(s[0] - t[0]) <= tol and abs(s[1] - t[1]) <= tol
    if not near(z[0], w[0]):
        return False
    left = list(w[1:])
    for s in z[1:]:
        t = next((t for t in left if near(s, t)), None)
        if t is None:
            return False
        left.remove(t)
    return True


def system(u, at, rows):
    """The equations F at u, their Jacobian, and the distances that occur in each of them."""
    z, F, J, dist = points(u, at), [], [], []
    for i, q in (divmod(c, 2) for c in rows):
        f, jac, ds = z[i][q], [D(0)] * len(u), []
        jac[at[2 * i + q][0]] += 1
        for j in range(len(z)):
            if j != i:
                d = (z[i][0] - z[j][0], z[i][1] - z[j][1])
                r2 = d[0] ** 2 + d[1] ** 2
                ds.append(r2.sqrt())
                i3 = 1 / (r2 * ds[-1])
                f -= d[q] * i3
                for e in range(2):
                    g = (i3 if e == q else 0) - 3 * d[q] * d[e] * i3 / r2
                    for body, sign in ((i, -1), (j, 1)):
                        if at[2 * body + e]:
                            jac[at[2 * body + e][0]] += sign * at[2 * body + e][1] * g
        F.append(f)
        J.append(jac)
        dist.append(ds)
    return F, J, dist


def inverse(J):
    m = len(J)
    W = [row[:] + [D(int(i == j)) for j in range(m)] for i, row in enumerate(J)]
    for c in range(m):
        p = max(range(c, m), key=lambda r: abs(W[r][c]))
        need(abs(W[p][c]) > D("1e-20"), "degenerate solution")
        W[c], W[p] = W[p], W[c]
        W[c] = [x / W[c][c] for x in W[c]]
        for r in range(m):
            if r != c and W[r][c]:
                f = W[r][c]
                W[r] = [x - f * y for x, y in zip(W[r], W[c])]
    return [row[m:] for row in W]


def krawczyk(u, at, rows, rho):
    """Lemma 7: exactly one zero within rho of u (every unknown). 1e-30 is far above all rounding errors at 50 digits."""
    F, J, dist = system(u, at, rows)
    Y, m = inverse(J), len(J)
    if min(map(min, dist)) <= 4 * rho:
        return False
    q = [100 * rho ** 2 * sum(1 / (r - 4 * rho) ** 4 for r in ds) for ds in dist]
    for v in range(m):
        s = abs(sum(Y[v][r] * F[r] for r in range(m))) + sum(abs(y) * (e + D("1e-30")) for y, e in zip(Y[v], q))
        s += rho * sum(abs(int(v == k) - sum(Y[v][r] * J[r][k] for r in range(m))) for k in range(m))
        if not s + D("1e-30") < rho:
            return False
    return True


def locate(u, at, rows):
    """Prove again that the cube of radius RHO around u holds exactly one zero, and find it to within TIGHT."""
    need(krawczyk(u, at, rows, RHO), "a cube from CC.java does not hold exactly one solution")
    w = u
    for _ in range(8):                      # Newton's method
        F, J, _dist = system(w, at, rows)
        if max(map(abs, F)) < D("1e-42"):
            break
        w = [x - sum(y * f for y, f in zip(row, F)) for x, row in zip(w, inverse(J))]
    need(max(abs(x - y) for x, y in zip(u, w)) + TIGHT < RHO and krawczyk(w, at, rows, TIGHT), "a solution could not be located")
    return w


def distances(z):
    return sorted(((s[0] - t[0]) ** 2 + (s[1] - t[1]) ** 2).sqrt() for i, s in enumerate(z) for t in z[:i])


def classify(solutions):
    """solutions: (n, a, u) from CC.java. Returns the distinct configurations as (points, has a mirror axis, 1/r sum)."""
    reps = []
    for n, a, u in solutions:
        at, rows = chart(n, a)
        z = points(locate(u, at, rows), at)
        z = turned(z, max(range(n), key=lambda i: z[i][0] ** 2 + z[i][1] ** 2), False)  # still within 1e-19 of the true configuration
        key = distances(z)
        if not any(max(abs(s - t) for s, t in zip(key, k)) < 10 * SAME and any(matches(w, v, SAME) for v in views(z, SAME, (False, True))) for w, k in reps):
            need(krawczyk([z[0][0]] + [c for p in z[1:] for c in p], *chart(n, -1), WIDE), "a solution could not be isolated")
            reps.append((z, key))
    out = []
    for i, (w, k) in enumerate(reps):
        need(all(max(abs(s - t) for s, t in zip(k, k2)) > 10 * WIDE for _w, k2 in reps[:i]), "two configurations are too close to tell apart")
        out.append((w, any(matches(w, v, SAME) for v in views(w, SAME, (True,))), sum(1 / d for d in k)))
    return sorted(out, key=lambda c: c[2])


# ---------- claims
def symmetric(n, quiet=False):
    """All configurations with a mirror axis, every family searched from scratch."""
    check_bounds(n)
    sols = []
    for a in range(n % 2, n + 1, 2):
        with tempfile.TemporaryDirectory() as t:
            f = os.path.join(t, "ledger")
            log = kernel("ledger", n, a, 2000000, THREADS, 1e9, f, "quiet").strip()
            _n, _a, _cap, entries, s = read_ledger(f)
            need(not open_nodes(entries), "search incomplete")
        sols += [(n, a, u) for u in s]
        if not quiet:
            print(f"  {a} on the axis, {(n - a) // 2} mirror pairs: {log.split('boxes=')[1].split()[0]} boxes, {len(s)} solution cubes")
    out = classify(sols)
    need(all(c[1] for c in out), "a symmetric family produced a configuration without a mirror axis")
    return out


def full(path, n, replay):
    check_bounds(n)
    m, a, cap, entries, sols = read_ledger(path)
    need((m, a) == (n, -1), "the ledger is for a different problem")
    left, boxes = open_nodes(entries), sum(b for b, _ in entries.values())
    print(f"  ledger: {len(entries)} entries, {boxes:,} boxes, {len(left)} open cells")
    log = kernel("replay", n, -1, cap, THREADS, replay, path).strip()
    print("  " + log.splitlines()[-1])
    need("mismatches=0" in log and "recomputed=0" not in log, "recomputed entries differ from the ledger")
    out = classify([(n, a, u) for u in sols])
    if left:
        raise Fail(f"search not finished: {len(left)} open cells after {boxes:,} boxes; {len(out)} configurations so far")
    return out


# ---------- a search made by verify/Cci.java
def vector_kernel(t):
    """Compile Cci.java into the folder t. Returns a function that runs one of its commands."""
    env = {k: v for k, v in os.environ.items() if "JAVA" not in k.upper() or k.upper() == "JAVA_HOME"}  # JAVA_TOOL_OPTIONS could change the kernel's settings
    # -cp: nothing from CLASSPATH or the current folder may take part
    p = subprocess.run(["javac", "-nowarn", "-cp", t, "-d", t, "--add-modules", "jdk.incubator.vector", "--add-exports", "java.base/jdk.internal.vm.annotation=ALL-UNNAMED", str(ROOT / "verify" / "Cci.java")], capture_output=True, text=True, env=env)
    need(p.returncode == 0, f"Cci.java does not compile: {p.stderr[-800:]}")

    def run(*args):
        with open(Path(t, "errors"), "w+") as err:
            p = subprocess.Popen(["java", "-cp", t, "--add-modules", "jdk.incubator.vector", f"-Xbootclasspath/a:{t}", "-Djdk.incubator.vector.VECTOR_ACCESS_OOB_CHECK=0", "Cci", *map(str, args)], stdout=subprocess.PIPE, stderr=err, text=True, env=env)
            out = []
            for s in p.stdout:
                out.append(s.rstrip("\n"))
                if args[0] == "run" and len(out) % 30 == 2:  # it reports once a minute
                    print("  " + out[-1], flush=True)
            if p.wait():
                err.seek(0)
                raise Fail(f"Cci {args[0]} crashed: {' '.join(out[-3:])[-800:]} {err.read()[-800:]}")
        return out
    return run


def pieces(path, n, replay):
    """The top of the tree is searched again here; its open boxes are the pieces, and the ledger must hold one line for each of them.
    Then pieces drawn at random are computed again for REPLAY_SECONDS, with 1e9 all of them, and must give the same line.
    Returns the configurations, whether every piece was computed in this run, and a remark."""
    text = Path(path).read_text()
    need(text.endswith(" .\n") and text.startswith(f"H n={n} "), f"{path}: unfinished, or for a different problem")
    head, *lines = text.splitlines()
    depth = head.split()[2]
    with tempfile.TemporaryDirectory() as t:
        cci = vector_kernel(t)
        own, *top = cci("pieces", n, depth)  # own: the first line of a ledger with the settings that were audited, and the depth of this one
        need(own.split()[:-1] == head.split()[:-1], f"the ledger has other settings: {head[:300]}")  # the last word is the hash of the class files; another compiler gives another one
        value = lambda k: [Fraction(s.split()[1]) for s in top if s.startswith(k + " ")]
        (lo,), (hi,), (m,), z, cut = map(value, ("Rlo", "Rhi", "M", "z", "cut"))
        need(0 < lo and 8 * n * lo ** 6 < (n - 1) ** 3, "lower bound on R is not proved")
        need(len(z) == n and all(z[i] > z[i + 1] for i in range(n - 1)) and all(z[i] == -z[n - 1 - i] for i in range(n)), "bad comparison vector")
        need(all(sum(z[:k]) > sum(1 / (s - t) ** 2 for s in z[:k] for t in z[k:]) for k in range(1, n)) and z[0] <= hi <= Fraction(16, 5), "upper bound on R is not proved, or too large for the rounding analysis")
        need(0 < m and m * sum(z[:n // 2]) < 1, "the minimum distance is not proved")
        need(cut[0] == -hi and cut[-1] == hi and all(a < b for a, b in zip(cut, cut[1:])), "the strips do not cover the disc")
        crc, above = [s.split()[2] for s in top if s.startswith("p ")], sum(int(s.split()[1]) for s in top if s.startswith("above "))
        line, size, sols = {}, {}, []

        def take(rows):
            for s in rows:
                g = re.fullmatch(r"P (\d+) ([0-9a-f]{8}) (\d+) \d+ \d+ \d+((?: \|(?: -?[\d.]+(?:E-?\d+)?){%d})*) \." % (2 * n - 1), s)
                need(g, f"{path}: malformed or undecided line: {s[:120]}")
                i = int(g[1])
                need(i < len(crc) and i not in line and g[2] == crc[i], f"{path}: piece {i} is unknown, there twice, or another box")
                line[i], size[i] = s, int(g[3])
                sols.extend([D(float(x)) for x in part.split()] for part in g[4].split("|")[1:])

        def compute(todo, f):
            """Cci is given the lines of all other pieces, computes those in todo in a random order and appends their lines to the file f."""
            kept = [s for i, s in line.items() if i not in todo]
            Path(f).write_bytes(("\n".join([own] + kept) + "\n").encode())
            cci("run", n, depth, f"threads={THREADS}", f"seconds={replay}", f"file={f}")
            return Path(f).read_text().splitlines()[1 + len(kept):]

        take(lines)
        missing = set(range(len(crc))) - set(line)
        if missing:
            need(replay >= 1e9, f"search not finished: {len(missing)} of {len(crc)} pieces are missing")
            print(f"  {len(missing):,} of the {len(crc):,} pieces are missing and are computed first", flush=True)
            take(compute(missing, path + ".complete"))
        need(len(line) == len(crc), "pieces were left out")
        print(f"  {len(crc):,} pieces, {above + sum(size.values()):,} boxes with those above the pieces, {len(sols)} solution cubes", flush=True)
        again = set(line) - missing
        if replay < 1e9:  # a random half of the pieces of at most a million boxes, as many of them as the time allows
            again = [i for i in line if size[i] <= 10 ** 6]
            again = set(random.SystemRandom().sample(again, (len(again) + 1) // 2))
        done = len(missing)
        for s in compute(again, Path(t, "again")):
            i = int(s.split()[1])
            need(i in again and line[i] == s, f"piece {i} computed again gives another line: {s[:200]}")
            again.remove(i)
            done += 1
        need(replay < 1e9 or done == len(line), "pieces were left out")
        remark = f"{'only ' if done < len(line) else ''}{done:,} of the {len(line):,} pieces were computed again"
    out = classify([(n, -1, u) for u in sols])
    need(sum(c[1] for c in out) == SYMMETRIC[n], f"--symmetric {n} proves {SYMMETRIC[n]} configurations with a mirror axis, this search found {sum(c[1] for c in out)}")
    return out, done == len(line), remark


# ---------- a search made on the GPU
def fast_kernel(n, t, folder, opts=()):
    """Compile the single-precision kernel into the folder t. Returns a function that runs one of its commands."""
    core = (folder / "core.inc").read_text().replace("FN ", "static ").replace("IARR ", "int[] ").replace("ARR ", "float[] ").replace("UNROLL ", "")
    Path(t, "FC.java").write_text((folder / "shell.java").read_text().replace("//CORE", core))
    env = {k: v for k, v in os.environ.items() if "JAVA" not in k.upper() or k.upper() == "JAVA_HOME"}  # JAVA_TOOL_OPTIONS could change the kernel's settings
    subprocess.run(["javac", "-d", t, str(ROOT / "verify" / "CC.java"), str(Path(t, "FC.java"))], check=True, env=env)

    def run(*args, quiet=False):
        p = subprocess.run(["java", f"-Dn={n}", *opts, "-cp", t, "FC", *map(str, args)], capture_output=True, text=True, env=env)
        need(p.returncode == 0, f"FC {args[0]} crashed: {p.stderr[-800:]}")
        if not quiet:
            print("  " + p.stdout.strip().replace("\n", "\n  "), flush=True)
        return p.stdout
    return run


def root_boxes(n, defs, data):
    """Lemmas 2, 8 and 10 in exact arithmetic: the minimum distance, the range of R, and one root box for every non-decreasing sequence of strips."""
    z = [Fraction(float(x)) for x in kernel("bounds", n, -1).split()[3:]]  # check_bounds() has proved Lemma 2 for this vector
    m = next(x.split()[2] for x in defs.splitlines() if x.split()[1] == "RMIN2")
    need(Fraction(float.fromhex(m.rstrip("f"))) * sum(z[:n // 2]) < 1, "the minimum distance is not proved")
    rows = {*struct.iter_unpack(f"<{4 * n + 1}f", data)}
    one = next(iter(rows))
    lo, R, cut = one[0], one[2 * n], sorted({r[2] for r in rows}) + [one[2 * n]]
    need(8 * n * Fraction(lo) ** 6 < (n - 1) ** 3 and z[0] < Fraction(R) and cut[0] == -R, "the range of R is not proved")
    for s in combinations_with_replacement(range(len(cut) - 1), n - 1):
        mask = sum(1 << i for i in range(1, n - 1) if s[i - 1] == s[i])
        need((lo, 0, *(v for k in s for v in (cut[k], -R)))[:-1] + (0, R, 0, *(v for k in s for v in (cut[k + 1], R)), mask) in rows, f"no root box for the strips {s}")
    print(f"  root boxes: {len(rows)}, {len(cut) - 1} strips, {lo:.6f} <= R <= {R:.6f}, r^2 > {float.fromhex(m.rstrip('f')):.6f}, all proved")


def run_table(source, cells, n, copy):
    """One line per cell: boxes, sum of their hashes, boxes handed over to double precision. Read once; all later steps use the copy."""
    rows = [tuple(map(int, s.split())) for s in open(source)]
    need(len(rows) * 4 * (4 * n + 1) == os.path.getsize(cells) and all(len(r) == 3 and r[0] > 0 and 0 <= r[1] < 2 ** 64 and r[2] >= 0 for r in rows), f"{source}: a cell has no result")
    copy.write_text("".join("%d %d %d\n" % r for r in rows))
    return rows


def fast(n, want, run1, run2, size, replay, folder=ROOT / "verify", opts=()):
    """run1 searched all cells of the top of the tree, run2 the smaller cells that FC refine cuts out of them. The cells are made again here.
    Returns the configurations, whether every box was computed again in this run, and a remark on that."""
    need(5 <= n <= 10, "the single-precision kernel is proved for n <= 10 and tested for n >= 5")
    check_bounds(n)
    with tempfile.TemporaryDirectory() as t:
        fc, box = fast_kernel(n, t, folder, opts), 4 * (4 * n + 1)
        a, b, count1, count2 = (Path(t, name) for name in ("a", "b", "count1", "count2"))
        fc("roots", Path(t, "r"))
        root_boxes(n, fc("defs", quiet=True), Path(t, "r").read_bytes())
        fc("cells", want, a)
        A = run_table(f"{run1}.counts", a, n, count1)
        fc("refine", a, count1, size, b)
        B = run_table(f"{run2}.counts", b, n, count2)
        top = [tuple(map(int, s.split())) for s in open(f"{b}.map")]
        need(len(top) == len(A) and sum(r[0] for r in top) == len(B), "the cells of the second run do not fit")
        need(len(B) > len(A), "the second run must be a search of its own, with smaller cells")
        k = 0
        for x, (c, nodes, h, d) in zip(A, top):
            r = B[k:k + c]
            k += c
            need(x == (nodes + sum(y[0] for y in r), (h + sum(y[1] for y in r)) % 2 ** 64, d + sum(y[2] for y in r)), "the two runs differ")
        print(f"  {sum(r[0] for r in A):,} boxes in {len(A):,} cells; the second run, with {len(B):,} cells, agrees in every one of them", flush=True)
        need(max(r[0] for r in B) <= 10 ** 7, "a cell of the second run is too large to be recomputed: refine more")
        hands = [shutil.copy(f, Path(t, f"hand{i}")) for i, f in enumerate(sorted(glob.glob(glob.escape(run2) + ".*.hand"))) if not f.endswith(".cells.hand")]
        need(sum(r[2] for r in B) * box == sum(map(os.path.getsize, hands)), "handover boxes are missing")
        log = fc("hands", b, count2, THREADS, *hands)
        need(re.search(r"^HANDS cells=\d+ nodes=\d+ mismatches=0 boxes=\d+ identical ", log, re.M), "a cell with a handover does not repeat on the CPU")

        def recount(cells, counts, seconds):
            log = fc("recount", cells, counts, seconds, 10 ** 7, random.SystemRandom().randrange(2 ** 40), THREADS, quiet=True)
            m = re.search(r"^RECOUNT cells=(\d+) nodes=(\d+) mismatches=0 skipped as too large=0 of ", log, re.M)
            need(m, f"a cell does not repeat on the CPU: {log.strip()[:300]}")
            return int(m[1]), int(m[2])

        if replay < 1e9 and len(B) > 1000:
            cells, _ = recount(b, count2, replay)
            complete, remark = False, f"only {cells:,} random ones of the {len(B):,} cells were computed again"
        else:
            X, L, parts, boxes, early = b.read_bytes(), ["%d %d %d" % r for r in B], min(20, len(B) // 1000 + 1), 0, 0
            code = hashlib.sha256("\0".join([str(n), *opts, Path(t, "FC.java").read_text(), (ROOT / "verify" / "CC.java").read_text()]).encode())
            Path(f"{run2}.recount").mkdir(exist_ok=True)
            for k in range(parts):
                x, y, h = b"".join(X[i * box:(i + 1) * box] for i in range(k, len(L), parts)), "\n".join(L[k::parts]) + "\n", code.copy()
                h.update(x + y.encode())
                f = Path(f"{run2}.recount", h.hexdigest())  # the name says which kernel, cells and results were compared
                m = os.environ.get("RESUME") == "1" and f.exists() and re.fullmatch(r"part \d+ nodes (\d+)\n", f.read_text())
                if m:
                    boxes, early = boxes + int(m[1]), early + 1
                    continue
                Path(t, "x").write_bytes(x)
                Path(t, "y").write_text(y)
                cells, nodes = recount(Path(t, "x"), Path(t, "y"), 1e9)
                need(cells == len(L[k::parts]), "cells were left out")
                f.write_text(f"part {k} nodes {nodes}\n")
                boxes += nodes
                print(f"  part {k + 1} of {parts}: {cells:,} cells, {nodes:,} boxes computed again, no difference", flush=True)
            need(boxes == sum(r[0] for r in B), "the recomputed boxes do not add up")
            complete = early == 0
            remark = f"{early} of {parts} parts were not computed again, there are only notes of earlier runs about them" if early else f"all {boxes:,} boxes of the {len(B):,} cells were computed again"
        log = fc("finish", Path(t, "s"), f"{a}.hand", f"{b}.hand", *hands)
        sols = Path(t, "s").read_text().splitlines()
        need(f" cubes={len(sols)} " in log, "the list of solutions is not complete")
        out = classify([(n, -1, [D(x) for x in s.split()]) for s in sols])
    need(sum(c[1] for c in out) == SYMMETRIC[n], f"--symmetric {n} proves {SYMMETRIC[n]} configurations with a mirror axis, this search found {sum(c[1] for c in out)}")
    return out, complete, remark


def show(out):
    for z, mirror, u in out:
        print(f"    sum 1/r = {u:.10f}  R = {z[0][0]:.10f}  {'mirror axis' if mirror else 'NO mirror axis'}")


def main():
    if "--symmetric" in sys.argv:
        n = int(sys.argv[sys.argv.index("--symmetric") + 1])
        out = symmetric(n)
        show(out)
        print(f"PROVED: exactly {len(out)} planar central configurations of {n} equal masses have a mirror axis")
        return
    if "--self-test" in sys.argv:
        return self_test()
    c = json.loads((ROOT / "out" / "candidate.json").read_text())
    n, claim = int(c["n"]), c["claim"]
    need(claim in ("symmetric", "full"), "claim must be 'symmetric' or 'full'")
    complete = True
    if claim == "full" and "runs" in c:
        run1, run2 = (str(ROOT / r) for r in c["runs"])
        out, complete, remark = fast(n, int(c["cells"]), run1, run2, float(c["size"]), float(os.environ.get("REPLAY_SECONDS", 60)))
        print("  " + remark)
    elif claim == "full" and open(ROOT / c["ledger"]).read(4) == "H n=":
        out, complete, remark = pieces(str(ROOT / c["ledger"]), n, float(os.environ.get("REPLAY_SECONDS", 60)))
        print("  " + remark)
    else:
        out = symmetric(n) if claim == "symmetric" else full(str(ROOT / c["ledger"]), n, float(os.environ.get("REPLAY_SECONDS", 60)))
    show(out)
    got = [len(out), sum(m for _, m, _ in out)]
    need(got == [c["classes"], c["with_mirror_axis"]], f"claimed {c['classes']} configurations, {c['with_mirror_axis']} with a mirror axis; found {got[0]} and {got[1]}")
    if not complete:
        print(f"NOT PROVED: nothing wrong was found, but {remark}. PASS needs REPLAY_SECONDS=1e9, in one go and without RESUME")
        sys.exit(2)
    print(f"PASS: exactly {got[0]} planar central configurations of {n} equal masses{' have a mirror axis' if claim == 'symmetric' else f', {got[1]} of them with a mirror axis'}")


def fast_test(t, sols):
    """The single-precision kernel for n = 6: its own tests, then two GPU runs (verify/test_n6), intact and with five kinds of damage."""
    Path(t, "u").write_text("".join(" ".join(map(str, u)) + "\n" for u in sols))
    fc = fast_kernel(6, t, ROOT / "verify")
    need(" failures=0 " in fc("fuzz", 300, Path(t, "u")), "the fast kernel lost a solution")
    need(", 0 too small, " in fc("pairs", 1000000, random.SystemRandom().randrange(2 ** 40)), "a pair bound is too small")
    check = lambda d, size=100, replay=1e9: fast(6, 2000, str(d / "a6"), str(d / "b6"), size, replay)
    copy = lambda name: Path(shutil.copytree(ROOT / "verify" / "test_n6", Path(t, name)))
    d = copy("intact")
    out, complete, remark = check(d)
    need(complete and [len(out), sum(c[1] for c in out)] == [KNOWN[6]] * 2, f"fast n=6: wrong count {len(out)}")
    print(f"fast n=6: {len(out)} ok; {remark}")
    os.environ["RESUME"] = "1"
    for name, (_, complete, remark) in (("notes of an earlier run", check(d)), ("little time", check(d, replay=1))):
        need(not complete, f"a check with {name} counts as complete")
        print(f"not complete ({name}): {remark}")
    del os.environ["RESUME"]

    def shorter(d, runs):
        """Report one cell two boxes short, in one run or in both."""
        A, B = ([list(map(int, s.split())) for s in open(d / f)] for f in ("a6.counts", "b6.counts"))
        k = 0
        for x, m in zip(A, open(d / "b6.cells.map")):
            c = int(m.split()[0])
            y = next((r for r in B[k:k + c] if r[2] == 0 and r[0] > 50), None)
            k += c
            if y:
                break
        for r in (x, y)[:runs]:
            r[0], r[1] = r[0] - 2, (r[1] - 12345) % 2 ** 64
        for f, T in (("a6.counts", A), ("b6.counts", B)):
            (d / f).write_text("".join(" ".join(map(str, r)) + "\n" for r in T))

    def boxes(d, change):
        f = d / "b6.0.hand"
        f.write_bytes(change(f.read_bytes()))

    for name, size, damage, why in (("same fault in both runs", 100, lambda d: shorter(d, 2), "a cell does not repeat on the CPU"), ("fault in one run", 100, lambda d: shorter(d, 1), "the two runs differ"),
                                    ("missing handover box", 100, lambda d: boxes(d, lambda x: x[100:]), "handover boxes are missing"),
                                    ("changed handover box", 100, lambda d: boxes(d, lambda x: bytes([x[0] ^ 1]) + x[1:]), "a cell with a handover does not repeat"),
                                    ("single run given twice", 1e9, lambda d: shutil.copy(d / "a6.counts", d / "b6.counts"), "must be a search of its own")):
        d = copy(name)
        damage(d)
        try:
            check(d, size)
        except Fail as e:
            need(why in str(e), f"{name}: rejected for another reason: {e}")
            print(f"rejected ({name}): {e}")
        else:
            raise Fail(f"a search with a {name} was accepted")


def pieces_test(t):
    """Complete searches with Cci.java for n = 3..6, a half-finished ledger, then nine kinds of damage to the ledger for n = 5."""
    cci = vector_kernel(t)
    for n in range(3, 7):
        f = Path(t, f"p{n}")
        cci("run", n, f"depth={max(1, n - 2)}", f"threads={THREADS}", f"file={f}")
        out, complete, remark = pieces(str(f), n, 1e9)
        need(complete and [len(out), sum(c[1] for c in out)] == [KNOWN[n]] * 2, f"Cci n={n}: wrong count {len(out)}")
        need(not pieces(str(f), n, 0)[1], "a check that computed nothing again counts as complete")
        print(f"Cci n={n}: {len(out)} ok, {remark}")
    good = Path(t, "p5").read_text()
    row = good.splitlines()
    k, e = (next(i for i, s in enumerate(row) if i and ("|" in s) == want) for want in (True, False))
    change = lambda i, *s: "\n".join([*row[:i], *s, *row[i + 1:]]) + "\n"
    Path(t, "half").write_text("\n".join(row[:1] + row[1::2]) + "\n")
    out, complete, remark = pieces(str(Path(t, "half")), 5, 1e9)
    need(complete and len(out) == KNOWN[5] and sorted(Path(t, "half.complete").read_text().splitlines()) == sorted(row), "an unfinished ledger was not finished correctly")
    print(f"unfinished ledger: {len(out)} ok, {remark}")
    for name, text, why in (("missing piece", change(e), "search not finished"), ("piece that is there twice", change(e, row[e], row[e]), "there twice"), ("line that is cut off", change(e, row[e][:-3]), "malformed or undecided"),
                            ("unfinished last line", good[:-4], "unfinished"), ("undecided box", change(k, row[k].replace(" |", " UNDECIDED", 1)), "malformed or undecided"),
                            ("changed box count", change(e, re.sub(r"^(P \d+ \S+ )(\d+)", lambda g: g[1] + str(int(g[2]) + 1), row[e])), "gives another line"), ("dropped solution", change(k, re.sub(r" \|[^|]*? \.$", " .", row[k])), "gives another line"),
                            ("box of another piece", change(e, re.sub(r"[0-9a-f]{8}", "0123abcd", row[e], count=1)), "another box"), ("different setting", good.replace("small=0.03", "small=0.02", 1), "other settings")):
        Path(t, "bad").write_text(text)
        try:
            pieces(str(Path(t, "bad")), 5, 5 if name == "missing piece" else 1e9)
        except Fail as x:
            need(why in str(x), f"{name}: rejected for another reason: {x}")
            print(f"rejected ({name}): {str(x)[:90]}")
        else:
            raise Fail(f"a ledger with a {name} was accepted")


def self_test():
    for n in range(3, 8):
        out = symmetric(n, True)
        need(len(out) == KNOWN[n], f"symmetric n={n}: {len(out)} instead of {KNOWN[n]}")
        print(f"symmetric n={n}: {len(out)} ok")
    with tempfile.TemporaryDirectory() as t:
        for n in range(3, 7):
            f = os.path.join(t, str(n))
            kernel("ledger", n, -1, 20000 if n < 6 else 500000, THREADS, 1e9, f, "quiet")
            out = full(f, n, 5)
            need([len(out), sum(c[1] for c in out)] == [KNOWN[n]] * 2, f"full n={n}: wrong count {len(out)}")
            fz = kernel("fuzz", n, -1, 20000, f).strip()
            need(fz.endswith("failures=0"), fz)
            print(f"full n={n}: {len(out)} ok; {fz}")
        good = Path(t, "5").read_text().splitlines()
        big = max(range(1, len(good)), key=lambda i: good[i].count("|"))
        worse = {"missing entry": good[:big] + good[big + 1:], "changed box count": [re.sub(r'" (\d+) "', lambda m: f'" {int(m[1]) + 1} "', s) if s[0] == "E" else s for s in good],
                 "dropped solutions": good[:big] + [good[big].split(" |")[0]] + good[big + 1:], "undecided box": good[:-1] + [good[-1] + " UNDECIDED 01"]}
        for name, lines in worse.items():
            f = os.path.join(t, "bad")
            Path(f).write_text("\n".join(lines) + "\n")
            try:
                full(f, 5, 20)
            except Fail as e:
                print(f"rejected ({name}): {str(e)[:90]}")
            else:
                raise Fail(f"a ledger with a {name} was accepted")
        u = read_ledger(os.path.join(t, "5"))[4][0]
        need(krawczyk(u, *chart(5, -1), D("1e-6")) and not krawczyk([x + D("3e-6") for x in u], *chart(5, -1), D("1e-6")), "Lemma 7 does not separate a zero from a non-zero")
        fast_test(t, read_ledger(os.path.join(t, "6"))[4])
        pieces_test(t)
    print("SELF-TEST OK")


if __name__ == "__main__":
    try:
        main()
    except Fail as e:
        print("FAIL:", e)
        sys.exit(1)
