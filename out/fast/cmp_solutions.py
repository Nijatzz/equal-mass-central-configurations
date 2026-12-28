"""python cmp_solutions.py A B: compares the solutions (not the box counts) of the pieces that two ledgers of different programs have in common; exit code 1 if they differ.
The centres of the cubes may differ in the last digits, 1e-9 is allowed"""
import sys
def read(f): return {s.split()[1]: (s.split()[2], sorted([float(x) for x in q.split()] for q in s[:-2].split("|")[1:]), "UNDECIDED" in s) for s in open(f).read().split("\n")[1:] if s.endswith(" .")}
a, b = map(read, sys.argv[1:3]); c = a.keys() & b.keys(); bad = []
for i in c:
    (k, x, u), (l, y, v) = a[i], b[i]; near = lambda p, q: max(abs(s - t) for s, t in zip(p, q)) < 1e-9
    if k != l or u or v or len(x) != len(y) or not all(any(near(p, q) for q in y) for p in x) or not all(any(near(p, q) for q in x) for p in y): bad.append(i)
print(f"{len(a)} and {len(b)} pieces, {len(c)} in both, with solutions {sum(bool(a[i][1]) for i in c)}, solutions {sum(len(a[i][1]) for i in c)}; pieces that differ: {len(bad)}", bad[:5]); sys.exit(bool(bad) or not c)
