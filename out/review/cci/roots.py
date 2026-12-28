"""The start boxes of Cci against Lemma 10, in exact arithmetic: one for every non-decreasing sequence of 5 strips.   python roots.py"""
import os, subprocess
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb
os.chdir(os.path.dirname(os.path.abspath(__file__))); F = ["--add-modules", "jdk.incubator.vector"]
subprocess.run(["javac", "-nowarn", "-d", "cls", "-cp", "cls", *F, "Roots.java"], check=True, capture_output=True)
out = subprocess.run(["java", *F, "-Xbootclasspath/a:cls", "Roots", *map(str, range(3, 11))], capture_output=True, text=True, check=True).stdout.splitlines(); rows = {}
for s in out:
    if s[0] == "n": _, n, lo, hi = s.split(); n = int(n); head = rows[n] = [Q(lo), Q(hi), []]
    else: head[2].append(s.split())
for n, (Rlo, R, L) in rows.items():
    cut = sorted({Q(x) for r in L for x in r[1 + 2:1 + 2 * n:2]} | {R}); assert len(cut) == 6 and cut[0] == -R, "strips"; want = {}
    for s in combinations_with_replacement(range(5), n - 1):
        lo, hi = [Rlo, 0], [R, 0]
        for k in s: lo += [cut[k], -R]; hi += [cut[k + 1], R]
        same = "00" + "".join(str(int(s[i - 1] == s[i - 2])) for i in range(2, n)); first = min(i for i in range(1, n) if s[i - 1] == s[-1]); want[",".join(map(str, s))] = (lo, hi, same, first)
    got = {r[0]: ([Q(x) for x in r[1:1 + 2 * n]], [Q(x) for x in r[1 + 2 * n:1 + 4 * n]], r[-2], int(r[-1])) for r in L}
    assert got == want and len(L) == len(want) == comb(n + 3, 4), n; print(f"n = {n}: {len(L)} start boxes, one for every sequence of strips; strips cover [-R, R], y covers [-R, R], order flags right")
