"""Skeptic: Lemmas 2(ii) and 8 for n = 10 in exact fractions with a comparison vector of my own (collinear configuration by Newton's method, stretched by 1e-6), and RMIN2, Rmin, Rmax of the kernel."""
import subprocess
from fractions import Fraction as Q
import numpy as np
for n in (5, 6, 7, 8, 9, 10):
    z = (n - 1 - 2 * np.arange(n)) / 2.0
    for _ in range(60):
        d = z[:, None] - z[None] + np.eye(n); s = np.sign(d) * (1 - np.eye(n)); F = z - (s / d ** 2).sum(1); J = -2 / np.abs(d) ** 3 * (1 - np.eye(n)); J = -J * -1; np.fill_diagonal(J, 0); np.fill_diagonal(J, 1 - J.sum(1)); z = z - np.linalg.solve(J, F)
    z = (z - z[::-1]) / 2 * (1 + 1e-6); e = [Q(float(x)) for x in z]
    ok = all(sum(e[:k]) > sum(1 / (a - b) ** 2 for a in e[:k] for b in e[k:]) for k in range(1, n)) and all(e[i] == -e[n - 1 - i] for i in range(n)) and all(e[i] > e[i + 1] for i in range(n - 1)); P = sum(e[:n // 2])
    defs = dict(l.split()[1:3] for l in subprocess.run(['java', f'-Dn={n}', '-cp', 'cls', 'FC', 'defs'], capture_output=True, text=True).stdout.splitlines()); m = Q(float.fromhex(defs['RMIN2'].rstrip('f')))
    print(f"n={n}: hypotheses of Lemma 2(ii) {ok}, 1/P = {float(1 / P):.9f}, RMIN2 = {float(m):.9f}, RMIN2 < 1/P: {m * P < 1}, R < {float(e[0]):.7f}")
