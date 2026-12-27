"""Skeptic: exact inputs for BoxAttack/TreeCheck. Shapes: n = 8, 9 from out/gpu/list_n*.json, the others from my own multi-start searches (num_n*.npz).
Own Newton's method in 60-digit decimals; every shape is turned onto every furthest body, with and without a reflection. |value| < 1e-40 is written as 0."""
import json
from decimal import Decimal as D, getcontext
from pathlib import Path
import numpy as np
getcontext().prec = 60
H = Path(__file__).resolve().parent


def F(z):
    out = []
    for i, (x, y) in enumerate(z):
        a, b = x, y
        for j, (p, q) in enumerate(z):
            if j != i:
                u, v = x - p, y - q; r2 = u * u + v * v; k = 1 / (r2 * r2.sqrt()); a -= u * k; b -= v * k
        out += [a, b]
    return out


def newton(z, steps):
    """unknowns R, x1, y1, ... (body 0 at (R, 0)); the equation F_0y is left out"""
    n = len(z)
    for _ in range(steps):
        f = F(z); rows = [0] + list(range(2, 2 * n)); J = [[D(0)] * (2 * n) for _ in range(2 * n)]
        for i in range(n):
            for e in range(2): J[2 * i + e][2 * i + e] += 1
            for j in range(n):
                if j != i:
                    d = (z[i][0] - z[j][0], z[i][1] - z[j][1]); r2 = d[0] ** 2 + d[1] ** 2; k = 1 / (r2 * r2.sqrt())
                    for e in range(2):
                        for g in range(2):
                            t = (k if e == g else 0) - 3 * d[e] * d[g] * k / r2; J[2 * i + e][2 * i + g] -= t; J[2 * i + e][2 * j + g] += t
        A = [[J[r][c] for c in rows] + [-f[r]] for r in rows]; m = len(A)
        for c in range(m):
            p = max(range(c, m), key=lambda r: abs(A[r][c])); A[c], A[p] = A[p], A[c]; w = A[c][c]; A[c] = [x / w for x in A[c]]
            for r in range(m):
                if r != c and A[r][c]: w = A[r][c]; A[r] = [x - w * y for x, y in zip(A[r], A[c])]
        s = [A[r][m] for r in range(m)]; z = [(z[0][0] + s[0], D(0))] + [(z[i][0] + s[2 * i - 1], z[i][1] + s[2 * i]) for i in range(1, n)]
    return z


def turn(z, b, mir):
    if mir: z = [(x, -y) for x, y in z]
    p, q = z[b]; r = (p * p + q * q).sqrt(); w = [((x * p + y * q) / r, (y * p - x * q) / r) for x, y in z]; w[b] = (r, D(0)); return [w[b]] + w[:b] + w[b + 1:]


for n in (5, 6, 7, 8, 9, 10):
    if n in (8, 9): shapes = [[(D(x), D(y)) for x, y in c['points']] for c in json.load(open(H.parents[1] / 'gpu' / f'list_n{n}.json'))]
    else: shapes = [[(D(float(x)), D(float(y))) for x, y in X] for X in np.load((H if n == 10 else H.parent) / f'num_n{n}.npz')['X']]
    out, worst, moved = [], D(0), D(0)
    for k, z in enumerate(shapes):
        z = turn(z, max(range(n), key=lambda i: z[i][0] ** 2 + z[i][1] ** 2), False); w = newton(z, 4); moved = max(moved, max(abs(a - b) for s, t in zip(z, w) for a, b in zip(s, t))); z = w
        worst = max(worst, max(map(abs, F(z)))); r = [(x * x + y * y).sqrt() for x, y in z]
        for b in range(n):
            if r[b] > max(r) - D('1e-30'):
                for mir in (0, 1): out.append(f"{k} {b} {mir} " + ' '.join('0' if abs(v) < D('1e-40') else format(v, '.45f') for p in turn(z, b, mir) for v in p))
    (H / f'sols_n{n}.txt').write_text('\n'.join(out) + '\n'); print(f'n={n}: {len(shapes)} shapes, {len(out)} orientations, |F| <= {worst:.1e}, Newton moved the input by {moved:.1e}', flush=True)
