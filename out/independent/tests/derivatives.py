"""Exact proof of two constants (rational arithmetic, Sturm's theorem). Along any straight line with unit speed, r = |d|:
  Lemma 16:  the unit vector e = d/r satisfies  |e''''| <= 10/r^4
  Lemma 18:  f = d/r^3 satisfies               |f'''| <= 24/r^5
On the line d = (x, Y) put c = x/r, s = Y/r. By exact differentiation the derivative times the power of r is (A(c), s B(c)) with polynomials A, B,
so the claim is K^2 - A^2 - (1-c^2) B^2 >= 0 on [-1, 1]."""
from fractions import Fraction as F

def mul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] += x * y
    return r
def add(a, b, k=1):
    n = max(len(a), len(b)); return trim([(a[i] if i < len(a) else F(0)) + k * (b[i] if i < len(b) else F(0)) for i in range(n)])
def trim(a):
    while len(a) > 1 and a[-1] == 0: a = a[:-1]
    return a
def rem(a, b):
    """quotient and remainder of polynomials (coefficients from low to high)"""
    a, b = trim(a), trim(b); q = [F(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        k, s = a[-1] / b[-1], len(a) - len(b); q[s] = k; a = trim(add(a, mul([F(0)] * s + [k], b), -1))
    return q, a
def ev(a, x): return sum(c * x ** i for i, c in enumerate(a))
def roots(a, lo, hi):
    """number of different real roots in (lo, hi]"""
    s = [a, trim([i * x for i, x in enumerate(a)][1:] or [F(0)])]
    while any(rem(s[-2], s[-1])[1]): s.append([-x for x in rem(s[-2], s[-1])[1]])
    def changes(x):
        v = [t for t in (ev(p, x) for p in s) if t != 0]; return sum(p * q < 0 for p, q in zip(v, v[1:]))
    return changes(lo) - changes(hi)

def derivative(t):
    """d/dx of a sum of coef * x^a Y^b r^-k"""
    out = {}
    for (a, b, k), c in t.items():
        if a: out[a - 1, b, k] = out.get((a - 1, b, k), F(0)) + a * c
        out[a + 1, b, k + 2] = out.get((a + 1, b, k + 2), F(0)) - k * c
    return out
def in_c(t, s_power, power):
    """times r^power, as a polynomial in c after dividing by s^s_power; Y^2 = r^2 (1-c^2)"""
    p = [F(0)]
    for (a, b, k), co in t.items():
        assert a + b - k == -power and b >= s_power and (b - s_power) % 2 == 0
        q = [F(0)] * a + [co]
        for _ in range((b - s_power) // 2): q = mul(q, [F(1), F(0), F(-1)])
        p = add(p, q)
    return p
def prove(name, k, order, power, K):
    """vector (x, Y) r^-k, derivative of the given order: |.| <= K / r^power"""
    X, Z = {(1, 0, k): F(1)}, {(0, 1, k): F(1)}
    for _ in range(order): X, Z = derivative(X), derivative(Z)
    A, B, w = in_c(X, 0, power), in_c(Z, 1, power), [F(1), F(0), F(-1)]
    G = add([F(K) ** 2], add(mul(A, A), mul(w, mul(B, B))), -1); biggest = max(float(K * K - ev(G, F(i, 500))) for i in range(-500, 501)) ** 0.5
    while ev(G, 1) == 0 == ev(G, -1): G, r = rem(G, w); assert not any(r); G = trim(G)      # equality at c = +-1: divide by 1-c^2
    assert ev(G, F(0)) > 0 and roots(G, F(-1001, 1000), F(1)) == 0
    print(f"proved: {name} <= {K}/r^{power}   (largest value found by sampling: {biggest:.4f})")
    return A, B

assert roots([F(-1), F(0), F(4)], F(-1), F(1)) == 2 and roots([F(1), F(0), F(4)], F(-1), F(1)) == 0
assert in_c(derivative({(1, 0, 3): F(1)}), 0, 3) == [F(1), F(0), F(-3)]                    # (x/r^3)' = (1 - 3c^2)/r^3
prove("|e''''|, e = d/r,", 1, 4, 4, 10)
prove("|f'''|, f = d/r^3,", 3, 3, 5, 24)
