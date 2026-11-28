"""Exact power-series toolbox (Python ints / Fractions) and rational-function recognition in x."""
from fractions import Fraction as Fr
import sympy as sp
N = 240
def f(m):
    a = [0] * (N + 1); j = 0
    while True:
        e1, e2 = m * j * (3 * j - 1) // 2, m * j * (3 * j + 1) // 2
        if e1 > N: break
        s = -1 if j % 2 else 1; a[e1] += s
        if j and e2 <= N: a[e2] += s
        j += 1
    return a
def mul(a, b):
    c = [0] * (N + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(N + 1 - i):
                if b[j]: c[i + j] += x * b[j]
    return c
def inv(a):
    assert a[0] in (1, -1); b = [0] * (N + 1); b[0] = a[0]
    for n in range(1, N + 1): b[n] = -a[0] * sum(a[i] * b[n - i] for i in range(1, n + 1))
    return b
def pw(a, k):
    if k < 0: a = inv(a); k = -k
    r = [1] + [0] * N
    for _ in range(k): r = mul(r, a)
    return r
def eta(exps):                       # exps: {m: r}  ->  prod f_m^r
    r = [1] + [0] * N
    for m, e in exps.items(): r = mul(r, pw(f(m), e))
    return r
def shift(a, s): return [0] * s + a[:N + 1 - s]
def U3(a): return [a[3 * i] if 3 * i <= N else None for i in range(N // 3 + 1)]
X = sp.symbols('x')
x = shift(eta({1: 3, 6: 9, 2: -3, 3: -9}), 1)       # hauptmodul of Gamma_0(6):  q f1^3 f6^9 / (f2^3 f3^9)
_xp = {}
def xpow(n, L):
    if (n, L) not in _xp:
        r = [1] + [0] * N
        for _ in range(n): r = mul(r, x)
        _xp[(n, L)] = r[:L]
    return _xp[(n, L)]
def ratx(g, dn, dd, L=None):
    """find P, Q in Q[x], deg P <= dn, deg Q <= dd with g*Q(x) = P(x) + O(q^L); returns sympy P/Q or None"""
    g = [c for c in g if c is not None]; L = L or len(g); g = g[:L]
    cols = []
    for i in range(dd + 1):                         # g * x^i
        xp = xpow(i, L); c = [0] * L
        for a_, u in enumerate(g):
            if u:
                for b_ in range(L - a_):
                    if xp[b_]: c[a_ + b_] += u * xp[b_]
        cols.append(c)
    for i in range(dn + 1): cols.append([-v for v in xpow(i, L)])
    M = sp.Matrix(L, len(cols), lambda r, c: cols[c][r]); ns = M.nullspace()
    if not ns: return None
    v = ns[0]; Q = sum(v[i] * X ** i for i in range(dd + 1)); P = sum(v[dd + 1 + i] * X ** i for i in range(dn + 1))
    return sp.factor(sp.cancel(P / Q))
