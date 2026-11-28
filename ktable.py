"""min 3-adic valuation of A_k(m n + t) for k in [-KNEG, KPOS] on selected progressions (cap 3^14).
usage: python ktable.py N KNEG KPOS"""
import sys
import numpy as np
N = int(sys.argv[1]); KNEG = int(sys.argv[2]); KPOS = int(sys.argv[3]); E = 14; MOD = 3 ** E
PROG = [(3, 1), (3, 2), (6, 4), (6, 5), (12, 10), (12, 7), (12, 11), (12, 1), (12, 4), (18, 15), (36, 30), (4, 3)]
def f(m):
    a = np.zeros(N + 1, dtype=object); j = 0
    while True:
        e1, e2 = m * j * (3 * j - 1) // 2, m * j * (3 * j + 1) // 2
        if e1 > N: break
        s = -1 if j % 2 else 1; a[e1] += s
        if j and e2 <= N: a[e2] += s
        j += 1
    return a
def mul(a, b):
    # split into 2 limbs to stay inside int64
    B = 3 ** 7; a = np.asarray(a, dtype=np.int64); b = np.asarray(b, dtype=np.int64)
    a0, a1 = a % B, a // B; b0, b1 = b % B, b // B
    c00 = np.convolve(a0, b0)[:N + 1]; c01 = (np.convolve(a0, b1)[:N + 1] + np.convolve(a1, b0)[:N + 1]) % B
    return (c00 + c01 * B) % MOD
def inv(a):
    a = [int(x) for x in a]; b = [0] * (N + 1); b[0] = 1; nz = [i for i in range(1, N + 1) if a[i]]
    for n in range(1, N + 1):
        s = 0
        for i in nz:
            if i > n: break
            s += a[i] * b[n - i]
        b[n] = (-s) % MOD
    return np.array(b, dtype=np.int64)
def vmin(x):
    x = x[x != 0]
    if len(x) == 0: return "inf"
    v = 0
    while not (x % 3).any(): x = x // 3; v += 1
    return v
f1, f2, f3, f6 = (np.array([int(t) % MOD for t in f(m)], dtype=np.int64) for m in (1, 2, 3, 6))
F = mul(f6, mul(mul(inv(f1), inv(f2)), inv(f3))); Fi = mul(mul(f1, f2), mul(f3, inv(f6)))
assert list(F[:6]) == [1, 1, 3, 5, 10, 15]
rows = {}
for base, sgn, K in ((F, 1, KPOS), (Fi, -1, KNEG)):
    P = np.zeros(N + 1, dtype=np.int64); P[0] = 1
    for k in range(1, K + 1):
        P = mul(P, base); rows[sgn * k] = [vmin(P[t::m]) for m, t in PROG]
print("k    " + " ".join(f"{m}n+{t}".rjust(7) for m, t in PROG))
for k in sorted(rows): print(str(k).rjust(4), " ".join(str(v).rjust(7) for v in rows[k]))
