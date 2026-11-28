"""D_j(k) = min over m of v3( A_k(3^{j+1} m) - A_k(3^j m) ), j = 0,1,2,...  (cap 3^16)
usage: python u3.py N KMAX"""
import sys
import numpy as np
N = int(sys.argv[1]); KMAX = int(sys.argv[2]); E = 16; MOD = 3 ** E; B = 3 ** 8
def f(m):
    a = np.zeros(N + 1, dtype=np.int64); j = 0
    while True:
        e1, e2 = m * j * (3 * j - 1) // 2, m * j * (3 * j + 1) // 2
        if e1 > N: break
        s = -1 if j % 2 else 1; a[e1] += s
        if j and e2 <= N: a[e2] += s
        j += 1
    return a % MOD
def mul(a, b):
    a0, a1 = a % B, a // B; b0, b1 = b % B, b // B
    c0 = np.convolve(a0, b0)[:N + 1] % MOD
    c1 = (np.convolve(a0, b1)[:N + 1] % B + np.convolve(a1, b0)[:N + 1] % B) % B
    return (c0 + c1 * B) % MOD
def inv_sparse(a):
    nz = np.nonzero(a)[0][1:]; co = [int(c) for c in a[nz]]; nz = [int(i) for i in nz]; b = [0] * (N + 1); b[0] = 1
    for n in range(1, N + 1):
        s = 0
        for i, c in zip(nz, co):
            if i > n: break
            s += c * b[n - i]
        b[n] = (-s) % MOD
    return np.array(b, dtype=np.int64)
def vmin(x):
    x = x[x != 0]
    if len(x) == 0: return "inf"
    v = 0
    while not (x % 3).any(): x = x // 3; v += 1
    return v
F = mul(f(6), mul(mul(inv_sparse(f(1)), inv_sparse(f(2))), inv_sparse(f(3))))
assert list(F[:6]) == [1, 1, 3, 5, 10, 15]
P = np.zeros(N + 1, dtype=np.int64); P[0] = 1
print("k : D_0 D_1 D_2 ...  (number of m tested in brackets); second line: same restricted to m prime to 3", flush=True)
for k in range(1, KMAX + 1):
    P = mul(P, F); row = []; row2 = []; j = 0
    while 3 ** (j + 1) * 20 <= N:
        a, b = 3 ** j, 3 ** (j + 1); M = N // b; ms = np.arange(1, M + 1)
        d = (P[b * ms] - P[a * ms]) % MOD
        row.append(f"{vmin(d)}[{M}]"); row2.append(str(vmin(d[ms % 3 != 0]))); j += 1
    print(k, ":", " ".join(row), "|", " ".join(row2), flush=True)
