"""Save F^k mod 3^16 up to q^N for several k (files Fk_{k}_{N}.npy). usage: python savek.py N k1 k2 ..."""
import sys, os
import numpy as np
N = int(sys.argv[1]); KS = sorted(int(x) for x in sys.argv[2:]); E = 16; MOD = 3 ** E; B = 3 ** 8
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
    nz = [int(i) for i in np.nonzero(a)[0][1:]]; co = [int(a[i]) for i in nz]; b = [0] * (N + 1); b[0] = 1
    for n in range(1, N + 1):
        s = 0
        for i, c in zip(nz, co):
            if i > n: break
            s += c * b[n - i]
        b[n] = (-s) % MOD
    return np.array(b, dtype=np.int64)
F = mul(f(6), mul(mul(inv_sparse(f(1)), inv_sparse(f(2))), inv_sparse(f(3))))
assert list(F[:6]) == [1, 1, 3, 5, 10, 15]
P = np.zeros(N + 1, dtype=np.int64); P[0] = 1
for k in range(1, KS[-1] + 1):
    P = mul(P, F)
    if k in KS: np.save(f"Fk_{k}_{N}.npy", P); print("saved", k, flush=True)
