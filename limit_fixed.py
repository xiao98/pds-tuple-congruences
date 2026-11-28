"""Fixed-formula check (no fitted parameters) of the conjectural 3-adic limit:
    A_k(3^j m) * t_k(1) = A_k(3^j) * t_k(m)   (mod 3^e),   s(m) = sum_{d | m, 3 !| d} d^(-k-1),
    k = 2 mod 4:  t_k(m) = s(m) - (2^-k + 2) s(m/2) + 2^(1-k) s(m/4)      [= (1 - 2^-k V)(1 - 2V) s]
    k = 4, 8:     t_k(m) = s(m) + s(m/2)/4
Prints the exact e for each level j. usage: python limit_fixed.py N k  (needs Fk_{k}_{N}.npy)"""
import sys
import numpy as np
N = int(sys.argv[1]); K = int(sys.argv[2]); E = 16; MOD = 3 ** E
P = np.load(f"Fk_{K}_{N}.npy"); w = -K - 1; NS = N // 3
SV = np.zeros(NS + 1, dtype=object)
for d in range(1, NS + 1):
    if d % 3: SV[d::d] += pow(d, w, MOD)
s = lambda m: int(SV[m])
if K % 4 == 2: c1 = -(pow(2, -K, MOD) + 2); c2 = pow(2, 1 - K, MOD)
else: c1 = pow(4, -1, MOD); c2 = 0
t = lambda m: (s(m) + (c1 * s(m // 2) if m % 2 == 0 else 0) + (c2 * s(m // 4) if m % 4 == 0 else 0)) % MOD
def v3(x):
    x = int(x) % MOD
    if x == 0: return E
    v = 0
    while x % 3 == 0: x //= 3; v += 1
    return v
for J in range(1, 8):
    q = 3 ** J; A1 = int(P[q]); M = N // q
    e = min(v3(int(P[q * m]) * t(1) - A1 * t(m)) for m in range(1, M + 1))
    print(f"k={K} j={J}: holds mod 3^{e}  ({M} values of m; v3(A_k(3^j)) = {v3(A1)})")
