"""For even k: fit A_k(3^j m) ~ a s(m) + b s(m/2) + c s(m/4) + d chi_{-4}(m) s(m), s(m) = sum_{d|m, 3!|d} d^(-k-1),
print valuations, rational guesses for b/a and c/a, and the exact precision. usage: python limitk.py N k"""
import sys
import numpy as np
N = int(sys.argv[1]); K = int(sys.argv[2]); E = 16; MOD = 3 ** E
P = np.load(f"Fk_{K}_{N}.npy"); w = -K - 1
def v3(x):
    x = int(x) % MOD
    if x == 0: return E
    v = 0
    while x % 3 == 0: x //= 3; v += 1
    return v
chi = lambda m: 0 if m % 2 == 0 else (1 if m % 4 == 1 else -1)
NS = N // 3
SV = np.zeros(NS + 1, dtype=object)
for d in range(1, NS + 1):
    if d % 3: SV[d::d] += pow(d, w, MOD)
def s(m): return int(SV[m]) % MOD
def ratrec(x, M):
    x %= M; best = None
    for q in range(1, 3000):
        if q % 3 == 0: continue
        p = x * q % M
        for pp in (p, p - M):
            if abs(pp) * q < M ** 0.5 / 2 and (best is None or abs(pp) * q < abs(best[0]) * best[1]): best = (pp, q)
    return f"{best[0]}/{best[1]}" if best else "?"
i2 = pow(2, -1, MOD)
for J in range(1, 8):
    q = 3 ** J
    if q * 50 > N: break
    L = {m: int(P[q * m]) for m in range(1, N // q + 1)}
    apd = L[1]; amd = L[7] * pow(s(7), -1, MOD) % MOD; a = (apd + amd) * i2 % MOD; d = (apd - amd) * i2 % MOD
    b = (L[2] - a * s(2)) % MOD; c = (L[4] - a * s(4) - b * s(2)) % MOD
    res = min(v3(L[m] - (a * s(m) + d * chi(m) * s(m) + (b * s(m // 2) if m % 2 == 0 else 0) + (c * s(m // 4) if m % 4 == 0 else 0))) for m in L)
    va = v3(a); txt = ""
    if va < res:
        M = 3 ** (res - va); ia = pow((a // 3 ** va) % M, -1, M)
        if v3(b) >= va and v3(c) >= va: txt = f" b/a={ratrec((b // 3 ** va) * ia, M)} c/a={ratrec((c // 3 ** va) * ia, M)} (mod 3^{res - va})"
    if va < res and J >= 5:
        M = 3 ** (res - va); ia = pow((a // 3 ** va) % M, -1, M); B_ = (b // 3 ** va) * ia % M; C_ = (c // 3 ** va) * ia % M
        al = [(sg, i) for sg in (1, -1) for i in range(-16, 17)]
        val = lambda t: t[0] * pow(2, t[1], M) % M
        hits = [(x, y) for x in al for y in al if x <= y and (-(val(x) + val(y))) % M == B_ and val(x) * val(y) % M == C_]
        one = [x for x in al if (-val(x)) % M == B_] if C_ == 0 else []
        txt += f"  (1-xV)(1-yV) candidates: {[(f'{x[0]}*2^{x[1]}', f'{y[0]}*2^{y[1]}') for x, y in hits]}  single: {[f'{x[0]}*2^{x[1]}' for x in one]}"
    print(f"k={K} j={J}: v3(a,b,c,d)=({va},{v3(b)},{v3(c)},{v3(d)}) precision={res} [{len(L)} values]{txt}", flush=True)
