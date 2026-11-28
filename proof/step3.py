"""Modular equation for p = 1/(1-8x) under tau -> (tau+i)/3 and the matrix of U_3 on powers of p.
Power sums S_n = 3 U_3(p^n).  Newton: e1 = S1, e2 = (e1 S1 - S2)/2, e3 = (e2 S1 - e1 S2 + S3)/3,
then S_n = e1 S_{n-1} - e2 S_{n-2} + e3 S_{n-3}."""
import sympy as sp
P = sp.symbols('p')
U = {1: 27*P**3 - 36*P**2 + 10*P,
     2: 2187*P**6 - 5832*P**5 + 5508*P**4 - 2160*P**3 + 306*P**2 - 8*P,
     3: 177147*P**9 - 708588*P**8 + 1141614*P**7 - 944784*P**6 + 423549*P**5 - 99144*P**4 + 10566*P**3 - 360*P**2 + P}
S = {n: sp.expand(3 * U[n]) for n in U}
e1 = S[1]; e2 = sp.expand((e1 * S[1] - S[2]) / 2); e3 = sp.expand((e2 * S[1] - e1 * S[2] + S[3]) / 3)
print("e1 =", sp.factor(e1)); print("e2 =", sp.factor(e2)); print("e3 =", sp.factor(e3))
for n in range(4, 41): S[n] = sp.expand(e1 * S[n - 1] - e2 * S[n - 2] + e3 * S[n - 3])
# check against the directly computed U3(p^4), U3(p^6) leading/trailing coefficients
U4 = sp.Poly(sp.expand(S[4] / 3), P); print("U3(p^4) low terms:", U4.all_coeffs()[::-1][:5], " U3(p^6) coefficient of p^2:", sp.Poly(S[6] / 3, P).coeff_monomial(P**2))
def v3(a):
    a = sp.Rational(a)
    if a == 0: return None
    n, d = a.p, a.q; v = 0
    while n % 3 == 0: n //= 3; v += 1
    while d % 3 == 0: d //= 3; v -= 1
    return v
C = {}
for n in range(1, 41):
    pl = sp.Poly(sp.expand(S[n] / 3), P)
    for (m,), c in pl.terms(): C[(m, n)] = c
# reduction mod 3:  U3(p^n) = p^ceil(n/3)  (mod 3)?
ok = all(all((c - (1 if m == -(-n // 3) else 0)) % 3 == 0 for (m, nn), c in C.items() if nn == n) for n in range(1, 41))
print("U3(p^n) = p^ceil(n/3) mod 3 for n <= 40:", ok)
# best linear lower bound  v3(c_{m,n}) >= floor((a*m - n + b)/d) ?  print minimal v3 by (3m - n)
best = {}
for (m, n), c in C.items():
    k = 3 * m - n; v = v3(c)
    if v is not None: best[k] = min(best.get(k, 99), v)
print("min v3(c_{m,n}) as a function of 3m-n:", [(k, best[k]) for k in sorted(best)][:40])
