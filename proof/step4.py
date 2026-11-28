"""Tests of the Eisenstein side of the argument.
(1) For w = 2 mod 4, w >= 6:  EE_w = c_w + sum [(1-2^w V)(1-2V) sigma_{w-1}](m) q^m,  c_w = (1-2^w)*B_w/(2w),
    EE*_w(q) = EE_w(q) - 3^(w-1) EE_w(q^3).  Claim: H = EE*_w * phi(-q^3)^(2k) / b^(w+k), b = f1^3/f3,
    is a polynomial in p and 1/(1-9p)  (k = 2 mod 4, w + k = 0 mod 4).
(2) Prediction: lim_j A_k(3^j) = 1/C_k, C_k = lim_a c*_{w_a}, c*_w = (1-3^(w-1)) c_w, w_a = -k + 4*3^a."""
from ser import *
from sympy import bernoulli, Rational, divisors
Pp = sp.symbols('p')
def EE_star(w, L):
    cw = (1 - 2 ** w) * bernoulli(w) / (2 * w)        # constant term of G_w - (2^w+2) G_w(2.) + 2^(w+1) G_w(4.), G_w = -B_w/2w + ...
    sig = lambda m: sum(d ** (w - 1) for d in divisors(m))
    t = lambda m: sig(m) - ((2 ** w + 2) * sig(m // 2) if m % 2 == 0 else 0) + (2 ** (w + 1) * sig(m // 4) if m % 4 == 0 else 0)
    E = [Rational(-1) * cw * 0 + (-(1 - 2 ** w) * 0)] * L
    E = [Rational(0)] * L; E[0] = -bernoulli(w) / (2 * w) * (1 - (2 ** w + 2) + 2 ** (w + 1))
    for m in range(1, L): E[m] = Rational(t(m))
    Es = [E[m] - (3 ** (w - 1) * E[m // 3] if m % 3 == 0 else 0) for m in range(L)]
    return Es
L = 60
for (k, w) in ((2, 6), (2, 10), (6, 6)):
    Es = EE_star(w, L)
    num = eta({3: 4 * k, 6: -2 * k})[:L]                      # phi(-q^3)^(2k) = (f3^2/f6)^(2k)
    den = inv(eta({1: 3 * (w + k), 3: -(w + k)}))[:L]         # b^-(w+k)
    g = [sum(Es[i] * num[n - i] for i in range(n + 1)) for n in range(L)]
    H = [sum(g[i] * den[n - i] for i in range(n + 1)) for n in range(L)]
    R = ratx(H, 3 * (w + k) // 2 + 2, 3 * (w + k) // 2 + 2, L)
    Rp = sp.factor(sp.cancel(R.subs(X, (Pp - 1) / (8 * Pp))))
    print(f"k={k} w={w}: H in p has denominator", sp.factor(sp.denom(Rp)), " numerator degree", sp.degree(sp.numer(Rp), Pp))
# (2) constant term prediction
def v3(r):
    r = Rational(r); n, d, v = r.p, r.q, 0
    while n % 3 == 0: n //= 3; v += 1
    while d % 3 == 0: d //= 3; v -= 1
    return v
for k, A in ((2, {5: 18178, 6: 2140, 7: 15262}),):
    for a in (2, 3, 4):
        w = -k + 4 * 3 ** a
        c = (1 - 3 ** (w - 1)) * (-bernoulli(w) / (2 * w)) * (1 - (2 ** w + 2) + 2 ** (w + 1))
        M = 3 ** 8; vc = v3(c); cc = c / Rational(3) ** vc
        print(f"k={k} a={a} w={w}: v3(C)={vc};  C*A_k(3^j) mod 3^8 for j=5,6,7:", [(cc.p * pow(cc.q, -1, M) * A[j]) % M for j in (5, 6, 7)], "(expect 3^(-v3) -> i.e. C*A = 1 when v3(C)=0)")
