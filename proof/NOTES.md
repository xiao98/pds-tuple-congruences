# Proof outline for Conjecture A (qualitative form) — working notes

Status 2026-11-28: complete outline; every identity used has been checked by exact computation
(`step1.py` … `step4.py`), and the induction in §2 is written out. Not yet written up as a paper,
not checked by anyone else.

**Target.** Let k ≡ 2 (mod 4), s_k(m) = Σ_{d|m, 3∤d} d^(−k−1), t_k = (1 − 2^(−k)V)(1 − 2V)s_k. Then for all m ≥ 1

    lim_{j→∞} A_k(3^j m) = t_k(m) / C_k      (3-adic limit),

where C_k = lim_a (1 − 3^(w_a − 1)) (2^(w_a) − 1) (−B_(w_a) / (2 w_a)),  w_a = −k + 4·3^a
(a 3-adic zeta value; in particular lim_j A_k(3^j) = 1/C_k). The convergence is linear in j.

## 1. Reduction

x = q f_1^3 f_6^9/(f_2^3 f_3^9), p = 1/(1 − 8x), φ(−q) = f_1^2/f_2, W_k = φ(−q^3)^(−2k), U = U_3, κ = k/2.

- (φ(−q^3)/φ(−q))^4 = p.                                   [modular function identity on Γ_0(6)]
- U(F^k) = W_k h_1, h_1 = Q_k(x)/((1+x)(1−8x))^k, deg Q_k ≤ 4k/3 (from Prop. 2.4 of
  Yaqubi–Mirzavaziri). Since 1/(1+x) = −8p/(1−9p) and x = (p−1)/(8p): h_1 ∈ p·Q[p]·(1−9p)^(−k).
- U(W_k h) = φ(−q)^(−2k) U(h) = W_k p^κ U(h).  So U^j(F^k) = W_k T^(j−1) h_1 with T(h) = p^κ U(h).

## 2. The operator U on Z[p]

p((τ+i)/3), i = 0,1,2, are the roots of u^3 − e_1u^2 + e_2u − e_3, with
e_1 = 81p^3 − 108p^2 + 30p, e_2 = −9p^2 + 12p, e_3 = p. Hence, with U_n = U(p^n), U_0 = 1,

    U_n = e_1 U_(n−1) − e_2 U_(n−2) + e_3 U_(n−3)      (n ≥ 3).

Write U_n = Σ c(m,n) p^m. By induction on n (base n = 0, 1, 2 by inspection):

- c(m,n) ∈ Z, and c(m,n) = 0 unless ⌈n/3⌉ ≤ m ≤ 3n;
- U_n ≡ p^⌈n/3⌉ (mod 3)                 [since U_n ≡ p U_(n−3)];
- v_3(c(m,n)) ≥ θ(m,n) := ⌊(3m − n − 1)/2⌋.
  Induction step: the six terms 81c(m−3,n−1), 108c(m−2,n−1), 30c(m−1,n−1), 9c(m−2,n−2),
  12c(m−1,n−2), c(m−1,n−3) have valuations ≥ 4+θ(m−3,n−1), 3+θ(m−2,n−1), 1+θ(m−1,n−1),
  2+θ(m−2,n−2), 1+θ(m−1,n−2), θ(m−1,n−3), and each of these is ≥ θ(m,n).

## 3. The unit part of T

A = Z_3⟨p⟩ (series Σ b_n p^n, b_n → 0). Because p − 1 = 8q + …, the q-expansion map identifies
Z_3[[p−1]] with Z_3[[q]], and h ∈ 3^N A iff the q-expansion of h is ≡ 0 (mod 3^N).

T acts on A, and modulo 3 it sends p^n to p^φ(n), φ(n) = ⌈n/3⌉ + κ. With g(n) = n − ⌈n/3⌉:
g is non-decreasing, g(3i) = g(3i+1) = 2i, g(3i+2) = 2i+1. So for κ odd, φ has the unique fixed
point n_0 = (3κ+1)/2, φ(n) < n for n > n_0, φ(n) > n for n < n_0, and every orbit reaches n_0.
(For κ even there are two fixed points.)

By §2, modulo 3^N the polynomials of degree ≤ d form a T-stable finite module once
d ≥ (3κ + 2N + 3)/2, and T^r h lands in it for r large. Fitting decomposition there, and passage
to the limit over N, give: A = Z_3 v ⊕ A', T v = λ v with λ a unit, T topologically nilpotent on
A', at a linear rate on overconvergent elements such as h_1.

## 4. The fixed vector is an Eisenstein series

For even w ≥ 4, w ≡ 2 (mod 4), let G_w = −B_w/(2w) + Σ σ_(w−1)(n) q^n and
𝔈_w = G_w(τ) − (2^w + 2) G_w(2τ) + 2^(w+1) G_w(4τ). Then 𝔈_w|W_4 is supported on odd exponents,
so 𝔈_w/φ(−q)^(2w) is invariant under Γ_0(2) (e.g. 𝔈_6/φ(−q)^12 = −(16z+1)/8, z = q f_2^24/f_1^24);
in fact (a, b, c) = (1, −(2^w+2), 2^(w+1)) is the only combination aG_w(τ)+bG_w(2τ)+cG_w(4τ) with
this property. Put 𝔈*_w(τ) = 𝔈_w(τ) − 3^(w−1) 𝔈_w(3τ) and b(q) = f_1^3/f_3 ≡ 1 (mod 3).

For w = w_a = −k + 4·3^a (a ≥ 1, so 12 | w + k):

    H_a := 𝔈*_w · φ(−q^3)^(2k) / b^(w+k)

is a modular function on Γ_0(6) with poles only at the cusps 0 and 1/2 (p = ∞, 1/9), hence
H_a ∈ Q[p, (1−9p)^(−1)] ⊂ A ⊗ Q.   [checked for (k,w) = (2,10), (6,6); note b^n needs 3 | n]
As a → ∞ the q-expansions of W_k H_a = 𝔈*_w / b^(w+k) converge uniformly to
E_k := C_k + Σ t_k(m) q^m (σ*_(w−1)(m) and 2^w converge uniformly in m; the constant terms converge
by Serre / Kubota–Leopoldt, weight −k ≠ 0). So H_a → H_∞ in A ⊗ Q with W_k H_∞ = E_k. Since
t_k(3m) = t_k(m), U E_k = E_k, i.e. T H_∞ = H_∞ ≠ 0. By §3, H_∞ spans the unit part and λ = 1.

## 5. Conclusion

T^(j−1) h_1 → c H_∞, so U^j F^k → c E_k coefficientwise; the constant term is 1 for all j, so
c C_k = 1. Numerical confirmation of this last prediction (`step4` check): C_k · A_k(3^j) ≡ 1
modulo 3^6 for k = 2, 6, 10, 14, with C_k computed from Bernoulli numbers at a = 5.

For k ≡ 0 (mod 4) the same argument gives a rank-2 unit part spanned by the 3-adic Eisenstein
series G*_(−k)(τ) and G*_(−k)(2τ), which is Observation B.

## To do

- Write up; make the pole-order bookkeeping behind "identity of modular functions checked to
  O(q^N)" explicit for each identity (valence formula).
- Explicit rate (the data suggest 3^(j−c_k)).
