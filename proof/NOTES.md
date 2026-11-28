# Towards a proof of Conjecture A — working notes (not a proof)

Status 2026-11-28: the structure below is verified by exact power-series computation
(`step1.py`, `step2.py`, `step3.py`); the general statements marked (to prove) are not proved.

## 1. Reduction to an operator on rational functions

Let x = q f_1^3 f_6^9 / (f_2^3 f_3^9) (a Hauptmodul of Γ_0(6)), p = 1/(1 − 8x),
W_k = (f_6^2 / f_3^4)^k = φ(−q^3)^(−2k), and U = U_3.

- (f_2^2 f_3^4 / (f_1^4 f_6^2))^2 = 1/(1 − 8x) = p.            [checked]
- U(F^k) = W_k · N_k(x) / ((1 + x)(1 − 8x))^k with N_k a polynomial (k ≤ 4 checked; follows in
  general from Proposition 2.1 of Yaqubi–Mirzavaziri).
- Since W_k is a series in q^3, U(W_k h) = φ(−q)^(−2k) U(h) = W_k · p^(k/2) U(h) for even k.

Hence, for even k, U^j(F^k) = W_k · h_j with h_1 as above and h_(j+1) = T h_j, where

    T(h) = p^(k/2) · U(h).

## 2. The modular equation

The three functions p((τ + i)/3), i = 0, 1, 2, are the roots of

    u^3 − e_1 u^2 + e_2 u − e_3 = 0,
    e_1 = 3p(27p^2 − 36p + 10),   e_2 = −3p(3p − 4),   e_3 = p.

[derived from U(p), U(p^2), U(p^3) by Newton's identities; U(p^4), U(p^6) checked against it]
So S_n = 3U(p^n) satisfies S_n = e_1 S_(n−1) − e_2 S_(n−2) + e_3 S_(n−3), and U(p^n) is a polynomial
in p with terms p^m, ⌈n/3⌉ ≤ m ≤ 3n. Write U(p^n) = Σ_m c(m, n) p^m.

Observed for n ≤ 40 (to prove, by induction on the recurrence):

- U(p^n) ≡ p^⌈n/3⌉ (mod 3);
- v_3(c(m, n)) ≥ ⌊(3m − n − 1)/2⌋.

Also 1/(1 + x) = −8p/(1 − 9p), so h_1 is a power series in p whose coefficients tend to 0 3-adically.

## 3. Why k ≡ 2 (mod 4) is rigid

Modulo 3, T sends p^n to p^φ(n), φ(n) = ⌈n/3⌉ + k/2. The equation φ(n) = n, i.e. n − ⌈n/3⌉ = k/2,
has exactly one solution when k/2 is odd and exactly two when k/2 is even. So the part of T with
unit eigenvalues has rank 1 for k ≡ 2 (mod 4) and rank 2 for k ≡ 0 (mod 4). This matches
Conjecture A (a fixed limit shape) and Observation B (a two-parameter limit).

## 4. Plan

1. Prove the two valuation statements in §2 from the recurrence.
2. Deduce: on the Banach space of series Σ a_m p^m with v_3(a_m) ≥ c·m − const, T is compact, and
   for k ≡ 2 (mod 4) it has a unique unit eigenvalue λ, with T^j h − λ^j π(h) e → 0 linearly in j.
3. λ = 1 because U preserves the constant term A_k(0) = 1.
4. Identify the limit G = W_k e. Hecke operators T_ℓ (ℓ ≥ 5 prime) commute with U; by rank 1,
   G is an eigenform, and the constant term gives the eigenvalue 1 + ℓ^(−k−1). This yields
   a(m n) = a(m) s_k(n) for gcd(n, 6) = 1 and a(3m) = a(m). The 2-part (the factor
   (1 − 2^(−k)V)(1 − 2V)) still needs an argument.

## 5. Interpretation

F ≡ φ(−q)^(−2) (mod 3) (Proposition 3.5 of Yaqubi–Mirzavaziri), and for weight w = 2 the factor
(1 − 2^w V)(1 − 2V) applied to σ_1 gives (−1)^(m+1) r_4(m)/8. So the conjectural limit is the
3-adic continuation to weight w = −k of the Eisenstein part of φ(−q)^(2w), with the Euler factor
at 3 removed: informally, "A_k(3^j m) converges to the singular series for sums of −2k squares".
