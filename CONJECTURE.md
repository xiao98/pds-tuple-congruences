# A conjectural 3-adic limit formula for A_k(3^j m)

Notation as in the README: Σ A_k(n) q^n = (f_6/(f_1 f_2 f_3))^k. This file records numerical
observations (28 November 2026).

**Update (same day).** The qualitative form of Conjecture A (3-adic convergence of A_k(3^j m),
uniformly in m, to t_k(m)/C_k with an explicit constant C_k) is proved in `limit.pdf`. That note has
not been refereed or checked by anyone else. The rate of convergence, Observation B and Observation C
remain unproved.

## Statement

For an even integer k ≥ 2 and m ≥ 1 put

    s_k(m) = Σ_{d | m, 3 ∤ d} d^(-k-1)      (a 3-adic integer; s_k(x) = 0 if x is not an integer).

**Conjecture A (k ≡ 2 mod 4).** Let

    t_k(m) = s_k(m) − (2^(-k) + 2) s_k(m/2) + 2^(1-k) s_k(m/4),

that is, t_k = (1 − 2^(-k) V)(1 − 2V) s_k, where (V g)(m) = g(m/2). Then for every m ≥ 1

    A_k(3^j m) − A_k(3^j) · t_k(m)  →  0   3-adically as j → ∞,

and the convergence is linear in j: the difference is divisible by 3^(j − c_k) for a constant c_k.
For k = 2 the observed exact statement is

    4 A_2(3^j m) ≡ A_2(3^j) (4 s(m) − 9 s(m/2) + 2 s(m/4))   (mod 3^(2⌊j/2⌋+2)),   j ≥ 1,  s = s_2.

**Observation B (k ≡ 0 mod 4).** The same kind of convergence holds with a two-term limit
α_k s_k(m) + β_k s_k(m/2). For k = 4 and k = 8 one finds β_k/α_k = 1/4 to the available precision;
for k = 12, 16, 20 the ratio is a different 3-adic number that I could not identify.

**Observation C (odd k).** No convergence of A_k(3^j m) as j → ∞ is observed for odd k ≤ 11.

In words: for k ≡ 2 (mod 4) the sequences m ↦ A_k(3^j m) converge 3-adically to a multiple of the
coefficients of a 3-adic Eisenstein series of weight −k, with an explicit Euler factor at 2.

## Evidence

Coefficients computed modulo 3^16 up to q^120000. The table gives the largest e such that
A_k(3^j m) t_k(1) ≡ A_k(3^j) t_k(m) (mod 3^e) for all m ≤ 120000/3^j (no fitted parameters;
t_k as in Conjecture A, and t_k(m) = s_k(m) + s_k(m/2)/4 for k = 4, 8).

| j | number of m | k=2 | k=6 | k=10 | k=14 | k=18 | k=22 | k=4 | k=8 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 40000 | 2 | 0 | 0 | 0 | 0 | 0 | 2 | 3 |
| 2 | 13333 | 4 | 1 | 1 | 3 | 0 | 0 | 3 | 4 |
| 3 | 4444 | 4 | 2 | 2 | 5 | 1 | 1 | 4 | 5 |
| 4 | 1481 | 6 | 3 | 3 | 5 | 2 | 2 | 5 | 6 |
| 5 | 493 | 6 | 4 | 4 | 7 | 3 | 3 | 6 | 7 |
| 6 | 164 | 8 | 5 | 5 | 7 | 4 | 4 | 7 | 8 |
| 7 | 54 | 8 | 6 | 6 | 9 | 5 | 5 | 8 | 9 |

(For k = 4, 8 the value A_k(3^j) is divisible by 3 exactly once, so the content of the congruence
is one power of 3 less than the entry.)

The Euler factor was found, not assumed: fitting a s(m) + b s(m/2) + c s(m/4) + d χ_{-4}(m) s(m)
to the data for k = 2, 6, 10 gives d → 0 and (b/a, c/a) equal to the coefficients of
(1 − xV)(1 − yV) for exactly one pair (x, y) among ±2^i, |i| ≤ 16, namely (2^(-k), 2). The cases
k = 14, 18, 22 were then checked against the resulting formula.

## Context

Convergence of U_p-iterates to Eisenstein series is expected from the theory of p-adic modular forms
(Serre; Hida), and internal congruences modulo powers of 3 for related functions have been proved by
modular equations (e.g. Chern–Tang, arXiv:2309.06689). I am not aware of a statement of this explicit
limit for partitions with designated summands; Theorem 3.9 of Yaqubi–Mirzavaziri (arXiv:2611.05623)
describes the situation modulo 3.

## Files

- `savek.py`: computes F^k modulo 3^16.
- `limit_fixed.py`: the check behind the table (`limit_fixed_output.txt`, `limit_fixed_output2.txt`).
- `limitk.py`: the fits used to find the Euler factor (`limitk_16_20.txt` for k = 16, 20).
- `u3.py`: 3-adic distance between A_k(3^(j+1) m) and A_k(3^j m) (`u3.log`).
- `explore.py`, `ktable.py`: surveys of 3-adic valuations on arithmetic progressions.

Hao XIAO, 2026-11-28. Produced with AI assistance (Claude).
