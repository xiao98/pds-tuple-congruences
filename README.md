# Proof of Conjectures 6.3 and 6.4 of Yaqubi–Mirzavaziri (arXiv:2611.05623v1)

Let f_m = ∏_{j≥1}(1 − q^{mj}) and Σ A_k(n) q^n = (f_6 / (f_1 f_2 f_3))^k.

**Theorem.** For all n ≥ 0:

1. A_6(12n+10) ≡ 0 (mod 3^5), and 3^5 is the exact power of 3 dividing all of them
   (Conjecture 6.3);
2. A_3(12n+7) ≡ A_3(12n+11) ≡ 0 (mod 3^4) (Conjecture 6.4(a));
3. A_4(6n+5) ≡ 0 (mod 3^3) and A_7(12n+11) ≡ 0 (mod 3^3) (Conjecture 6.4(b));
4. A_8(18n+15) ≡ 0 (mod 3^5) (Conjecture 6.4(c)).

Status: computer-assisted (Radu's algorithm). Not formalised, not refereed.

Write-up: `note.pdf`, archived at Zenodo, DOI [10.5281/zenodo.24621558](https://doi.org/10.5281/zenodo.24621558).

See also `limit.pdf`: a 3-adic limit formula for A_k(3^j m), k = 2 (mod 4) — the limit is an explicit
3-adic Eisenstein series of weight -k. Proof in `limit.tex` (not refereed), checks in `proof/`,
numerical data and open points in `CONJECTURE.md`. Archived at Zenodo, DOI
[10.5281/zenodo.24624115](https://doi.org/10.5281/zenodo.24624115).

## Method

Radu's lemma (Radu, Ramanujan J. 20 (2009), Lemma 4.5; Radu–Sellers, IJNT 7 (2011),
Lemma 2.4), in the form restated in arXiv:2110.14159 §2 and arXiv:1709.02584 §2: for
c_r(n) = [q^n] ∏_{δ|M} f_δ^{r_δ}, if (m, M, N, r, t) ∈ Δ*, r' ∈ R(N), and
p_{m,r}(γ_δ) + p*_{r'}(γ_δ) ≥ 0 for γ_δ = [[1,0],[δ,1]], δ | N (a complete set of double
coset representatives when N or N/2 is squarefree), then c_r(mn+t') ≡ 0 (mod u) for all
t' ∈ P_{m,r}(t) and 0 ≤ n ≤ ⌊ν⌋ implies the congruence for all n ≥ 0.

Here M = 6 and r = (r_1, r_2, r_3, r_6) = (−k, −k, −k, k). In every case P_{m,r}(t) = {t},
all six conditions of Δ* hold, and r' = (a, 0, …, 0) gives min(p + p*) = 0.

| congruence | N | r'_1 = a | ν | terms to check | checked |
|---|---|---|---|---|---|
| A_6(12n+10) mod 3^5 | 6 | 120 | 289/6 | n ≤ 48 | yes |
| A_3(12n+7) mod 3^4 | 12 | 60 | 611/12 | n ≤ 50 | yes |
| A_3(12n+11) mod 3^4 | 12 | 60 | 607/12 | n ≤ 50 | yes |
| A_4(6n+5) mod 3^3 | 6 | 40 | 27/2 | n ≤ 13 | yes |
| A_7(12n+11) mod 3^3 | 12 | 140 | 477/4 | n ≤ 119 | yes |
| A_8(18n+15) mod 3^5 | 6 | 240 | 607/6 | n ≤ 101 | yes |

Exactness in (1): A_6(22) is divisible by 3^5 but not by 3^6.

## Files

- `radu.py`: the conditions of Δ*, P_{m,r}(t), p, p*, ν in exact rational arithmetic. Running
  it reproduces six published worked examples (arXiv:2110.14159, 1709.02584, 2307.04687),
  including two with even m, which exercise condition 6.
- `prove.py`: finds N, r', ν for each congruence and checks the finite range in exact integer
  arithmetic. Output in `prove_output.txt`.
- `pds.py`: independent numerical check (different code path, numpy, arithmetic mod 3^9) of
  all six congruences for every index up to 30000, i.e. far beyond the bounds above
  (n ≤ 2499 for modulus 12, n ≤ 4999 for 6, n ≤ 1665 for 18). The minimal 3-adic valuation
  in each progression equals the conjectured exponent. Output in `pds_output.txt`.

To reproduce (Python 3, numpy for the last one):

    python radu.py          # six published examples, all should print OK
    python prove.py         # the six congruences
    python pds.py 30000     # independent numerical check

## What to double-check before relying on this

- The statement of the lemma was compared with the authors' version of Radu-Sellers (Lemma 2.4)
  and with Radu's PhD thesis (RISC, 2010); the journal version of Radu (2009) was not consulted.
  That the matrices [[1,0],[d,1]], d | N, represent all double cosets for N = 12 follows from
  Lemma 2.45 of the thesis, since gcd(d, N/d) <= 2 for every d | 12. See `note.pdf`.
- Conjectures 6.1 and 6.2 (2-adic, all k) are not addressed here.

Hao XIAO, 2026-11-27. Produced with AI assistance (Claude).
