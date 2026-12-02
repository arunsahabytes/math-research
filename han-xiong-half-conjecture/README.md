[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24636345.svg)](https://doi.org/10.5281/zenodo.24636345)

# Proof of the Han–Xiong 1/2-conjecture for fractional Gaussian binomial coefficients

Paper and verification code proving the **1/2-Conjecture** of Guo-Niu Han and Huan Xiong ([arXiv:2606.01919](https://arxiv.org/abs/2606.01919), Conjecture 2.2).

**The conjecture.** For a positive rational r, extend the Gaussian binomial coefficient to [r+k choose k]_q = (q^{r+1};q)_k / (q;q)_k and keep only the terms with integer exponents (the *integer trace* T_{r,k}(q)). Han and Xiong conjectured that r = 1/2 gives the coefficientwise largest trace: T_{1/2,k}(q) ≥ T_{r,k}(q) for every positive rational r and every k ≥ 1.

**What was known.** Han and Xiong proved it for k ≤ 3, integer r and half-integer r. Ono ([arXiv:2608.00323](https://arxiv.org/abs/2608.00323)) settled r ≥ 1/2, reduced the rest to the unit fractions r = 1/(2m), and checked k ≤ 200 by computer. Andrews and El Bachraoui (Ramanujan J. 71, 2026) proved the range k ≤ 6m + 2. The all-k case was open, already for r = 1/4.

**What this paper does.** It proves the remaining inequality T_{1/2,k}(q) ≥ T_{1/(2m),k}(q) for every m ≥ 2 and every k ≥ 1. With Ono's reduction, this proves the full conjecture for every positive rational r and every k.

**How.** Each negative term is paired with its two neighbouring 1/2-trace terms using half weights. A short proof of q-binomial monotonicity splits the problem into three regimes. In the largest regime, k drops out completely; the remaining series is handled by elementary partition bounds, exact rational Bernstein certificates for s ≥ 350, and an exact integer check for the finitely many even s ≤ 348.

- Paper: [`han_xiong_half_conjecture.pdf`](han_xiong_half_conjecture.pdf) (LaTeX source alongside), 7 pages. Preprint on Zenodo: [doi:10.5281/zenodo.24636345](https://doi.org/10.5281/zenodo.24636345)
- Author: Arun Saha, independent researcher. ORCID: [0009-0005-2346-4371](https://orcid.org/0009-0005-2346-4371)

## Verification code

Two scripts, written separately, in `code/`:

- `verify_han_xiong_half_conjecture.py` (Python 3 standard library, under 2 seconds): every finite step the proof relies on. That covers the partition-bound base cases, the 21 Regime 2 pairs, the 56 exact rational Bernstein coefficients, all 171 even s in [8, 348] up to the analytic cutoff, s = 4 and s = 6, and a direct check of the inequality for k ≤ 30.
- `independent_check.py` (Python 3 + sympy, a few minutes). It shares no code with the first script.
  - It recomputes the integer traces from their definition and confirms they match the formulas used in the paper.
  - It tests the local inequalities (3), (4) and (5) directly as power series.
  - It checks the main inequality for m = 2, 3, 4 and k ≤ 60.
  - It proves the bounds on g_m for all m through its exact quasi-polynomial.
  - It confirms the analytic thresholds for s = 4 and s = 6 fall inside the exactly checked ranges.

```
cd code
python verify_han_xiong_half_conjecture.py
python independent_check.py
```

## License

Code: MIT (see the repository `LICENSE`). Paper: © the author; the arXiv version carries its own license.
