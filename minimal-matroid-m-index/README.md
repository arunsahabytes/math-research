[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24856615.svg)](https://doi.org/10.5281/zenodo.24856615)

# The magic-positivity index of minimal matroid base polytopes

Paper and verification code answering **Question 5.5 of Masato Konoike**, *On the magic positivity of Ehrhart polynomials of dilated polytopes* ([arXiv:2504.21395](https://arxiv.org/abs/2504.21395)), restated as an open problem by Chen, Crigler, Ding, Paquin and Schennach ([arXiv:2610.32050](https://arxiv.org/abs/2610.32050)):

> For 1 ≤ k ≤ ⌊n/2⌋, do we have m-index(B(T<sub>k,n</sub>)) = n − k?

Here T<sub>k,n</sub> is the minimal matroid of rank k on n elements, B(T<sub>k,n</sub>) its base polytope with Ehrhart polynomial D<sub>k,n</sub>(x), and the m-index is the smallest integer σ for which D<sub>k,n</sub>(σx) is *magic positive* (nonnegative coefficients in the basis x<sup>i</sup>(x+1)<sup>d−i</sup>).

**Answer: yes.** For every n ≥ 2, every 1 ≤ k ≤ n − 1 and every real σ > 0, D<sub>k,n</sub>(σx) is magic positive if and only if σ ≥ max(k, n − k). So m-index(B(T<sub>k,n</sub>)) = max(k, n − k). This answers Konoike's question for all k ≤ n/2, and for k > n/2 it shows the index is k (so the range in the question is sharp, extending the n ≤ 20 computation of Chen et al. to all n).

**How:** the roots of D<sub>k,n</sub> are −1, −2, …, −(n−k) together with k − 1 roots strictly between consecutive integers in (−k, −1). The second part follows from the exact value S<sub>k,n</sub>(−r) = (−1)<sup>r−1</sup>·C(n−k−1, r−1) (Chu–Vandermonde). A real-rooted polynomial with roots in [−σ, 0] is magic positive after dilating by σ, and a root below −σ rules it out; both facts are elementary. The proof is about one page.

- Paper: [`minimal_matroid_m_index.pdf`](minimal_matroid_m_index.pdf) (LaTeX source alongside), 4 pages. Preprint on Zenodo: [doi:10.5281/zenodo.24856615](https://doi.org/10.5281/zenodo.24856615)
- Author: Arun Saha, independent researcher. ORCID: [0009-0005-2346-4371](https://orcid.org/0009-0005-2346-4371)

## Verification code

`code/verify_minimal_matroid_m_index.py` (needs `numpy` and `sympy`):
- duality D<sub>k,n</sub> = D<sub>n−k,n</sub> and Ferroni's h*-formula for n ≤ 12;
- the sign identity for S<sub>k,n</sub>(−r), n ≤ 25;
- root interlacing of S<sub>k,n</sub> for n ≤ 20;
- exact magic coefficients confirming m-index = max(k, n − k) for all 435 pairs with n ≤ 30.

`code/exhaustive_check.py` (Python 3 standard library only, exact fractions), written independently:
- rebuilds T<sub>k,n</sub> as a graphic matroid (a (k+1)-cycle with one edge replaced by n − k parallel edges), counts the lattice points of tB(T<sub>k,n</sub>) straight from the rank inequalities, and confirms Ferroni's formula for D<sub>k,n</sub> for all n ≤ 6 and t = 0..n;
- confirms m-index = max(k, n − k) for all 780 pairs with n ≤ 40 (all magic coefficients ≥ 0 at σ, some < 0 at σ − 1);
- checks the sign identity for all k ≤ n/2, n ≤ 40.

```
python verify_minimal_matroid_m_index.py
python exhaustive_check.py 40 6
```

Run from inside `code/`. The second takes about half a minute.

## License

Code: MIT (see the repository `LICENSE`). Paper: © the author; the arXiv version carries its own license.
