[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24615145.svg)](https://doi.org/10.5281/zenodo.24615145)

# A short proof of the Kitaev–Pyatkin conjecture on semi-transitivity of generalized Mycielski graphs

Paper and verification code for a proof of **Conjecture 8 of Kitaev and Pyatkin** (*Discuss. Math. Graph Theory* 45(4), 2025, 1157–1162):

> For every t ≥ 2, the generalized Mycielski graph μ_t(G) is semi-transitive if and only if G is bipartite.

Kitaev and Pyatkin proved the case t = 1 (Hameed's conjecture). This paper proves it for every t ≥ 1 with an elementary parity argument: in a semi-transitive orientation, every induced C₄ or diamond K₄ − e satisfies a sign identity across its non-edge, and this identity telescopes through the t layers of μ_t(C_{2k+1}) to the contradiction +1 = −1.

- Paper: [`generalized_mycielski_semi_transitive_proof.pdf`](generalized_mycielski_semi_transitive_proof.pdf) (LaTeX source alongside). Preprint on Zenodo: [doi:10.5281/zenodo.24615145](https://doi.org/10.5281/zenodo.24615145)
- Author: Arun Saha, independent researcher. ORCID: [0009-0005-2346-4371](https://orcid.org/0009-0005-2346-4371)

## Verification code

`code/verify_generalized_mycielski_semi_transitive.py`:
- checks the parity lemma on every orientation of C₄ and K₄ − e;
- checks the telescoping C₄/diamond structure for odd cycles C₃..C₉ and t = 1..5;
- confirms by exact search that μ_t(C₃) (t ≤ 4), μ_t(C₅) (t ≤ 3) and μ₁(C₇) have no semi-transitive orientation;
- verifies explicit semi-transitive orientations of μ_t(G) for bipartite G (P₄, C₄, C₆, K₂,₃, K₃,₃; t = 1, 2, 3).

```
python verify_generalized_mycielski_semi_transitive.py
```

Run from inside `code/`. Needs only the Python 3 standard library.

## License

Code: MIT (see the repository `LICENSE`). Paper: © the author; the arXiv version carries its own license.
