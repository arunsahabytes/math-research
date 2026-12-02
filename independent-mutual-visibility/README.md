[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24615576.svg)](https://doi.org/10.5281/zenodo.24615576)

# Independent mutual-visibility sets: answers to two problems of Tian, Bujtás and Klavžar

Paper and verification code answering the open problems at the end of Tian, Bujtás and Klavžar, *Independent sets and mutual-visibility sets* ([arXiv:2602.23403](https://arxiv.org/abs/2602.23403)).

- **Problem 1 (solved):** every independent set of a connected graph G is an outer mutual-visibility set if and only if, for every pair at distance 3, the interval vertices at distance 2 from one end induce at least one edge. Checkable in polynomial time.
- **Problem 2 (answered: yes):** graphs in which every edge is the middle edge of a convex diamond and every two vertices at distance 2 lie in a common diamond exist; the icosahedron is one. Every such graph has minimum degree at least 5 and at least max{12, 2δ} vertices; the icosahedron is the unique one on 12 vertices. The Conway–Smith graph (63 vertices) and the Doro graph (65 vertices) are also in the class.
- **Problem 3 (partial answer):** for strong products G ⊠ H, a sharp visibility threshold, a projection lemma, and a full characterization when min{diam G, diam H} ≤ 4.
- **Complexity:** deciding whether every independent set is a mutual-visibility set is polynomial for diameter at most 5 and co-NP-complete for every fixed diameter d ≥ 6; hardness persists for G ⊠ P₇.

- Paper: [`independent_mv_open_problems.pdf`](independent_mv_open_problems.pdf) (LaTeX source alongside). Preprint on Zenodo: [doi:10.5281/zenodo.24615576](https://doi.org/10.5281/zenodo.24615576)
- Author: Arun Saha, independent researcher. ORCID: [0009-0005-2346-4371](https://orcid.org/0009-0005-2346-4371)

## Verification code

`code/verify_independent_mv_open_problems.py` (Python 3 standard library only) checks:
- Theorem 1 against exhaustive visibility checks on 1299 random connected graphs and P_k ⊠ K₂;
- the 2-SAT test for diameter 5 on 300 random diameter-5 graphs;
- the co-NP reduction H_d(F) for d = 6, 7 on satisfiable and unsatisfiable formulas;
- the icosahedron's uniqueness on 12 vertices and the Conway–Smith graph's membership;
- the strong-product results (threshold, small examples, and H₆(F) ⊠ P₇).

```
python verify_independent_mv_open_problems.py
```

Run from inside `code/`.

## License

Code: MIT (see the repository `LICENSE`). Paper: © the author; the arXiv version carries its own license.
