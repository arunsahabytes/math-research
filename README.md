# Math research notes

Short notes answering open problems and conjectures from recent papers in combinatorics, graph theory and Ehrhart theory, each with a paper and verification code.

**Please read before relying on anything here.** These are unrefereed preprints. AI tools were used to explore arguments, draft the papers and write verification code. I checked every proof step and every computation myself, and I take responsibility for the content. If you find a mistake, please open an issue.

Arun Saha, independent researcher. ORCID [0009-0005-2346-4371](https://orcid.org/0009-0005-2346-4371) · arunsaha.work@gmail.com

## Results

| Result | Question it answers | Type | Preprint | Status |
|---|---|---|---|---|
| [The fractional general position number of square grids](grid-fractional-general-position/) | Chandran–Klavžar–Tuite, Conjecture 5.38 ([arXiv:2501.19385](https://arxiv.org/abs/2501.19385)) | Proof | [10.5281/zenodo.24612793](https://doi.org/10.5281/zenodo.24612793) | Independent proof; an earlier proof was posted on 26 Nov 2026 ([details](grid-fractional-general-position/README.md)) |
| [Sequential orderability of proper edge colourings](sequential-orderability/) | Gorzkowska–Kwaśny, Conjecture 10 ([arXiv:2609.11832](https://arxiv.org/abs/2609.11832)) | Proof | [10.5281/zenodo.24614879](https://doi.org/10.5281/zenodo.24614879) | Sent to the authors |
| [Semi-transitivity of generalized Mycielski graphs](mycielski-semi-transitive/) | Kitaev–Pyatkin, Conjecture 8 (*Discuss. Math. Graph Theory* 45(4), 2025) | Proof | [10.5281/zenodo.24615145](https://doi.org/10.5281/zenodo.24615145) | Sent to the authors |
| [Independent mutual-visibility sets](independent-mutual-visibility/) | Tian–Bujtás–Klavžar, Problems 1–3 ([arXiv:2602.23403](https://arxiv.org/abs/2602.23403)) | Problems 1–2 solved, 3 partial | [10.5281/zenodo.24615576](https://doi.org/10.5281/zenodo.24615576) | Preprint |
| [The Han–Xiong 1/2-conjecture](han-xiong-half-conjecture/) | Han–Xiong, Conjecture 2.2 ([arXiv:2606.01919](https://arxiv.org/abs/2606.01919)) | Proof | [10.5281/zenodo.24636345](https://doi.org/10.5281/zenodo.24636345) | Sent to the authors |
| [A sharp σ<sub>k+1</sub> condition for spanning trees with bounded adjacent degree sum](spanning-tree-adjacent-degree-sum/) | Ha, Problem 4.1 ([arXiv:2611.01020](https://arxiv.org/abs/2611.01020)) | Proof (sharp) | [10.5281/zenodo.24849707](https://doi.org/10.5281/zenodo.24849707) | Preprint |
| [The magic-positivity index of minimal matroid base polytopes](minimal-matroid-m-index/) | Konoike, Question 5.5 ([arXiv:2504.21395](https://arxiv.org/abs/2504.21395)); open problem of Chen et al. ([arXiv:2610.32050](https://arxiv.org/abs/2610.32050)) | Proof (exact value, all n, k) | [10.5281/zenodo.24856615](https://doi.org/10.5281/zenodo.24856615) | Preprint |

"Sent to the authors" means I emailed the paper to the authors of the original question; it does not mean they have confirmed it. This column is updated when someone replies.

## Layout

Each folder has the paper (PDF and LaTeX source), a README explaining the result, and a `code/` folder with the verification scripts and how to run them.

Some results also have an older standalone repository; those are archived and point here.

## License

Code: MIT (see `LICENSE`). Papers: © the author; arXiv versions carry their own license.
