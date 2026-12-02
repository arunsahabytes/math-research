[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24612793.svg)](https://doi.org/10.5281/zenodo.24612793)

# The fractional general position number of square grids

Paper and verification code for a proof that, for every n ≥ 3,

- even n: gp_f(P_n □ P_n) = max over 0 ≤ t ≤ n/2 of (n² − 2t(t+1)) / (n − t − ½)
- odd n: gp_f(P_n □ P_n) = max over 0 ≤ t ≤ (n−1)/2 of (n² + 1 − 2t²) / (n − t)

This settles Conjecture 5.38 of Chandran, Klavžar and Tuite, *The general position problem: a survey* ([arXiv:2501.19385](https://arxiv.org/abs/2501.19385)). The conjecture says the lower bounds of Fitzpatrick, Janssen and Nowakowski (*Australas. J. Combin.* 34, 2006) are exact.

> **Note on priority.** A proof of this conjecture was posted earlier, on 26 November 2026, in the public repository [1337isnot1337/solved-conjectures](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/fractional-general-position-square-grids). The work here was done independently and is offered as an independent proof; no priority is claimed.

- Paper: [`proof_fractional_gp_square_grid.pdf`](proof_fractional_gp_square_grid.pdf) (LaTeX source alongside). Preprint on Zenodo: [doi:10.5281/zenodo.24612793](https://doi.org/10.5281/zenodo.24612793)
- Author: Arun Saha, independent researcher. ORCID: [0009-0005-2346-4371](https://orcid.org/0009-0005-2346-4371)

## Verification code

| Script | What it checks | Needs |
|---|---|---|
| `code/verify_fractional_gp_grid.py` | Builds the paper's flow in exact rational arithmetic for n = 3..40 and checks nonnegativity, conservation and coverage. Checks that the known lower-bound labelling meets it (n ≤ 25). Floating-point check for n = 41..200. | Python 3 standard library |
| `code/independent_check.py` | (A) Solves the linear program for ρ_f directly as two simultaneous flows, without using the construction (n = 3..30, 36, 40). (B) Builds the lower-bound labellings and checks them exactly. (C) Re-checks the paper's flow exactly for n = 3..80, rotating the edge flow and checking coverage. | numpy, scipy (for part A) |

```
python verify_fractional_gp_grid.py
pip install -r requirements.txt
python independent_check.py .
```

Run both from inside `code/`. Typical run time: under 2 s for the first, about 1 minute for the second.

## License

Code: MIT (see the repository `LICENSE`). Paper: © the author; the arXiv version carries its own license.
