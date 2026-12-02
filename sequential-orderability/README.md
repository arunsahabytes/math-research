[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24614879.svg)](https://doi.org/10.5281/zenodo.24614879)

# A constructive proof of the sequential orderability conjecture for proper edge colourings

Paper and verification code for a proof of **Conjecture 10 of Gorzkowska and Kwaśny**, *Distinguishing adjacent vertices by ordering edges* ([arXiv:2609.11832](https://arxiv.org/abs/2609.11832)):

> Every proper edge colouring of a connected graph other than K₂ or an even cycle is sequentially orderable.

Gorzkowska and Kwaśny proved this except for proper d-edge-colourings of 2-connected d-regular graphs with d ∈ {3, 4, 5}. This paper proves it for every 2-connected d-regular graph with d ≥ 3 by a deterministic, polynomial-time construction (which also replaces the Local Lemma argument for d ≥ 6). For d = 3 it uses a short structural lemma: every 2-connected cubic graph contains a non-separating 3-vertex path.

- Paper: [`sequential_orderability_proof.pdf`](sequential_orderability_proof.pdf) (LaTeX source alongside). Preprint on Zenodo: [doi:10.5281/zenodo.24614879](https://doi.org/10.5281/zenodo.24614879)
- Author: Arun Saha, independent researcher. ORCID: [0009-0005-2346-4371](https://orcid.org/0009-0005-2346-4371)

## Verification code

`code/verify_sequential_orderability.py` runs the construction and checks every produced edge order directly (adjacent vertices must get different colour sequences) on 1200 random 2-connected regular graphs (d = 3..6), 224 cubic graphs with 2-edge-cuts (the structural lemma is also confirmed by exhaustive search), and a list of classic cubic graphs.

```
pip install -r requirements.txt
python verify_sequential_orderability.py
```

Run from inside `code/`. Needs Python 3 and networkx.

## License

Code: MIT (see the repository `LICENSE`). Paper: © the author; the arXiv version carries its own license.
