[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24849707.svg)](https://doi.org/10.5281/zenodo.24849707)

# A sharp σ<sub>k+1</sub>(G) condition for spanning trees with bounded adjacent degree sum

Paper and verification code answering **Problem 4.1 of Pham Hoang Ha**, *Spanning tree with bounded degree sum of two adjacent vertices* ([arXiv:2611.01020](https://arxiv.org/abs/2611.01020)):

> Let G be a connected graph of order n. If σ<sub>k+1</sub>(G) ≥ ((k+1)/k)(n − 2) + 1, does G have a spanning tree T with Δ<sub>2</sub>(T) ≤ k + 2?

Here Δ<sub>2</sub>(T) is the largest degree sum of two adjacent vertices of T, and σ<sub>p</sub>(G) is the smallest degree sum of p pairwise non-adjacent vertices of G.

**Answer: yes**, in the slightly stronger form σ<sub>k+1</sub>(G) > ((k+1)/k)(n − 2), for every k ≥ 2. The bound is sharp: the complete bipartite graphs K<sub>m, m(k−1)+2</sub> meet it with equality and have no such spanning tree. Consequently rc<sub>1,2</sub>(G) ≤ k + 1 under the same condition.

The new ingredient is a structural lemma (the Heavy-Edge Forest Lemma): for a maximum-order tree T with Δ<sub>2</sub>(T) ≤ k + 2 that is not K<sub>1,k+1</sub>, every vertex outside T has at most (|V(T)| − 1)/k neighbours in T. Combined with the leaf-set bound from Ha's proof of his Theorem 1.5, this gives the result.

- Paper: [`spanning_tree_sigma_k_plus_1.pdf`](spanning_tree_sigma_k_plus_1.pdf) (LaTeX source alongside). Preprint on Zenodo: [doi:10.5281/zenodo.24849707](https://doi.org/10.5281/zenodo.24849707)
- Author: Arun Saha, independent researcher. ORCID: [0009-0005-2346-4371](https://orcid.org/0009-0005-2346-4371)

## Verification code

`code/verify_spanning_tree_sigma_k_plus_1.py` (Python 3 standard library only):
- checks every claim inside the Heavy-Edge Forest Lemma on 4,120 trees (structured families and random trees, k = 2..6);
- checks sharpness on K<sub>m, m(k−1)+2</sub> for five (k, m) pairs;
- checks the theorem directly on random connected graphs.

`code/exhaustive_check.py` (needs `networkx`), written independently:
- checks the theorem on **every** connected graph with at most 7 vertices, k = 2..5, and on 1,027 random graphs with 8–10 vertices;
- checks the lemma in a stronger form on every tree with at most 11 vertices;
- checks the sharpness family for six (k, m) pairs.

```
python verify_spanning_tree_sigma_k_plus_1.py
python exhaustive_check.py
```

Run from inside `code/`.

## License

Code: MIT (see the repository `LICENSE`). Paper: © the author; the arXiv version carries its own license.
