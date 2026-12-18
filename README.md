# Level-One Periodicity of Real Self-Affine Tiles in All Dimensions and Non-Spectral Critical Self-Similar Tiles

**Author:** Shiwei Chen (Nanjing Tech University)  
**ORCID:** [0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X)  
**Contact:** `zabc@njtech.edu.cn`

## Overview

This repository contains the manuscript (`main.tex` / `main.pdf`) and exact verification script (`verify_certificates.py`) establishing:

1. **All-dimensional real and integral self-affine periodicity (Theorem 1.1):** Every positive-volume self-affine tile $K = \sum_{j \ge 1} A^{-j} D$ ($A \in \mathrm{GL}_d(\mathbb{R})$ expanding, $\#D = |\det A|$) admits a fully periodic level-one translational tiling set $T = S + pH \subset H$ for a full lattice $H \subset \mathbb{R}^d$ (with $H = \mathbb{Z}^d$ when $A$ and $D$ are integral).
2. **Switched menus and irreducible Markov graphs (Theorem 1.2):** Extension to variable-duration critical digit lists and strongly connected directed graphs, yielding a common periodic tiling complement for every minimum-volume path body, contrasted with explicit graph-directed and irrational counterexamples.
3. **Finite-group spectral equivalence and explicit non-spectral self-similar tile (Theorems 1.3–1.4):** Proof that universal spectrality of $d$-dimensional real self-affine tiles is equivalent to the tile-to-spectral implication in finite abelian groups of rank $\le d$, together with an explicit integral critical self-similar tile ($A = 1200 I_d$, volume $120{,}000$, $d \ge 2$) that tiles periodically and has an exponential Riesz basis and positive-definite weak tiling, yet admits no spectrum of any kind.

## Verification

Run the exact verification script (Python 3.10+, standard library only, zero floating-point arithmetic):

```bash
python verify_certificates.py
```

## Building the PDF

```bash
tectonic main.tex
```
