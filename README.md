# Level-one periodicity of real self-affine tiles in all dimensions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25377294.svg)](https://doi.org/10.5281/zenodo.25377294)

- **Archival Zenodo DOI:** [10.5281/zenodo.25377294](https://doi.org/10.5281/zenodo.25377294)
- **Hexagon Preprint:** `hexagon:2612.03835`

**Shiwei Chen**<br>
Nanjing Tech University, Nanjing 211816, China<br>
[zabc@njtech.edu.cn](mailto:zabc@njtech.edu.cn) · [ORCID 0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X)

Manuscript dated December 18, 2026 · MSC 2020 52C22, 28A80, 42B05

[Read the paper](main.pdf) · [TeX source](main.tex) · [Finite certificates](verify_certificates.py) · [Citation](CITATION.cff)

## Main results

**Theorem 1.1** proves that for every real expanding matrix $A$ and finite digit set $D\subset\mathbb R^d$ with $\#D=|\det A|$, the attractor $K=\sum_{j\ge1}A^{-j}D$ of positive volume has a fully periodic level-one tiling. There are a full lattice $H$, a positive integer $p$, and $S\subset H/pH$ such that for the quotient map $\pi_p:H\to H/pH$ the centers $T=\pi_p^{-1}(S)$ satisfy

$$
\sum_{t\in T}1_K(x-t)=1 \quad\text{for almost every }x\in\mathbb R^d.
$$

For integral $A,D$ one can take $H=\mathbb Z^d$. The complement can be a union of several cosets. No self-replication identity or inclusion $AH\subset H$ is required.

**Theorem 1.2** allows switching among critical lists with different positive integer durations. On a finite strongly connected directed graph the edge $e$ carries $\#D_e=|\det A|^{k_e}$ digits. The stationary Markov law chooses each outgoing edge with positive probability depending only on the current vertex. If a path body has positive volume with positive probability, the minimum volume is positive and attained almost surely. For each starting vertex one complement works for every minimum-volume path from that vertex. The complement can depend on the start. One vertex gives independent switching, and a single loop of duration one gives Theorem 1.1.

**Example 6.1** gives a four-dimensional fundamental domain for $\mathbb Z^4$ whose expansion is similar to no rational matrix. **Example 6.2** explains the need for the minimum-volume and criticality hypotheses and distinguishes a chosen path from the union over all outgoing maps.

Theorem 1.1 settles the periodic-tiling question of [Lagarias and Wang (1996)](https://doi.org/10.1006/aima.1996.0045) for real self-affine tiles in every dimension (implying quasiperiodicity with finite local complexity), and its integral clause proves [Lagarias and Wang (JLMS 1996), Conjecture 1.1](https://doi.org/10.1112/jlms/54.1.161) (restated as [An and He, Conjecture 1.3](https://arxiv.org/abs/2610.16340v1)). In contrast, the unrestricted periodic tiling conjecture for arbitrary bounded measurable tiles fails in high dimensions ([Greenfeld and Tao, 2024](https://annals.math.princeton.edu/2024/200-1/p05)) and in dimension three (OpenAI, September 23, 2026).

## Exact checks

Run from this directory with Python 3.10 or later. The checker uses only the standard library, with integer, rational, and quadratic-field arithmetic. Every group maps directly to a numbered example, proposition, remark, or identity in the paper, and all 10 groups are compared with `EXPECTED` before printing any results.

| Command | Expected exit | What to check |
| --- | ---: | --- |
| `python -B verify_certificates.py` | 0 | All 10 groups and their decisive values are printed. |
| `python -B -O verify_certificates.py` | 1 | The program refuses to run with assertions disabled. |
| `python -B verify_certificates.py --mutate` | 1 | The `CLOCK2` assertion detects double coverage at residues 0 and 2 and gaps at 1 and 3 after replacing center 1 by 2. |
| `python -B verify_certificates.py --unknown` | 2 | The program prints usage and rejects the argument. |

Only the empty argument list and a single `--mutate` are accepted. Failure runs produce no success summary.

| Case IDs | Paper reference | Finite calculations |
| --- | --- | --- |
| `PROJECTOR4`, `LATTICE4` | Example 6.1 | Conjugate nullities 1 and 2, six inverse powers, 2,401 depth-two addresses in 49 rows, and the 26 nonzero candidate neighbors among 14,593 depth-four word differences. |
| `CLOCK2`, `RETURN` | Section 6.2 & Section 5.3 | 32,768 row addresses, 1,728 weighted quotient paths of total mass one, and 2,592 addresses in 32 path words from two starts. |
| `GRAPH`, `EXCEPTION`, `CRITICAL` | Example 6.2 & Corollary 5.1 | The 36- and 24-cell graph subdivisions, separate complements, spacing and density contradictions, and the six-digit radix-five obstruction to dropping criticality. |
| `EMBED` | Proposition 6.3 | 20,736 disjoint cells in a 48-vertex primitive embedding. |
| `MERGE` | Remark 3.2 | Pair counts through depth four and the two mask restrictions for merging maximal components. |
| `MODP` | Sections 3.3 & 4.2 | Period-four residue lift and Tijdeman prime-dilation identities for right sides one and zero. |

The general proofs are in the paper. The computations do not establish the volume and ergodic arguments, the measurable section formula, limiting measures, Fourier identities, Haar descent or induction, and do not supply a bound on the general period.

## Building and citing

Run `tectonic main.tex` to build the PDF. The supplied PDF was built with Tectonic 0.17.0. [SHA256SUMS.txt](SHA256SUMS.txt) covers the supplied TeX, PDF, checker, README, citation metadata and license. The checksums identify these files, since a fresh PDF build may use a different timestamp.

[CITATION.cff](CITATION.cff) gives the manuscript as the preferred citation. The date refers to the manuscript. The [MIT license](LICENSE) covers the code and accompanying documentation, including the TeX source and PDF.

Generative language models assisted in developing and checking the mathematical arguments, editing this manuscript and preparing the finite verification code. The author takes responsibility for the statements, proofs, references and code.
