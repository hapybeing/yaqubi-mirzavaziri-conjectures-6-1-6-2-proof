# Exact $2$-adic Divisibility of $k$-Tuples of Partitions with Designated Summands Along $4n+3$

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25150440.svg)](https://doi.org/10.5281/zenodo.25150440)
[![Verify & Build PDF](https://github.com/hapybeing/yaqubi-mirzavaziri-conjectures-6-1-6-2-proof/actions/workflows/verify.yml/badge.svg)](https://github.com/hapybeing/yaqubi-mirzavaziri-conjectures-6-1-6-2-proof/actions/workflows/verify.yml)

**Author:** Gaurang Kumar  
**Date:** December 13, 2026  
**Zenodo DOI:** [`10.5281/zenodo.25150440`](https://doi.org/10.5281/zenodo.25150440)  
**Target Open Problems:** Conjectures 6.1 and 6.2 of Daniel Yaqubi and Madjid Mirzavaziri, *Partitions with designated summands: $k$-tuples and their congruences*, [`arXiv:2611.05623v2`](https://arxiv.org/abs/2611.05623) [math.NT] (November 28, 2026).

## Main Results

Let $A_k(n) := \mathrm{PD}_{-k}(n)$ and $B_k(n) := \mathrm{PDO}_{-k}(n)$ count ordered $k$-tuples of partitions with designated summands, respectively odd-part partitions with designated summands, with generating functions $F(q)^k = (f_6 / (f_1 f_2 f_3))^k$ and $G(q)^k = (f_4 f_6^2 / (f_1 f_3 f_{12}))^k$.

- **Theorem 1 (Conjecture 6.1):** For every $k \ge 1$, the exact largest power of $2$ dividing $A_k(4n+3)$ for all $n \ge 0$ is $2^{e_A(k)}$, where
  $$e_A(k) = \begin{cases} v_2(A_k(3)), & \text{if } k \not\equiv 2 \pmod{16}, \\ 3, & \text{if } k \equiv 2 \pmod{16}. \end{cases}$$
- **Theorem 2 (Conjecture 6.2):** For every $k \ge 1$, the exact largest power of $2$ dividing $B_k(4n+3)$ for all $n \ge 0$ is $2^{e_B(k)}$, where
  $$e_B(k) = \begin{cases} 2, & \text{if } k \equiv 1 \pmod{8}, \\ 3, & \text{if } k \equiv 6 \pmod{8}, \\ v_2(B_k(3)), & \text{otherwise}. \end{cases}$$

## Repository Contents

| File | Description |
| --- | --- |
| `yaqubi_mirzavaziri_conj6_proof.tex` | Complete publication-ready LaTeX manuscript (compiles cleanly with `lualatex` or `pdflatex`). |
| `verify_yaqubi_mirzavaziri_conj6.py` | Standalone pure-Python exact-arithmetic verification suite (zero external dependencies, 0 mismatches). |
| `.github/workflows/verify.yml` | GitHub Actions CI workflow running the verification suite and compiling the PDF artifact on every push. |
| `.zenodo.json` | Zenodo archival metadata for automated DOI minting on GitHub release. |
| `CITATION.cff` | Citation File Format metadata. |
| `LICENSE` | MIT License (code) and CC-BY-4.0 (manuscript). |

## Reproducing the Verification & PDF

```bash
python3 verify_yaqubi_mirzavaziri_conj6.py
```

Expected result: **ALL CHECKS PASSED (0 mismatches)** in ~0.3 seconds.

To compile the manuscript locally:

```bash
lualatex yaqubi_mirzavaziri_conj6_proof.tex
lualatex yaqubi_mirzavaziri_conj6_proof.tex
```
