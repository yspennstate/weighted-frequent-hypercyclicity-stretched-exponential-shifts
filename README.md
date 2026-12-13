# Weighted upper frequent hypercyclicity for shifts with weight products exp(an^b)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25107951.svg)](https://doi.org/10.5281/zenodo.25107951)

Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25107951

Current version on Zenodo: https://doi.org/10.5281/zenodo.25159723

## Abstract

For parameters $a$ and $b$ in $(0,1]$, consider the backward shift on the Hilbert space of square-summable sequences whose first $n$ weights multiply to $\exp(an^b)$. Costa Jr., Ernst, Mestiri and Mouze asked how the existence of common weighted upper frequently hypercyclic vectors for a family of operators depends on the size of the parameter step that the family allows at each time. For fixed $b$ the shifts with $a$ in $(0,1]$ allow a step of order $n^{-b}$ at time $n$, and for the weights $\exp(n^\beta)$, where $0<\beta<1$, the answer changes at $b=\beta$. When $b\le\beta$ these shifts have a dense $G_\delta$ set of common vectors of this kind. When $b>\beta$, the set of $a$ for which a given vector works is a null set of Hausdorff dimension at most $\beta/b$, although for a typical vector it is residual. For every weight, a fixed vector is frequently hypercyclic in the weighted lower sense for at most countably many values of $a$, and for the weights $\exp(n^\beta)$ for at most one.

## Files

- `weighted-frequent-hypercyclicity-stretched-exponential-shifts.tex`, `weighted-frequent-hypercyclicity-stretched-exponential-shifts.pdf`: the paper.
- `check_shifts.py`: checks with Python 3 and its standard library. It checks the two-sided bound for the partial sums of $e^{n^\beta}$ for three values of $\beta$ up to $N=10^5$, the mean value bounds for the block lengths in the proof of the main theorem, and two elementary inequalities from that proof at random parameters.
- `CHECK.log`: the output of `python3 check_shifts.py`.

No computation is needed for the proofs.

The questions are from F. Costa Jr., R. Ernst, M. Mestiri and A. Mouze, arXiv:2609.19219 (Questions 13 and 15).
