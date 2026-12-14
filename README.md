# A single change of dominant component for bounded-gap 132-avoiders

**Mayama–Akita Problem P3 (arXiv:2605.23519), resolved.** The two component growth rates for adjacency-constrained 132-avoiding permutations switch order exactly at adjacency bound `m=5`. For `2 ≤ m ≤ 4`, `lambda_U(m) > lambda_V(m)`. For **every** `m ≥ 5`, `lambda_V(m) > lambda_U(m)`. The generating function has a unique simple dominant pole for each fixed `m ≥ 1`.

A permutation avoids 132 when no subsequence of three entries, taken in order, has relative order small–large–middle. In this problem every adjacent absolute difference must be at most `m`. The growth rates above come from blocks U and V of the Mayama–Akita finite-state enumeration. The theorem settles [their Problem P3, §5](https://arxiv.org/html/2605.23519v1#S5), including the unswept range beyond earlier numerical examples.

## Proof and replay

- [Research preprint (PDF)](paper.pdf), [LaTeX source](paper.tex), and [searchable proof walkthrough](proof.md).
- [中文说明](README.zh.md)
- Reproduce the certificates with Python 3.9+ and its standard library. Do not enable optimization; assertions are proof checks.

```sh
python3 -B verify.py
python3 -B check-independent.py
sha256sum -c SHA256SUMS
```

The proof replaces the V block's `(m−1)(m+2)/2` states with an `m−1` state first-return matrix. It proves a uniform Catalan-weight separation for every `m ≥ 50`. For `2 ≤ m ≤ 49`, two independent checkers use distinct rational separators and positive integer vectors; the second uses the original triangular split recursion. The finite certificates supplement the analytic proof, not an inference from numerical extrapolation.

## Asymptotic supplements

The lead of V is **asymptotic to (1 + 5√2/4) log(m)/m²**; see the [proof (PDF)](gap.pdf) and [source](gap.tex). Relative to the ProveIt scalar upper bound, the separate asymptotic constants for U and V are 4 and 3 − 5√2/4 on the same scale. For fixed m, write a_n ~ κ_m α_m^n as n tends to infinity. Then κ_m log m tends to 16/(4+5√2) as m tends to infinity. This is an iterated limit, not a uniform assertion when m depends on n. See [the two consequences](consequences.pdf), [source](consequences.tex), and [the diagnostic notes](SUPPLEMENTS.md). Optional floating-point diagnostics are not part of the proofs.

## Related work and status

- T. Mayama and D. Akita, [Finite-state enumeration of adjacency-constrained 132-avoiding permutations](https://arxiv.org/abs/2605.23519), Problem P3.
- N. Nadler, [On 132-Avoiding Permutations with an Adjacency Constraint](https://arxiv.org/abs/2604.22135).
- A. C. Li, [Strict Growth and Descent Thresholds for Bounded-Gap 132-Avoiders](https://github.com/crabsatellite/bounded-gap-growth) ([paper](https://doi.org/10.5281/zenodo.22648521)), proves Nadler's separate strict-growth conjecture and gives weighted results. Its scope explicitly excludes the same-m component comparison at t=1.
- The [ProveIt report on adjacency-bounded 132-avoiders](https://github.com/VladimirReshetnikov/ProveIt/blob/main/SetTheory/Cardinals/docs/reports/enumerative-combinatorics/adjacency-bounded-132-avoiders/README.md) independently certified the comparison through `m=20` and stated a one-sided asymptotic bound, but did not claim the all-`m` comparison. Previously established strict growth in `m` and the centering of the overall rate are not claimed here.

AI-assisted preprint. Proof exploration used GPT-6.3 Astra; the separate certificate check was implemented and replayed independently. Not peer reviewed. Published with the GitHub account owner's authorization.

Keywords: bounded-gap 132-avoiders, pattern-avoiding permutations, adjacency-constrained 132-avoidance, Mayama–Akita P3, Catalan numbers, transfer matrices, Perron–Frobenius, dominant pole, spectral radius, first-return matrix.
