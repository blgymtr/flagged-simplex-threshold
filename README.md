# Projective-simulation threshold of the flagged regular simplex

[Türkçe](README.tr.md)

Related to entry [N22](https://openquantumproblems.com/p/N22) of the Open Quantum Problems catalogue. This is **not** a solution of N22 and does not improve its known bounds. It gives the exact threshold of one family of measurements in every dimension.

**Theorem.** Let $`\mathbb C^{d+1}=\mathbb C^d\oplus\mathbb C f`$ and let $`x_1,\dots,x_{d+1}`$ be a real regular simplex in $`\mathbb C^d`$. For the POVM $`E_i=\frac d{d+1}|x_i\rangle\langle x_i|`$, $`E_f=|f\rangle\langle f|`$, the largest visibility $`v`$ for which $`vE+(1-v)\operatorname{Tr}(E)\,I/(d+1)`$ is a mixture of relabelled projective measurements is
```math
v^{\ast}=\frac{(d+1)s^2-1}{d},\qquad s=\frac{(d-1)\sqrt{d+1}}{d\sqrt d-1}\qquad(d\ge2).
```
In total dimension 3, 4, 5 this is $`0.846038`$, $`0.878258`$, $`0.897959`$.

## Prior work

- $`d=2`$ is the flagged qubit trine, $`(16+18\sqrt2)/49`$: [N22 issue #67](https://github.com/jpbruneton/open_quantum_problems/issues/67) (0xVora) and [sparklesviii23/solved-conjectures](https://github.com/sparklesviii23/solved-conjectures).
- The exact threshold of the unflagged simplex and the $`\sqrt G`$ + Schur witness technique: sparklesviii23/solved-conjectures, `proofs/15-SIMPLEX-AND-DUAL-REDUCTION.md`. The upper bound here adapts it to the flagged case.
- Flagged SIC measurements: Cobucci et al., [arXiv:2508.03652](https://arxiv.org/abs/2508.03652). Their flagged Hesse value $`0.78233`$ is below our $`0.878`$ in total dimension 4.

## Proof idea

1. **Lower bound.** Drop one label $`j`$, put $`z=sf+\sqrt{1-s^2}\,x_j`$ on the flag outcome, and orthonormalise the projections of the other simplex vectors onto $`z^\perp`$. Twirling over the simplex symmetries and the sign of $`f`$ gives exactly $`\mathcal D_{v^{\ast}}(E)`$.
2. **Upper bound.** A linear witness $`S-bp+(t+b)q\le a`$ holds for every labelled projective measurement. The proof splits by the rank $`k`$ of the flag projector; for $`2\le k\le d`$ it uses the $`\sqrt G`$ + rank-one Schur domination and von Neumann's trace inequality, then three scalar inequalities.

Full proof: [PROOF.md](PROOF.md).

## Contents

| Path | What it is |
|---|---|
| `PROOF.md` | The complete proof |
| `scripts/lower.py` | Builds the simulation and compares the twirled measurement with $`\mathcal D_{v^{\ast}}(E)`$ for $`d=2,\dots,5`$ (error about $`10^{-14}`$) |
| `scripts/upper.py` | Maximises the witness over complex projective measurements (multi-start) in total dimension 3, 4, 5 and compares with $`a`$ |
| `scripts/chain.py` | Checks every scalar inequality of the upper bound with 40-digit arithmetic for all $`2\le k\le d\le2000`$ |

Requirements: Python 3 with `numpy`, `scipy` and `mpmath`. Run from `scripts/`, e.g. `python lower.py`.

## Status

Not peer reviewed. The construction and the upper-bound argument were produced by AI agents under the author's direction. Claude (Anthropic) checked every step, completed the steps that were left unjustified, wrote the numerical checks and this write-up. Corrections are welcome via issues.

## License

Code: MIT. Text: CC BY 4.0.
