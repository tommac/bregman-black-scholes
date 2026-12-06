# Leverage-time scaling, Bregman hedging residuals, and a probability-free characterization of the Black–Scholes operator

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24907115.svg)](https://doi.org/10.5281/zenodo.24907115)

## Abstract

Classical derivations of the Black–Scholes partial differential equation rely on It\^o calculus on a Wiener space, equivalent martingale measures, binomial lattice limits, or deterministic pathwise quadratic variation along refining partitions. Conversely, static pricing axioms based solely on linearity, no-arbitrage positivity, bond and spot calibration, and unit-of-account scale invariance fail to single out the Black–Scholes equation: every exponential L\'evy jump-diffusion partial integro-differential equation satisfies all four properties, and symmetric jump-diffusions also satisfy put-call symmetry. We establish a probability-free, sample-path-free rigidity characterization of the Black–Scholes operator on the space $\mathcal{D}$ of $C^2((0,\infty))$ payoffs with two-sided power growth bounds. For $v \in \mathcal{D}$ and spot $S_0 > 0$, let $D_v(S \parallel S_0) = v(S) - v(S_0) - v'(S_0)(S - S_0)$ be its zero-cost delta-hedged Bregman residual, and for $p \in \mathbb{R} \setminus \{0\}$ let $Y_{p,S_0}(S) = S_0(S/S_0)^p$ be the $p$-power index. We prove that an operator $\mathcal{G} : \mathcal{D} \to \mathbb{R}^{(0,\infty)}$—assumed neither local, differential, nor continuous—satisfies portfolio additivity, spot no-arbitrage dominance, bond and non-dividend spot calibration, stock-split scale invariance, and leverage-time scaling $\mathcal{G}[D_v(Y_{p,S_0}(\cdot)\parallel S_0)](S_0) = c(p)\mathcal{G}[D_v(\cdot\parallel S_0)](S_0)$ ($c(p) \ge 0$) if and only if $\mathcal{G}[v](S) = \frac{1}{2}\sigma^2 S^2 v”(S) + r S v'(S) - r v(S)$ for some $\sigma \ge 0$. All five axioms are proved logically independent via canonical financial models, and Carr–Wu log-stable processes show that negative leverage ($p < 0$) cannot be omitted.

## What was done

- A probability-free, sample-path-free, locality-free characterization (Theorem 1): an arbitrary operator G on C^2((0, infinity)) payoffs of two-sided power growth satisfies portfolio additivity, spot no-arbitrage dominance, bond/spot calibration, stock-split scale invariance, and leverage-time scaling of delta-hedged Bregman residuals D_v(Y_{p, S_0} || S_0) if and only if G is the Black-Scholes differential operator.
- Exact functional-equation and barrier proof: reduces G on power payoffs S^q to kappa(p q) - q kappa(p) = c(p) kappa(q), classifies solutions kappa(q) = A(|q|^alpha - q) across all four sign quadrants without continuity assumptions, and pins alpha = 2 via competing quartic Laurent and quadratic Taylor positivity barriers.
- Complete logical independence (Theorem 2): six canonical financial operators (nonlinear Black-Scholes-Barenblatt uncertain volatility, anti-diffusive backward heat, Garman-Kohlhagen dividend yield, Cox CEV / Bachelier, Merton symmetric log-normal jump-diffusion satisfying put-call symmetry, and Carr-Wu one-sided log-stable PIDE) prove each axiom and negative leverage p < 0 are indispensable.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (12 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; under a second) checking Bregman carry decomposition, four-quadrant functional equation solutions, quartic Laurent and quadratic Taylor barriers, and Merton/CEV/BSB counterexamples. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026bregmanbs,
  author = {Maciejewski, Tom},
  title  = {Leverage-time scaling, {Bregman} hedging residuals, and a probability-free characterization of the {Black}–Scholes operator},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24907115},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
