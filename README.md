# Leverage-time scaling, Bregman hedging residuals, and a probability-free characterization of the Black–Scholes operator

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24958747.svg)](https://doi.org/10.5281/zenodo.24958747)

## Abstract

Classical derivations of the Black–Scholes partial differential equation rely on It\^o calculus, equivalent martingale measures, binomial lattice limits, or pathwise quadratic variation. Conversely, static pricing axioms based solely on linearity, no-arbitrage positivity, bond and spot calibration, and unit-of-account scale invariance fail to single out the Black–Scholes equation: exponential L\'evy jump-diffusion operators whose jump measures admit finite exponential moments of all real orders satisfy all four properties, and those satisfying $\nu(-dy)=e^y\nu(dy)$ also satisfy forward put-call symmetry. We prove a probability-free, sample-path-free characterization of the Black–Scholes operator on the space $\mathcal{D}$ of $C^2((0,\infty))$ payoffs with two-sided power growth bounds. For $v\in\mathcal{D}$, spot $S_0>0$, and $p\in\mathbb{R}\setminus\{0\}$, let $D_v(S\parallel S_0)=v(S)-v(S_0)-v'(S_0)(S-S_0)$ be the zero-cost delta-hedged Bregman residual and $Y_{p,S_0}(S)=S_0(S/S_0)^p$ the $p$-power index. We prove that an operator $\mathcal{G}:\mathcal{D}\to\mathbb{R}^{(0,\infty)}$—assumed neither local, differential, nor continuous—satisfies portfolio additivity, spot no-arbitrage dominance, bond and non-dividend spot calibration, stock-split scale invariance, and leverage-time scaling $\mathcal{G}[D_v(Y_{p,S_0}(\cdot)\parallel S_0)](S_0)=c(p)\mathcal{G}[D_v(\cdot\parallel S_0)](S_0)$ ($c(p)\ge 0$) at the *single* leverage exponent $p=2$ if and only if $\mathcal{G}[v](S)=\frac{1}{2}\sigma^2 S^2 v”(S)+r S v'(S)-r v(S)$ for some $\sigma\ge 0$ (which then satisfies scaling for all $p\neq 0$ with $c(p)=p^2$). Canonical financial models establish mutual independence of all five axioms, while Carr–Wu log-stable processes ($1<\alpha<2$) show that restricting $\mathcal{D}$ to one-sided polynomial growth $\mathcal{D}_+$ admits $c(p)=p^\alpha$ for all $p>0$.

## What was done

- Strengthened single-leverage characterization (Theorem 1): on the two-sided power-growth space D of C^2((0, infinity)) payoffs, an arbitrary operator G satisfies portfolio additivity, spot no-arbitrage dominance, bond/spot calibration, stock-split scale invariance, and leverage-time scaling of delta-hedged Bregman residuals D_v(Y_{p, S_0} || S_0) at the single exponent p = 2 (with unknown c(2) >= 0) if and only if G is the Black-Scholes differential operator (which then satisfies scaling for all p != 0 with c(p) = p^2).
- Direct log-spot barrier proof (Section 3) & semigroup separation (Corollary 2): pulling back zero-value zero-slope payoffs to log-spot x = ln(S/S_0) eliminates all non-quadratic residuals H_K(x) = cosh(Kx) - 1 - (1/2)K^2 x^2 via the hyperbolic barrier H_{2K} - 16 H_K >= 0 (when L(x^2) > 0, c(2) = 4) and Cauchy-Schwarz on (a x + b sinh(Kx))^2 >= 0 (when L(x^2) = 0), without requiring p < 0 or continuity hypotheses.
- Axiom independence and two-sided vs. one-sided domain sharpness (Theorem 3): nonlinear Black-Scholes-Barenblatt, anti-diffusive pricing, Garman-Kohlhagen dividend yield and discount-shifted calibration (tilde_r S v' - tilde_r v), Cox CEV / Bachelier, and Merton symmetric Gaussian jump-diffusion (satisfying put-call tilt nu(-dy) = e^y nu(dy)) establish mutual independence of (A1)-(A5), while Carr-Wu log-stable PIDEs (1 < alpha < 2) show that restricting D to one-sided D_+ admits p^alpha scaling for all p > 0.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (11 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic polynomial-ring Bregman chain rules, hyperbolic log-spot barrier identities over Q, all five axiom-independence counterexamples (BSB, anti-diffusive, dividend & discount-only calibration, CEV, Merton jump-diffusion & put-call tilt), and Carr-Wu one-sided scaling. |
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
  doi    = {10.5281/zenodo.24958747},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
