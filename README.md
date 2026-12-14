# Leverage-time scaling, Bregman hedging residuals, and a probability-free characterization of the Black–Scholes operator

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25206741.svg)](https://doi.org/10.5281/zenodo.25206741)

## Abstract

Classical derivations of the Black–Scholes partial differential equation rely on It\^o calculus, equivalent martingale measures in complete markets, binomial lattice limits, or pathwise quadratic variation. Conversely, static pricing axioms based solely on linearity, no-arbitrage positivity, bond and spot calibration, and stock-split scale invariance do not single out the Black–Scholes operator: directly compensated risk-neutral exponential L\'evy jump-diffusion operators whose jump measures admit finite exponential moments of all real orders act on the space $\mathcal{D}$ of $C^2((0,\infty))$ payoffs of two-sided power growth and satisfy all four properties, and those satisfying $\nu(-dy)=e^y\nu(dy)$ also preserve forward put-call symmetry. We prove a probability-free, sample-path-free characterization of the Black–Scholes spatial operator on $\mathcal{D}$. For $v\in\mathcal{D}$, evaluation spot $S_0>0$, and $p\in\mathbb{R}\setminus\{0\}$, let $D_v(S\parallel S_0)=v(S)-v(S_0)-v'(S_0)(S-S_0)$ be the zero-value, zero-slope Bregman hedging residual at $S_0$ and $Y_{p,S_0}(S)=S_0(S/S_0)^p$ the $p$-power index. We prove that an abstract operator $\mathcal{G}:\mathcal{D}\to\mathbb{R}^{(0,\infty)}$—assumed neither local, differential, nor continuous—satisfies portfolio additivity, spot no-arbitrage dominance, bond and non-dividend spot calibration, stock-split scale invariance, and the structural modeling axiom of leverage scaling $\mathcal{G}[D_v(Y_{p,S_0}(\cdot)\parallel S_0)](S_0)=c(p)\mathcal{G}[D_v(\cdot\parallel S_0)](S_0)$ ($c(p)\ge 0$) at the *single* exponent $p=2$ if and only if $\mathcal{G}[v](S)=\frac{1}{2}\sigma^2 S^2 v”(S)+r S v'(S)-r v(S)$ for some $\sigma\ge 0$ (which then obeys scaling for all $p\neq 0$ with $c(p)=p^2$). Canonical financial operators establish mutual independence of all five axioms, while Carr–Wu log-stable PIDEs ($1<\alpha<2$) fail single-leverage rigidity on the one-sided polynomial-growth subspace $\mathcal{D}_+$ with $c(p)=p^\alpha$ for all $p>0$ ($p^\alpha\neq p^2$ for $p\neq 1$).

## What was done

- Single-leverage rigidity of the Black-Scholes spatial operator (Theorem 1 & Corollary 1): on the space D of C^2((0, infty)) payoffs with two-sided power growth bounds, proves without probability spaces, sample paths, locality, or topological continuity that an operator G : D -> R^((0, infty)) satisfies portfolio additivity (A1), spot no-arbitrage dominance (A2), bond and non-dividend spot calibration (A3), stock-split scale invariance (A4), and leverage scaling G[D_v(Y_{p,S_0}(.) || S_0)](S_0) = c(p) G[D_v(. || S_0)](S_0) (c(p) >= 0) on zero-value, zero-slope Bregman residuals at the single positive exponent p = 2 if and only if G[v](S) = (1/2) sigma^2 S^2 v''(S) + r S v'(S) - r v(S) for some sigma >= 0 (forcing c(p) = p^2 for all p != 0 when sigma > 0), and separates spatial generator classification from backward PDE evolution along smooth semigroup orbits.
- Log-spot pullback and hyperbolic barrier proof without measure theory (Sections 2-3): pulls back zero-value, zero-slope payoffs F(ln S) at unit spot to a positive linear functional L on L_0 satisfying L(F(2 .)) = c_2 L(F), eliminates nonquadratic tails via H_{2K}(x) - 16 H_K(x) >= 0 when L(x^2) > 0 and 0 <= cosh(Kx) - 1 <= K x sinh(Kx) with Cauchy-Schwarz on (a x + b sinh(Kx))^2 >= 0 when L(x^2) = 0, and closes on all C^2 Taylor remainders.
- Mutual axiom independence and one-sided D_+ contrast (Theorem 2): establishes mutual independence of (A1)-(A5) on D via the Avellaneda-Levy-Paras uncertain-volatility operator (separately citing Leland for transaction-cost motivation), anti-diffusive pricing, Garman-Kohlhagen continuous-dividend and rate-shifted operators, Cox CEV (including the beta = 0 Bachelier-variance specialization), and directly verified Merton symmetric Gaussian log-jump PIDEs, while Carr-Wu finite-moment log-stable PIDEs (1 < alpha < 2) satisfy c(p) = p^alpha on one-sided D_+ (differing from p^2 for all p > 0 with p != 1).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (10 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic Q[sigma, r, q] Bregman carry identities, direct mod-h^3 2-jet Taylor composition in 7 variables, symbolic hyperbolic barrier and formal Taylor identities (plus a 321-point grid check of 0 <= cosh y - 1 <= y sinh y), symbolic Q-polynomial checks for ALP BSB, anti-diffusion, Garman-Kohlhagen/rate-shifted calibration, and Merton jump-diffusion, exact rational CEV checks for beta in {0, 1/2, 3/2, 2}, and sampled Carr-Wu quadrature at alpha = 3/2, v(S) = S^2, p in {1, 2, 3}. |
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
  doi    = {10.5281/zenodo.25206741},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
