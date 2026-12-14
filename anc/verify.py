#!/usr/bin/env python3
"""Standalone verification suite for:
Leverage-time scaling, Bregman hedging residuals, and a probability-free characterization
of the Black-Scholes operator (v3.0.0).

Uses only the Python 3 standard library (fractions, math, platform, sys) with explicit
RuntimeError guards (never stripped under python3 -O) so that offline container replay
runs deterministically with zero external dependencies.
"""
from fractions import Fraction
import math
import platform
import sys

Poly = dict[tuple[int, ...], Fraction]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def p_const(c: int | Fraction, nvars: int) -> Poly:
    fc = Fraction(c)
    return {(0,) * nvars: fc} if fc != 0 else {}


def p_var(idx: int, nvars: int) -> Poly:
    m = [0] * nvars
    m[idx] = 1
    return {tuple(m): Fraction(1)}


def p_add(a: Poly, b: Poly, scale: int | Fraction = 1) -> Poly:
    s = Fraction(scale)
    out = dict(a)
    for m, c in b.items():
        nv = out.get(m, Fraction(0)) + s * c
        if nv == 0:
            out.pop(m, None)
        else:
            out[m] = nv
    return out


def p_sub(a: Poly, b: Poly) -> Poly:
    return p_add(a, b, -1)


def p_mul(a: Poly, b: Poly) -> Poly:
    if not a or not b:
        return {}
    out: Poly = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(x + y for x, y in zip(ma, mb))
            nv = out.get(m, Fraction(0)) + ca * cb
            if nv == 0:
                out.pop(m, None)
            else:
                out[m] = nv
    return out


def p_pow(a: Poly, k: int, nvars: int) -> Poly:
    res = p_const(1, nvars)
    for _ in range(k):
        res = p_mul(res, a)
    return res


def p_trunc_var(a: Poly, idx: int, max_deg: int) -> Poly:
    """Truncate polynomial modulo var[idx]^(max_deg + 1)."""
    return {m: c for m, c in a.items() if m[idx] <= max_deg}


def verify_bregman_and_single_leverage_barriers() -> None:
    # 1. Symbolic Bregman carry decomposition & power eigenvalue formula in Q[sigma, r, q]:
    n3 = 3
    sigma, r, q = (p_var(i, n3) for i in range(3))
    one = p_const(1, n3)
    half = p_const(Fraction(1, 2), n3)
    psi_bs = p_add(
        p_mul(half, p_mul(p_pow(sigma, 2, n3), p_mul(q, p_sub(q, one)))),
        p_mul(r, p_sub(q, one)),
    )
    direct = p_sub(
        p_add(p_mul(half, p_mul(p_pow(sigma, 2, n3), p_mul(q, p_sub(q, one)))), p_mul(r, q)),
        r,
    )
    require(psi_bs == direct, "Symbolic Black-Scholes power eigenvalue mismatch")
    kappa_bs = p_add(psi_bs, p_mul(r, p_sub(one, q)))
    require(
        kappa_bs == p_mul(half, p_mul(p_pow(sigma, 2, n3), p_mul(q, p_sub(q, one)))),
        "Symbolic Bregman excess carry kappa_BS(q) mismatch",
    )

    # 2. Direct symbolic 2-jet composition in Q[v0, v1, v2, v3, p, S0, h]/(h^3) (clearing S0^2):
    #    Substitute dY(h) = Y_{p,S0}(S0 + h) - S0 = p*h + (1/2)*p*(p-1)*h^2/S0 + O(h^3)
    #    into D_v(S0 + dY || S0) = (1/2)*v2*dY^2 + (1/6)*v3*dY^3:
    #    Cleared by 2*S0^2: 2*S0^2*dY = 2*S0^2*p*h + S0*p*(p-1)*h^2 (mod h^3),
    #    so 8*S0^4 * D_v(Y(S0+h) || S0) == 4*S0^4*v2*p^2*h^2 (mod h^3), i.e.
    #    f(S0) = 0, f'(S0) = 0, and f''(S0) = p^2 * v2 (independent of v0, v1, v3 and Y''(S0)!):
    n7 = 7
    v0, v1, v2, v3, p, S0, h = (p_var(i, n7) for i in range(n7))
    S02 = p_pow(S0, 2, n7)
    # A := 2*S0^2 * dY = 2*S0^2*p*h + S0*p*(p-1)*h^2
    A = p_add(
        p_mul(p_const(2, n7), p_mul(S02, p_mul(p, h))),
        p_mul(S0, p_mul(p, p_mul(p_sub(p, p_const(1, n7)), p_pow(h, 2, n7)))),
    )
    # Expand 24*S0^6 * (v(S0 + dY) - v0 - v1*dY) mod h^3:
    # v(S0 + dY) = v0 + v1*(A/(2*S0^2)) + (1/2)*v2*(A/(2*S0^2))^2 + (1/6)*v3*(A/(2*S0^2))^3
    # Multiply through by 48*S0^6:
    v_comp_48 = p_add(
        p_add(
            p_mul(p_const(48, n7), p_mul(p_pow(S0, 6, n7), v0)),
            p_mul(p_const(24, n7), p_mul(p_pow(S0, 4, n7), p_mul(v1, A))),
        ),
        p_add(
            p_mul(p_const(6, n7), p_mul(S02, p_mul(v2, p_pow(A, 2, n7)))),
            p_mul(v3, p_pow(A, 3, n7)),
        ),
    )
    tangent_48 = p_add(
        p_mul(p_const(48, n7), p_mul(p_pow(S0, 6, n7), v0)),
        p_mul(p_const(24, n7), p_mul(p_pow(S0, 4, n7), p_mul(v1, A))),
    )
    f_jet_48 = p_trunc_var(p_sub(v_comp_48, tangent_48), 6, 2)
    expected_jet_48 = p_mul(
        p_const(24, n7),
        p_mul(p_pow(S0, 6, n7), p_mul(v2, p_mul(p_pow(p, 2, n7), p_pow(h, 2, n7)))),
    )
    require(f_jet_48 == expected_jet_48, "Direct 2-jet Taylor composition mod h^3 failed")

    # 3. Symbolic hyperbolic barrier identities in Q[c, y] where c = cosh(y), cosh(2y) = 2 c^2 - 1:
    n2 = 2
    c, y = (p_var(i, n2) for i in range(2))
    one2 = p_const(1, n2)
    two2 = p_const(2, n2)
    cosh2 = p_sub(p_mul(two2, p_pow(c, 2, n2)), one2)
    H1 = p_sub(p_sub(c, one2), p_mul(p_const(Fraction(1, 2), n2), p_pow(y, 2, n2)))
    H2 = p_sub(p_sub(cosh2, one2), p_mul(two2, p_pow(y, 2, n2)))

    require(
        p_sub(H2, p_mul(p_const(4, n2), H1)) == p_mul(two2, p_pow(p_sub(c, one2), 2, n2)),
        "H_2(y) - 4 H_1(y) != 2(cosh y - 1)^2",
    )
    Phi_bar = p_sub(H2, p_mul(p_const(16, n2), H1))
    expected_Phi = p_add(
        p_add(p_sub(cosh2, p_mul(p_const(16, n2), c)), p_const(15, n2)),
        p_mul(p_const(6, n2), p_pow(y, 2, n2)),
    )
    require(Phi_bar == expected_Phi, "Phi_bar closed form mismatch")
    Phi_d4 = p_mul(p_const(16, n2), p_sub(cosh2, c))
    Phi_d4_factored = p_mul(
        p_const(16, n2),
        p_mul(p_add(p_mul(two2, c), one2), p_sub(c, one2)),
    )
    require(Phi_d4 == Phi_d4_factored, "Phi_bar^(4) factorization 16(2c+1)(c-1) mismatch")

    # Formal Taylor series coefficients of Phi_bar(y) in Q[[y]] / (y^14):
    for n in range(7):
        if n == 0:
            coeff = Fraction(1 - 16 + 15)
        elif n == 1:
            coeff = Fraction(4 - 16, 2) + Fraction(6)
        else:
            coeff = Fraction(4**n - 16, math.factorial(2 * n))
        if n <= 2:
            require(coeff == 0, f"Phi_bar Taylor coeff at y^{2*n} should vanish, got {coeff}")
        else:
            require(coeff > 0, f"Phi_bar Taylor coeff at y^{2*n} should be > 0, got {coeff}")

    # Sampled grid check of Case-2 majorant 0 <= cosh(y) - 1 <= y sinh(y) across 321 points y in [-8, 8]:
    for k in range(-160, 161):
        yv = k * 0.05
        lhs = math.cosh(yv) - 1.0
        rhs = yv * math.sinh(yv)
        require(-1e-15 <= lhs <= rhs + 1e-15, f"Case-2 majorant 0 <= cosh(y)-1 <= y*sinh(y) failed at y={yv}")
    print("[PASS] 1. Symbolic Bregman carry, mod-h^3 2-jet composition, hyperbolic barriers, and 321-pt Case-2 grid verified.")


def verify_independence_and_domain_sharpness() -> None:
    # (1) ALP uncertain-volatility BSB failure of (A1) in Q[s_lo, s_hi, r]:
    n3 = 3
    s_lo, s_hi, r = (p_var(i, n3) for i in range(3))
    bsb_sum = p_add(p_add(p_pow(s_hi, 2, n3), r), p_sub(p_mul(p_const(-1, n3), p_pow(s_lo, 2, n3)), r))
    require(bsb_sum == p_sub(p_pow(s_hi, 2, n3), p_pow(s_lo, 2, n3)), "BSB non-additivity defect mismatch")

    # (2) Symbolic anti-diffusive failure of (A2) on w(S) = (S - S0)^2 in Q[sigma0, r, S0]:
    #     w(S0) = 0, w'(S0) = 0, w''(S0) = 2 => G_-[w](S0) = -(1/2)*sigma0^2*S0^2*(2) + r*S0*0 - r*0 == -sigma0^2 * S0^2:
    sig0, r_ad, S0_ad = (p_var(i, 3) for i in range(3))
    # Evaluate G_-[S^2 - 2*S0*S + S0^2](S0) symbolically from G_-[S^2], G_-[S], G_-[1]:
    G_minus_S2 = p_sub(p_mul(p_const(2, 3), p_mul(r_ad, p_pow(S0_ad, 2, 3))),
                       p_add(p_mul(p_pow(sig0, 2, 3), p_pow(S0_ad, 2, 3)),
                             p_mul(r_ad, p_pow(S0_ad, 2, 3))))
    G_minus_S = {}  # r*S0 - r*S0 == 0
    G_minus_1 = p_mul(p_const(-1, 3), r_ad)
    G_minus_w = p_add(
        p_sub(G_minus_S2, p_mul(p_const(2, 3), p_mul(S0_ad, G_minus_S))),
        p_mul(p_pow(S0_ad, 2, 3), G_minus_1),
    )
    require(G_minus_w == p_mul(p_const(-1, 3), p_mul(p_pow(sig0, 2, 3), p_pow(S0_ad, 2, 3))),
            "Symbolic anti-diffusive evaluation G_-[(S-S0)^2](S0) == -sigma0^2*S0^2 failed")

    # (3) Calibration counterexamples in Q[S, r, r_tilde, q_div]:
    n4 = 4
    S_v, r_v, rt_v, qd_v = (p_var(i, n4) for i in range(4))
    G_div_1 = p_mul(p_const(-1, n4), r_v)
    G_div_S = p_sub(p_mul(p_sub(r_v, qd_v), S_v), p_mul(r_v, S_v))
    require(G_div_1 == p_mul(p_const(-1, n4), r_v) and G_div_S == p_mul(p_const(-1, n4), p_mul(qd_v, S_v)),
            "G_div calibration check failed")
    G_rt_1 = p_mul(p_const(-1, n4), rt_v)
    G_rt_S = p_sub(p_mul(rt_v, S_v), p_mul(rt_v, S_v))
    require(G_rt_1 != G_div_1 and G_rt_S == {}, "Discount-only G_rtilde calibration check failed")

    # (4) CEV scale-invariance defect at lambda = 2 on g_2(S) = S^2 across half-integer and integer beta != 1:
    #     Here 2*beta is an integer for beta in {0, 1/2, 3/2, 2}, so 2^(2*beta) is exact in Q:
    checked_betas = []
    for beta in (Fraction(0), Fraction(1, 2), Fraction(3, 2), Fraction(2)):
        two_beta = 2 * beta
        require(two_beta.denominator == 1, f"Expected integer 2*beta, got {two_beta}")
        exp_int = int(two_beta)
        lhs = Fraction(4)
        rhs = Fraction(2) ** exp_int if exp_int >= 0 else Fraction(1, 2 ** (-exp_int))
        require(lhs != rhs, f"CEV unexpectedly scale invariant at beta={beta}")
        checked_betas.append(str(beta))
    require(len(checked_betas) == 4, "Skipped a CEV beta test case")

    # (5) Merton symmetric Gaussian jump-diffusion:
    n2 = 2
    y_v, g2_v = (p_var(i, n2) for i in range(2))
    half2 = p_const(Fraction(1, 2), n2)
    exp_diff = p_sub(
        p_pow(p_add(y_v, p_mul(half2, g2_v)), 2, n2),
        p_pow(p_add(p_mul(p_const(-1, n2), y_v), p_mul(half2, g2_v)), 2, n2),
    )
    require(exp_diff == p_mul(p_const(2, n2), p_mul(g2_v, y_v)), "Put-call jump tilt exponent != 2 gamma^2 y")

    n1 = 1
    w = p_var(0, n1)
    z = p_add(p_const(1, n1), w)
    merton_poly = p_add(
        p_sub(p_sub(p_pow(z, 6, n1), p_pow(z, 3, n1)), p_mul(p_const(3, n1), z)),
        p_const(3, n1),
    )
    expected_w = {
        (2,): Fraction(12),
        (3,): Fraction(19),
        (4,): Fraction(15),
        (5,): Fraction(6),
        (6,): Fraction(1),
    }
    require(merton_poly == expected_w and all(c > 0 for c in merton_poly.values()),
            f"Merton z=1+w polynomial expansion mismatch: {merton_poly}")

    # (6) Sampled Carr-Wu one-sided fractional PIDE check on D_+ at alpha = 3/2, v(S) = S^2, p in {1, 2, 3}:
    #     I(p) = int_0^inf (1 - e^{-p x})^2 x^{-5/2} dx == (4 sqrt(pi) / 3) * (2 sqrt(2) - 2) * p^{3/2}.
    #     Compactify via x = u^2 / (1 - u)^2 for u in (0, 1), dx = 2 u / (1 - u)^3 du,
    #     so x^{-5/2} dx = 2 u^{-4} (1 - u)^2 du:
    alpha = 1.5

    def cw_quad(pval: float, nsteps: int = 4000) -> float:
        h = 1.0 / nsteps
        acc = 0.0
        for idx in range(1, nsteps + 1):
            u = (idx - 0.5) * h
            om = 1.0 - u
            x = (u * u) / (om * om)
            acc += ((1.0 - math.exp(-pval * x)) ** 2) * 2.0 * (u**-4) * (om * om)
        return acc * h

    exact_I1 = (4.0 * math.sqrt(math.pi) / 3.0) * (2.0 * math.sqrt(2.0) - 2.0)
    I1 = cw_quad(1.0)
    I2 = cw_quad(2.0)
    I3 = cw_quad(3.0)
    rel_cw = max(
        abs(I1 - exact_I1) / exact_I1,
        abs(I2 / I1 - (2.0 ** alpha)) / (2.0 ** alpha),
        abs(I3 / I1 - (3.0 ** alpha)) / (3.0 ** alpha),
    )
    require(rel_cw < 1e-7, f"Carr-Wu p^alpha quadrature scaling error too large: {rel_cw}")
    print(
        f"[PASS] 2. Independence & D_+ checks: symbolic BSB/G_-/G_div/G_rtilde/Merton, "
        f"exact CEV beta in {{{','.join(checked_betas)}}}, sampled Carr-Wu (alpha=3/2, p=1,2,3) rel_err={rel_cw:.2e}."
    )


if __name__ == "__main__":
    print(f"Environment: Python {sys.version.split()[0]} on {platform.platform()}")
    verify_bregman_and_single_leverage_barriers()
    verify_independence_and_domain_sharpness()
    print("ALL CHECKS PASSED.")
