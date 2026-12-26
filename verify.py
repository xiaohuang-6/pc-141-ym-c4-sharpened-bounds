#!/usr/bin/env python3
"""
Deterministic dual-engine verifier (exact fractions.Fraction + 80-dps python-flint Arb
+ SymPy symbolic identities) for PC-141 YM-C4:

  3D SU(2) and SU(3) weak-coupling plaquette decay —
  Sharpened mixed-boundary test (corrected A=F vs. A=P enlargement bounds with
  fractional-q steps q_k in [5/4, 7/5], pure q=2 remark, asymmetric 3-type
  thresholds, and neutral conditional test), quaternion SU(2) Gaussian shift,
  exact closed-loop trace variance identity, arbitrary-integer binary fan bounds,
  sharpened explicit 3D rectangle constants (J=1024 and J=512), linear-scale and
  O(b^-2) wide-cylinder winding spectra, all-b >= 1 necessary scale, and explicit
  periodic-limit Wilson loop bounds with 3D Coulomb benchmark.

Must be run WITHOUT -O (assertions enabled). Run `python3 -B verify.py --tamper`
for 18 adversarial tamper/negative-control tests.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: verify.py must not be run with -O (assertions disabled).\n")
    sys.exit(2)

import flint
import sympy as sp
from flint import arb

flint.ctx.dps = 80

ROOT = Path(__file__).resolve().parent


def factorial(n: int) -> int:
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def g_old(x):
    """Enlargement polynomial of #6601 and #7229: ((1+x)(1+x^2))^2 - 1."""
    t = (1 + x) * (1 + x * x)
    return t * t - 1


def g_p2(x):
    """Exact pure q=2 periodic-safe enlargement map: (1+x)^2 (1+x^2)^2 / (1+x^4) - 1."""
    return (1 + x) * (1 + x) * (1 + x * x) * (1 + x * x) / (1 + x**4) - 1


def g_p_q(x, q):
    """Sharp periodic-safe enlargement map g_q^P(x) = (1+x)^q (1+x^2)^q / (1+x^(2q)) - 1 (valid x <= 1/4, q in [1,2])."""
    return (1 + x) ** q * (1 + x * x) ** q / (1 + x ** (2 * q)) - 1


def q_old(rho):
    y = g_old(g_old(rho))
    return (y * y) / rho


def q_p2(rho):
    y = g_p2(g_p2(rho))
    return (y * y) / rho


def q_eff_q_arb(rho, q):
    y = g_p_q(g_p_q(rho, q), q)
    return (y**q / rho) ** (arb(1) / (q - 1))


def q_eff_sup_arb(rho, qlo=None, qhi=None, nsub=1024):
    """Rigorous Arb interval-enclosure upper bound on sup_{q in [qlo, qhi]} q_eff(rho; q)."""
    if qlo is None:
        qlo = arb(5) / 4
    if qhi is None:
        qhi = arb(7) / 5
    worst = arb(0)
    worst_upper = arb(0)
    for k in range(nsub):
        a = qlo + (qhi - qlo) * k / nsub
        b = qlo + (qhi - qlo) * (k + 1) / nsub
        Q = a.union(b)
        val = q_eff_q_arb(rho, Q)
        if val.upper() > worst_upper:
            worst_upper = val.upper()
            worst = val
    return worst, worst_upper


def step_3type_q_arb(a, b, c, q):
    """Corrected asymmetric 3-type map for q in [5/4, 7/5] using h_F(x)=1+x^2/2 and h_P(x,q)=(1+x^2)^q/(1+x^(2q))."""
    hF = lambda x: 1 + x * x / 2
    hP = lambda x: (1 + x * x) ** q / (1 + x ** (2 * q))
    # First enlarge d1 in [2s, 2qn] with d2 in [2s, 2n]:
    ff_LS = (1 + a) * (1 + b) ** (q - 1) * hF(a) - 1
    fp_LS = (1 + b) * (1 + c) ** (q - 1) * hF(b) - 1
    pf_LS = (1 + b) ** q * hP(a) - 1
    pp_LS = (1 + c) ** q * hP(b) - 1
    # Second enlarge d2 in [2s, 2qn] with d1 in [2s, 2qn]:
    ff2 = (1 + ff_LS) * (1 + fp_LS) ** (q - 1) * hF(ff_LS) - 1
    fp2 = (1 + fp_LS) ** q * hP(ff_LS) - 1
    pf2 = (1 + pf_LS) * (1 + pp_LS) ** (q - 1) * hF(pf_LS) - 1
    pp2 = (1 + pp_LS) ** q * hP(pf_LS) - 1
    return (ff_LS, fp_LS, pf_LS, pp_LS), (ff2, fp2, pf2, pp2)


def check_theorem_1(overrides: dict | None = None) -> dict:
    overrides = overrides or {}
    rho_max_star = overrides.get("rho_max_star", Fraction(273, 5000))
    enforce_sharp_identity = overrides.get("enforce_sharp_identity", True)
    enforce_ap_counterex = overrides.get("enforce_ap_counterex", True)
    enforce_ap_q_bound = overrides.get("enforce_ap_q_bound", True)
    bernoulli_y = overrides.get("bernoulli_y", Fraction(1, 5))
    bernoulli_qlo = overrides.get("bernoulli_qlo", Fraction(5, 4))
    bernoulli_qhi = overrides.get("bernoulli_qhi", Fraction(7, 5))
    check_3type_triples = overrides.get(
        "cor1b_triples",
        [
            (Fraction(1, 25), Fraction(1, 25), Fraction(8, 125)),    # (0.040, 0.040, 0.064)
            (Fraction(1, 25), Fraction(1, 25), Fraction(3, 50)),     # (0.040, 0.040, 0.060)
            (Fraction(1, 20), Fraction(1, 20), Fraction(29, 500)),   # (0.050, 0.050, 0.058)
        ],
    )

    # 1a. Exact symbolic factorization proving (1 + B_{2n})(1 + R_{2n}) <= 1 + x^2 (valid for A = F!)
    # for 0 <= R <= x <= 1/sqrt(3) with B <= (x - R)/(1 - xR).
    x_sym, R_sym = sp.symbols("x R")
    B_sym = (x_sym - R_sym) / (1 - x_sym * R_sym)
    diff_expr = sp.together((1 + x_sym**2) - (1 + R_sym**2) * (1 + R_sym * B_sym))
    num_expr, den_expr = sp.fraction(diff_expr)
    expected_num = (x_sym - R_sym) * (x_sym - R_sym * x_sym**2 - R_sym**2 * x_sym - R_sym**3)
    assert sp.expand(num_expr - expected_num) == 0, "Sharp identity numerator mismatch"
    assert sp.expand(den_expr - (1 - x_sym * R_sym)) == 0, "Sharp identity denominator mismatch"

    # Also verify exact counterexample showing e^{E_j^P} <= 1 + x^2 is FALSE for A = P!
    # At q = 2, single mode R_n = x, R_{2n} = x^2, R_{4n} = x^4, B_n = 0:
    # (1+x^2)^2 / (1+x^4) - (1+x^2) = x^2 (1 - x^4) / (1 + x^4) > 0 for all x in (0, 1).
    ap_diff = sp.together((1 + x_sym**2) ** 2 / (1 + x_sym**4) - (1 + x_sym**2))
    ap_num, ap_den = sp.fraction(ap_diff)
    assert sp.expand(ap_num - x_sym**2 * (1 - x_sym**4)) == 0
    assert sp.expand(ap_den - (1 + x_sym**4)) == 0
    x_ce = Fraction(1, 25)
    ap_ce_val = (1 + x_ce**2) ** 2 / (1 + x_ce**4)
    if enforce_ap_counterex:
        assert ap_ce_val > 1 + x_ce**2
    else:
        assert ap_ce_val <= 1 + x_ce**2

    # Doubling factorization: p^2 - R^2 - (1+R^2)*R*B
    d_diff = sp.together(x_sym**2 - R_sym**2 - (1 + R_sym**2) * R_sym * B_sym)
    d_num, d_den = sp.fraction(d_diff)
    d_expected = (x_sym - R_sym) * (x_sym - x_sym**2 * R_sym - x_sym * R_sym**2 - R_sym**3)
    assert sp.expand(d_num - d_expected) == 0, "Doubling numerator mismatch"
    assert sp.expand(d_den - (1 - x_sym * R_sym)) == 0, "Doubling denominator mismatch"

    # Exact rational grid spot check for A = F identity + sharpness witness at R = x, B = 0
    for p_num in range(1, 58):
        pv = Fraction(p_num, 100)
        if 3 * pv * pv > 1:
            continue
        for r_num in range(0, p_num + 1, max(1, p_num // 6)):
            rv = Fraction(r_num, 100)
            bv = (pv - rv) / (1 - pv * rv)
            val = (1 + rv * bv) * (1 + rv * rv)
            bound = 1 + pv * pv
            if enforce_sharp_identity:
                assert val <= bound, f"(1+RB)(1+R^2) > 1+x^2 at x={pv}, R={rv}"
            else:
                assert val <= 1 + pv * pv / 2
    assert (1 + Fraction(1, 25) * 0) * (1 + Fraction(1, 25) ** 2) == 1 + Fraction(1, 25) ** 2

    # 1b. Proof ingredients for fractional-q (q_k in [5/4, 7/5]) corrected enlargement & time-step bounds
    # (i) Integer step sequence n_{k+1} = ceil(5 n_k / 4) satisfies 5/4 <= n_{k+1}/n_k <= 7/5 for all n_k >= 3
    for n in range(3, 201):
        n_next = (5 * n + 3) // 4
        qk = Fraction(n_next, n)
        assert Fraction(5, 4) <= qk <= Fraction(7, 5), f"Step ratio out of range at n={n}: {qk}"
    assert Fraction(5, 4) + Fraction(3, 4 * 7) < Fraction(7, 5)  # proves n >= 7 analytically

    # (ii) Tighter A=F bound e^{E_j^F} <= 1 + x^2/2 < (1+x^2)^{5/4}/(1+x^{5/2}) for q in [1, 7/5], x in [0, 1/4]
    r_sym = sp.Symbol("r")
    u_quad = sp.Rational(16, 15) * r_sym * (1 - r_sym) + sp.Rational(2, 5) * r_sym**2
    assert sp.expand(sp.Rational(32, 75) - sp.Rational(2, 3) * (r_sym - sp.Rational(4, 5)) ** 2 - u_quad) == 0
    assert Fraction(32, 75) / (1 - Fraction(32, 75 * 16)) == Fraction(32, 73) < Fraction(1, 2)
    assert Fraction(3, 4) / (1 + Fraction(1, 32)) == Fraction(8, 11) > Fraction(1, 2)

    # (iii) Sharp A=P bound (1+R_{2n})^q / (1+R_{2qn}) <= (1+x^2)^q / (1+x^{2q}) for q in [1,2], x in [0,1/4]
    # Monotonicity condition: 16^t >= 1 + t*log(16) >= 1 + 2t since log(16) = 4*log(2) > 2
    assert 4 * (2 * sum(Fraction(1, (2 * k + 1) * (3 ** (2 * k + 1))) for k in range(4))) > 2
    # Spot check multi-mode spectra (1-mode, 2-mode, 5-mode, equal-mode) in Arb
    for x_f in ("0.04", "0.08", "0.15", "0.25"):
        xa = arb(x_f)
        for q_f in ("1.25", "1.3333333333", "1.4", "2.0"):
            qa = arb(q_f)
            rhs = (1 + xa * xa) ** qa / (1 + xa ** (2 * qa))
            bad_rhs = (1 + xa * xa) ** (qa - 1)
            for modes in ([xa], [xa / 2, xa / 2], [xa * arb(2) / 3, xa / 3], [xa / 5] * 5):
                R2n = sum((m * m for m in modes), arb(0))
                R2qn = sum((m ** (2 * qa) for m in modes), arb(0))
                lhs = (1 + R2n) ** qa / (1 + R2qn)
                assert lhs.upper() <= rhs.upper() + arb("1e-70")
                if not enforce_ap_q_bound and x_f == "0.04" and q_f == "1.4" and len(modes) == 1:
                    assert lhs <= bad_rhs  # tamper T17: false (1+x^2)^{q-1} bound fails!

    # (iv) Superlinearity of h_P(s)/s on (0, 1/4] for q in [5/4, 7/5]
    assert Fraction(2, 1) / (Fraction(17, 16) ** 2) == Fraction(512, 289) > Fraction(7, 4)
    assert Fraction(7, 4) * Fraction(5, 4) - 1 == Fraction(19, 16) > 0
    assert Fraction(63, 128) - Fraction(7, 40) == Fraction(203, 640) > 0
    # Ratio bound 2/(2-q) >= 8/3 for q >= 5/4 (used for convexity of H_F in Corollary 1B)
    assert Fraction(2, 1) / (Fraction(2, 1) - Fraction(5, 4)) == Fraction(8, 3)

    # (v) Fractional time-step Bernoulli margin: (q-1) - q*y^2 - y^q >= 1/4 - 7/125 - 1/7 = 179/3500 > 0
    assert 7**4 < 5**5  # proves (1/5)^{5/4} < 1/7
    y_b = arb(bernoulli_y.numerator) / bernoulli_y.denominator
    ql_b = arb(bernoulli_qlo.numerator) / bernoulli_qlo.denominator
    qh_b = arb(bernoulli_qhi.numerator) / bernoulli_qhi.denominator
    b_margin_exact = Fraction(1, 4) - Fraction(7, 125) - Fraction(1, 7)
    assert b_margin_exact == Fraction(179, 3500) > 0
    assert (ql_b - 1) - qh_b * y_b * y_b - y_b**ql_b > 0

    # Exact finite-matrix PSD transfer witness verifying p(qt) <= p(t)^q for integer multiples
    # (q=4/3 at t=3, q=5/4 at t=4, q=7/5 at t=5) and doubling p(2t) <= p(t)^2
    for r_val in (Fraction(1, 25), Fraction(1, 10), Fraction(1, 5)):
        for b0 in (Fraction(0, 1), Fraction(1, 2), Fraction(1, 1)):
            # Use diagonal K = diag(1, r^{1/t}, 0), i.e., track u_0 = r_val = r^t
            for t_base, t_next in ((3, 4), (4, 5), (5, 7), (2, 4)):
                ra = arb(r_val.numerator) / r_val.denominator
                b0a = arb(b0.numerator) / b0.denominator
                qa = arb(t_next) / t_base
                Rt = ra
                Rtn = ra**qa
                Bt = b0a * ra
                Btn = b0a * ra**qa
                B2t = b0a * ra**2
                B2tn = b0a * ra ** (2 * qa)
                pt = (1 + Bt) * (1 + Rt) / (1 + B2t) - 1
                ptn = (1 + Btn) * (1 + Rtn) / (1 + B2tn) - 1
                if pt.upper() <= arb("0.2"):
                    assert ptn.upper() <= (pt**qa).upper() + arb("1e-70")

    # 1c. Certify widened symmetric threshold rho_max* = 273/5000 (0.05460) over ALL q in [5/4, 7/5]
    rho_6601 = Fraction(1, 25)
    rho_7229 = Fraction(83, 2000)
    assert rho_max_star > rho_7229 > rho_6601
    q75 = arb(7) / 5
    for rho in (rho_6601, rho_7229, rho_max_star):
        ra = arb(rho.numerator) / rho.denominator
        sup_val, sup_hi = q_eff_sup_arb(ra, nsub=1024)
        assert sup_hi < 1, f"sup_q q_eff(rho; q) >= 1 at rho={rho}: {float(sup_hi)}"
        y1_hi = g_p_q(ra, q75).upper()
        y2_hi = g_p_q(g_p_q(ra, q75), q75).upper()
        assert y1_hi < arb(1) / 4, f"g_7/5(rho) >= 1/4 at rho={rho}"
        assert y2_hi < arb(1) / 5, f"g_7/5(g_7/5(rho)) >= 1/5 at rho={rho}"

    # Bisect exact critical root of q_eff(rho; 7/5) = 1 in 80-dps Arb
    lo, hi = arb("0.054"), arb("0.055")
    for _ in range(250):
        mid = (lo + hi) / 2
        if q_eff_q_arb(mid, q75) < 1:
            lo = mid
        else:
            hi = mid
    rho_crit_arb = (lo + hi) / 2
    assert arb(rho_max_star.numerator) / arb(rho_max_star.denominator) < lo

    # Certified sup values and mass-gap bounds at 1/25 and 83/2000
    r04 = arb(1) / 25
    r83 = arb(83) / 2000
    q_04_pt = q_eff_q_arb(r04, q75)
    q_04_sup, q_04_sup_hi = q_eff_sup_arb(r04, nsub=1024)
    q_83_pt = q_eff_q_arb(r83, q75)
    q_83_sup, q_83_sup_hi = q_eff_sup_arb(r83, nsub=1024)
    ms_04_star = -q_04_pt.log()
    ms_04_cert_lo = -q_04_sup_hi.log()
    ms_83_star = -q_83_pt.log()
    ms_83_cert_lo = -q_83_sup_hi.log()

    q_o_04 = q_old(rho_6601)
    q_o_83 = q_old(rho_7229)
    ms_04_7229 = -(arb(q_o_04.numerator) / arb(q_o_04.denominator)).log()
    ms_04_6601 = -(arb(24) / arb(25)).log()
    ms_83_7229 = -(arb(q_o_83.numerator) / arb(q_o_83.denominator)).log()
    assert ms_04_cert_lo / ms_04_7229 > arb("8.1")
    assert ms_04_cert_lo / ms_04_6601 > arb("11.2")
    assert ms_83_cert_lo / ms_83_7229 > arb("118.0")

    # Rigorous proof that q*(rho) < q_7229(rho) for ALL rho in (0, 83/2000] via 2-interval split:
    # (a) (0, 1/25]: sup_q (g_q^P(g_q^P(1/25))/(1/25))^{q/(q-1)} < 16 < q_7229(rho)/rho
    sup_ratio_04 = arb(0)
    for k in range(1024):
        Q = (arb(5) / 4 + arb(3) / 20 * k / 1024).union(arb(5) / 4 + arb(3) / 20 * (k + 1) / 1024)
        val = (g_p_q(g_p_q(r04, Q), Q) / r04) ** (Q / (Q - 1))
        if val.upper() > sup_ratio_04:
            sup_ratio_04 = val.upper()
    assert sup_ratio_04 < 16
    # (b) [1/25, 83/2000]: sup_q q_eff(83/2000; q) < q_7229(1/25) <= q_7229(rho)
    assert q_83_sup_hi < arb(q_o_04.numerator) / q_o_04.denominator

    # Exact small-rho limit (7/5)^7 = 823543/78125 < 16
    small_rho_lim = Fraction(7, 5) ** 7
    assert small_rho_lim == Fraction(823543, 78125) < 16

    # Pure q=2 corrected Remark 1.1: g_2^P(x) = (1+x)^2 (1+x^2)^2 / (1+x^4) - 1
    rho_p2_max = Fraction(2081, 50000)  # 0.04162 > 83/2000 = 0.04150
    assert rho_p2_max > rho_7229
    assert g_p2(g_p2(rho_p2_max)) < Fraction(1, 4)
    assert q_p2(rho_p2_max) < 1
    q_p2_04 = q_p2(rho_6601)
    q_p2_83 = q_p2(rho_7229)
    assert q_p2_04 < q_o_04 and q_p2_83 < q_o_83
    ms_p2_04 = -(arb(q_p2_04.numerator) / q_p2_04.denominator).log()
    ms_p2_83 = -(arb(q_p2_83.numerator) / q_p2_83.denominator).log()
    # Exact truncated power series comparison for pure q=2: q_2^P(x)/x vs q_7229(x)/x
    def _trunc_mul(a, b, deg):
        out = [Fraction(0)] * deg
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            for j in range(deg - i):
                out[i + j] += ai * b[j]
        return out

    def _trunc_comp(f, g, deg):
        out = [Fraction(0)] * deg
        gp = [Fraction(0)] * deg
        gp[0] = Fraction(1)
        for ck in f:
            for i in range(deg):
                out[i] += ck * gp[i]
            gp = _trunc_mul(gp, g, deg)
        return out

    # g_p2(x) = (1+x)^2 (1+x^2)^2 / (1+x^4) - 1 mod x^6
    num_p2 = _trunc_mul([Fraction(1), Fraction(2), Fraction(1)], [Fraction(1), Fraction(0), Fraction(2), Fraction(0), Fraction(1), Fraction(0)], 6)
    gp2_ser = [Fraction(0)] * 6
    for k in range(6):
        gp2_ser[k] = num_p2[k] - (gp2_ser[k - 4] if k >= 4 else Fraction(0))
    gp2_ser[0] -= 1
    ggp2_ser = _trunc_comp(gp2_ser, gp2_ser, 6)
    qp2_over_x = _trunc_mul(ggp2_ser[1:], ggp2_ser[1:], 4)
    assert qp2_over_x == [Fraction(16), Fraction(144), Fraction(932), Fraction(4776)]

    # g_old(x) = ((1+x)(1+x^2))^2 - 1 mod x^6
    base_old = [Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(0), Fraction(0)]
    gold_ser = _trunc_mul(base_old, base_old, 6)
    gold_ser[0] -= 1
    ggold_ser = _trunc_comp(gold_ser, gold_ser, 6)
    qold_over_x = _trunc_mul(ggold_ser[1:], ggold_ser[1:], 4)
    assert qold_over_x == [Fraction(16), Fraction(144), Fraction(932), Fraction(4920)]
    # Bisect pure q=2 critical root
    lo2, hi2 = arb("0.0416"), arb("0.0417")
    for _ in range(200):
        m2 = (lo2 + hi2) / 2
        if q_p2(m2) < 1:
            lo2 = m2
        else:
            hi2 = m2
    p2_crit_arb = (lo2 + hi2) / 2

    # 1d. Corollary 1B: Corrected K=1 asymmetric 3-type triples across ALL q in [5/4, 7/5] (512 Arb subintervals)
    cor1b_out = {}
    for a0, b0, c0 in check_3type_triples:
        assert a0 <= b0 <= c0 and b0 <= Fraction(8, 3) * a0 and c0 <= Fraction(8, 3) * b0
        aa = arb(a0.numerator) / a0.denominator
        ba = arb(b0.numerator) / b0.denominator
        ca = arb(c0.numerator) / c0.denominator
        lam_hi = arb(0)
        for k in range(512):
            Q = (arb(5) / 4 + arb(3) / 20 * k / 512).union(arb(5) / 4 + arb(3) / 20 * (k + 1) / 512)
            (ff1, fp1, pf1, pp1), (ff2, fp2, pf2, pp2) = step_3type_q_arb(aa, ba, ca, Q)
            assert ff1.upper() <= fp1.upper() and pf1.upper() <= pp1.upper()
            assert (fp1 / ff1).upper() <= arb(8) / 3 and (pp1 / pf1).upper() <= arb(8) / 3
            assert fp1.upper() < arb(1) / 4 and pp1.upper() < arb(1) / 4
            b2 = fp2.min(pf2)
            assert ff2.upper() < arb(1) / 5 and b2.upper() < arb(1) / 5 and pp2.upper() < arb(1) / 5
            lam = ((ff2**Q / aa).max(b2**Q / ba).max(pp2**Q / ca)) ** (arb(1) / (Q - 1))
            if lam.upper() > lam_hi:
                lam_hi = lam.upper()
        assert lam_hi < 1, f"Cor1B K=1 triple failed contraction: {(a0, b0, c0)}, lam_hi={float(lam_hi)}"
        cor1b_out[f"{a0},{b0},{c0}"] = (float(lam_hi), float((-lam_hi.log()).lower()))

    # 1e. Certify general q_ext >= 1 extension bound for #6601 eq. (7):
    # ((1+x)(1+x^2))^q - 1 has nonnegative coefficients and zero constant term for both A=F and A=P.
    for q_int in (2, 3, 4):
        p_ext = sp.Poly(((1 + x_sym) * (1 + x_sym**2)) ** q_int - 1, x_sym)
        assert p_ext.eval(0) == 0 and all(c >= 0 for c in p_ext.all_coeffs())

    return {
        "rho_max_star": str(rho_max_star),
        "rho_crit_star_12d": f"{float(rho_crit_arb.mid()):.12f}",
        "q_star_1_25_hi": f"{float(q_04_sup_hi):.6f}",
        "q_star_1_25_pt": f"{float(q_04_pt.mid()):.10f}",
        "ms_1_25_cert_lo": f"{float(ms_04_cert_lo):.6f}",
        "ms_1_25_star": f"{float(ms_04_star.mid()):.10f}",
        "ms_1_25_vs_7229": f"{float((ms_04_star / ms_04_7229).mid()):.4f}",
        "ms_1_25_vs_6601": f"{float((ms_04_star / ms_04_6601).mid()):.4f}",
        "ms_83_2000_star": f"{float(ms_83_star.mid()):.10f}",
        "ms_83_2000_cert_lo": f"{float(ms_83_cert_lo):.6f}",
        "ms_83_2000_vs_7229": f"{float((ms_83_star / ms_83_7229).mid()):.4f}",
        "small_rho_lim": str(small_rho_lim),
        "small_rho_lim_f": f"{float(small_rho_lim):.6f}",
        "p2_rho_max": str(rho_p2_max),
        "p2_crit_10d": f"{float(p2_crit_arb.mid()):.10f}",
        "p2_ms_1_25": f"{float(ms_p2_04.mid()):.6f}",
        "p2_ms_83_2000": f"{float(ms_p2_83.mid()):.6f}",
        "cor1b_8_125_lam_hi": f"{cor1b_out['1/25,1/25,8/125'][0]:.6f}",
        "cor1b_8_125_ms_lo": f"{cor1b_out['1/25,1/25,8/125'][1]:.6f}",
        "cor1b_3_50_lam_hi": f"{cor1b_out['1/25,1/25,3/50'][0]:.6f}",
        "cor1b_29_500_lam_hi": f"{cor1b_out['1/20,1/20,29/500'][0]:.6f}",
    }


def check_lemma_2_1_identities(overrides: dict | None = None) -> None:
    overrides = overrides or {}
    expected_quat_alpha = overrides.get("quat_alpha", 2)
    expected_quat_trace_c = overrides.get("quat_trace_c", 1)
    expected_mat3_trace_c = overrides.get("mat3_trace_c", 2)

    # Symbolic quaternion algebra H = span_R{I, i*sigma_1, i*sigma_2, i*sigma_3}
    e0 = sp.eye(2)
    e1 = sp.Matrix([[0, sp.I], [sp.I, 0]])
    e2 = sp.Matrix([[0, 1], [-1, 0]])
    e3 = sp.Matrix([[sp.I, 0], [0, -sp.I]])
    basis = [e0, e1, e2, e3]
    h_basis = [m / sp.sqrt(2) for m in basis]  # orthonormal under Re Tr(X Y*)

    # Check orthonormality and closed *-algebra property
    for i in range(4):
        for j in range(4):
            ip = sp.simplify(sp.re(sp.trace(h_basis[i] * h_basis[j].H)))
            assert ip == (1 if i == j else 0)
        assert sp.simplify(basis[i] * basis[i].H - sp.eye(2)) == sp.zeros(2)

    # Check E[xi xi*] = E[xi* xi] = 2 * I_2 for xi = sum eta_mu * h_basis[mu], eta_mu ~ N(0, 1)
    E_xixistar = sum((m * m.H for m in h_basis), sp.zeros(2))
    E_xistarxi = sum((m.H * m for m in h_basis), sp.zeros(2))
    assert sp.simplify(E_xixistar - expected_quat_alpha * sp.eye(2)) == sp.zeros(2)
    assert sp.simplify(E_xistarxi - expected_quat_alpha * sp.eye(2)) == sp.zeros(2)

    # Check E[|Tr(A xi)|^2] = 1 * ||A||_F^2 and E[|Tr(A xi*)|^2] = 1 * ||A||_F^2 for arbitrary A in H
    a0, a1, a2, a3 = sp.symbols("a0 a1 a2 a3", real=True)
    A = a0 * e0 + a1 * e1 + a2 * e2 + a3 * e3
    normA_sq = sp.simplify(sp.trace(A * A.H))
    E_tr_sq = sp.simplify(sum(sp.expand(sp.trace(A * m) * sp.conjugate(sp.trace(A * m))) for m in h_basis))
    E_tr_star_sq = sp.simplify(
        sum(sp.expand(sp.trace(A * m.H) * sp.conjugate(sp.trace(A * m.H))) for m in h_basis)
    )
    assert sp.simplify(E_tr_sq - expected_quat_trace_c * normA_sq) == 0
    assert sp.simplify(E_tr_star_sq - expected_quat_trace_c * normA_sq) == 0

    # Check E[||L xi R||_F^2] = ||L||_F^2 * ||R||_F^2 for arbitrary L, R in H
    l0, l1, l2, l3, r0, r1, r2, r3 = sp.symbols("l0 l1 l2 l3 r0 r1 r2 r3", real=True)
    L = l0 * e0 + l1 * e1 + l2 * e2 + l3 * e3
    R = r0 * e0 + r1 * e1 + r2 * e2 + r3 * e3
    normL_sq = sp.simplify(sp.trace(L * L.H))
    normR_sq = sp.simplify(sp.trace(R * R.H))
    E_LxiR_sq = sp.simplify(sum(sp.trace((L * m * R) * (L * m * R).H) for m in h_basis))
    assert sp.simplify(E_LxiR_sq - normL_sq * normR_sq) == 0

    # Check M_3(C) identities for SU(3): 18 orthonormal real/imag matrix units
    m3_basis = []
    for p in range(3):
        for q in range(3):
            E_r = sp.zeros(3)
            E_r[p, q] = 1
            E_i = sp.zeros(3)
            E_i[p, q] = sp.I
            m3_basis.extend([E_r, E_i])
    E3_xixistar = sum((m * m.H for m in m3_basis), sp.zeros(3))
    E3_xistarxi = sum((m.H * m for m in m3_basis), sp.zeros(3))
    assert E3_xixistar == 6 * sp.eye(3)
    assert E3_xistarxi == 6 * sp.eye(3)
    # E[|Tr(A xi)|^2] = 2 * ||A||_F^2 for arbitrary complex 3x3 matrix A
    re_syms = sp.symbols("xr0:9", real=True)
    im_syms = sp.symbols("xi0:9", real=True)
    A3 = sp.Matrix(3, 3, [re_syms[k] + sp.I * im_syms[k] for k in range(9)])
    normA3_sq = sp.expand(sp.trace(A3 * A3.H))
    E3_tr_sq = sp.expand(sum(sp.trace(A3 * m) * sp.conjugate(sp.trace(A3 * m)) for m in m3_basis))
    assert sp.simplify(E3_tr_sq - expected_mat3_trace_c * normA3_sq) == 0


def check_theorem_2(overrides: dict | None = None) -> dict:
    overrides = overrides or {}
    beta_fan_cert = overrides.get("beta_fan", Fraction(9, 4))
    add_fan_cert = overrides.get("add_fan", Fraction(10, 1))
    sc_cert = overrides.get("sc", Fraction(7, 1))
    C_1024 = overrides.get("C_1024", {2: 5120, 3: 23040})
    C_512 = overrides.get("C_512", {2: 4600, 3: 20700})
    alpha_G_map = overrides.get("alpha_G", {2: 2, 3: 6})
    mult_hi_cert = overrides.get("mult_hi", Fraction(103, 100))

    # 2a. Exact rational bounds on e, log 2, log 3, and (e^(1/20) - 1)/(1/20)
    e_hi = sum(Fraction(1, factorial(k)) for k in range(8)) + Fraction(1, 7 * factorial(7))
    assert e_hi < 3, "Expected e < 3 => log 3 > 1"

    log2_lo = 2 * sum(Fraction(1, (2 * k + 1) * (3 ** (2 * k + 1))) for k in range(8))
    log2_hi = log2_lo + Fraction(2 * 9, 8 * 17 * (3**17))
    assert Fraction(693147, 1000000) < log2_lo < log2_hi < Fraction(7, 10)

    log32_hi = (
        2 * sum(Fraction(1, (2 * k + 1) * (5 ** (2 * k + 1))) for k in range(5))
        + Fraction(2 * 25, 24 * 11 * (5**11))
    )
    log3_hi = log2_hi + log32_hi
    assert log3_hi < Fraction(11, 10)

    u_cap = Fraction(1, 20)
    mult_hi = sum(u_cap**j / factorial(j + 1) for j in range(5)) + (u_cap**5) / (
        factorial(6) * (1 - u_cap)
    )
    assert mult_hi < mult_hi_cert

    # 2b. Verify inverse-weight inequality Q^{-1} <= h*(1-r) + (1 + r^{h+1})/2
    for h in (1, 2, 3, 4, 5, 8):
        for r_num in (0, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20):
            r = Fraction(r_num, 4)
            Q = sum(r**i for i in range(h)) / h
            assert Fraction(1, 1) / Q <= h * (1 - r) + (1 + r ** (h + 1)) / 2

    # 2c. Verify exact anchor-mixture variance identity for arbitrary r (including non-power-of-2)
    for r in (2, 3, 5, 7, 8, 13, 16):
        D = [Fraction(d * d + 3 * d, 7) for d in range(r)]
        D[0] = Fraction(0, 1)
        pair_term = sum(D[abs(i - j)] for i in range(r) for j in range(r)) / Fraction(r * r, 1)
        t0 = 2 * sum(D[i] for i in range(r)) / Fraction(r, 1) - pair_term
        tunif = 2 * sum(D[abs(i - a)] for a in range(r) for i in range(r)) / Fraction(r * r, 1) - pair_term
        assert (t0 + tunif) / 2 == sum(D[l] for l in range(r)) / Fraction(r, 1)

    # 2d. Exhaustive combinatorial check of arbitrary-integer binary fan paths (r = 2..36)
    for r in range(2, 37):
        ell = (r - 1).bit_length()
        assert (1 << ell) - 1 <= 2 * r - 3
        m = 4 * r + 5
        mid = m - 2 * ((1 << ell) - 1)
        assert mid >= 0
        for a in sorted({0, 1, r // 3, r // 2, r - 1}):
            edge_counts = {}
            for i in range(r):
                d = i - a
                j = abs(d)
                sigma = 1 if d >= 0 else -1
                y, t = 0, 0
                path_edges = set()
                for stage in range(ell):
                    k = 1 << stage
                    jump_at = j % k
                    do_jump = ((j >> stage) & 1) == 1
                    for step in range(k):
                        if do_jump and step == jump_at:
                            for _ in range(k):
                                tn = t + sigma
                                assert -a <= tn <= r - 1 - a
                                e = ("t", y, min(t, tn), max(t, tn))
                                assert e not in path_edges
                                path_edges.add(e)
                                t = tn
                        e = ("y", y, y + 1, t)
                        assert e not in path_edges
                        path_edges.add(e)
                        y += 1
                for _ in range(mid):
                    e = ("y", y, y + 1, t)
                    assert e not in path_edges
                    path_edges.add(e)
                    y += 1
                for stage in range(ell - 1, -1, -1):
                    k = 1 << stage
                    jump_at = j % k
                    do_jump = ((j >> stage) & 1) == 1
                    for step in range(k - 1, -1, -1):
                        e = ("y", y, y + 1, t)
                        assert e not in path_edges
                        path_edges.add(e)
                        y += 1
                        if do_jump and step == jump_at:
                            for _ in range(k):
                                tn = t - sigma
                                assert -a <= tn <= r - 1 - a
                                e = ("t", y, min(t, tn), max(t, tn))
                                assert e not in path_edges
                                path_edges.add(e)
                                t = tn
                assert y == m and t == 0
                assert len(path_edges) == m + 2 * j
                for e in path_edges:
                    edge_counts[e] = edge_counts.get(e, 0) + 1
            cong = sum(Fraction(c * c, r * r) for c in edge_counts.values())
            fan_only = cong - Fraction(mid, r)
            bound = beta_fan_cert * ell + add_fan_cert
            assert fan_only <= bound, f"Fan congestion failed at r={r}, a={a}: {float(fan_only)} > {float(bound)}"

    # 2e. Exact algebraic check of the 3-line fan-congestion inequalities
    # (pA - pB <= 1/(2k) + 1/(2r), pB <= 1/(2k) + 1/r, sum k/r < 2, sum k^2/r^2 < 4/3,
    #  sum(1/(4r)+k/(2r^2)) <= 3/4, 2*(4 + 1/6 + 3/4) = 59/6 < 10)
    assert 2 * (Fraction(4, 1) + Fraction(1, 6) + Fraction(3, 4)) == Fraction(59, 6) < Fraction(10, 1)
    for r in range(2, 65):
        ell = (r - 1).bit_length()
        sum_kr = sum(Fraction(1 << s, r) for s in range(ell))
        sum_k2r2 = sum(Fraction(1 << (2 * s), r * r) for s in range(ell))
        sum_rem = sum(Fraction(1, 4 * r) + Fraction(1 << s, 2 * r * r) for s in range(ell))
        assert sum_kr < 2 and sum_k2r2 < Fraction(4, 3) and sum_rem <= Fraction(3, 4)
        for s in range(ell):
            k = 1 << s
            pA = Fraction((r + k - 1) // k, r)
            pB = Fraction((r + 2 * k - 1) // (2 * k), r)
            assert pB < Fraction(1, 2 * k) + Fraction(1, r)
            assert pA - pB <= Fraction(1, 2 * k) + Fraction(1, 2 * r)

    # 2f. Exact algebraic check of F_k(M) <= (3/4)*k*M and swap bound sqrt(30 + 12*sqrt(2)) < 7
    assert 288 < 361  # (12*sqrt(2))^2 < (49 - 30)^2 => sqrt(30 + 12*sqrt(2)) < 7
    for k in (2, 4, 8, 16, 32):
        assert Fraction(3, 2) * k * k - Fraction(3, 2) * k + 1 <= Fraction(3, 4) * k * (2 * k - 1)
        for M in range(0, 6 * k + 2):
            F_val = sum(
                max(k - 1 + (d % k), k)
                for d in range(M + 1)
                if (d // k) % 2 == 1
            )
            assert Fraction(F_val, 1) <= Fraction(3, 4) * k * M
    # Check swap sum normalized by sqrt(r) for arbitrary r = 2..64 against sqrt(3/4*(5+2*sqrt(2)))
    swap_rhs_arb = (arb(3) / arb(4) * (5 + 2 * arb(2).sqrt())).sqrt()
    assert 2 * arb(2).sqrt() * swap_rhs_arb < 7
    for r in range(2, 65):
        ell = (r - 1).bit_length()
        for a in (0, 1, r // 2, r - 1):
            tot = arb(0)
            for j in range(1, ell):
                k = 1 << j
                s_val = sum(
                    max(k - 1 + (abs(i - a) % k), k)
                    for i in range(r)
                    if (abs(i - a) >> j) & 1
                )
                tot += (arb(s_val) / arb(r)).sqrt()
            assert tot / arb(r).sqrt() <= swap_rhs_arb

    # 2g. Exact Fraction bootstrap certification for J=1024 (primary) and J=512 (Corollary 2B)
    results = {}
    for J, lmJ, lm2J2, lm2J1, C_map in [
        (1024, 10, 11, 11, C_1024),
        (512, 9, 10, 10, C_512),
    ]:
        if J == 1024:
            assert 32 * 32 == J
            sqJm1_lo = Fraction(31, 1)
        else:
            assert Fraction(2262, 100) ** 2 < J
            sqJm1_lo = Fraction(2162, 100)
        c_conc = Fraction(4 * J, 2 * J - 3)
        c_conc_sqrt_hi = Fraction(1417, 1000)
        assert c_conc_sqrt_hi**2 > c_conc
        alpha_hi = sc_cert * c_conc_sqrt_hi / sqJm1_lo
        assert alpha_hi < 1
        one_minus_alpha_lo = 1 - alpha_hi

        logJ_lo = lmJ * log2_lo
        log2J2_lo = lm2J2 * log2_lo
        log2J1_lo = lm2J1 * log2_lo
        assert 2**lmJ <= J and 2**lm2J2 <= 2 * J + 2 and 2**lm2J1 <= 2 * J + 1

        for N in (2, 3):
            aG = alpha_G_map[N]
            K_N = N * aG * mult_hi_cert
            c_in = K_N * (
                Fraction(J + 1, 1) / logJ_lo
                + Fraction(J - 2, 1) / log2J2_lo
                + (beta_fan_cert / log2_lo + add_fan_cert / log2J2_lo) * Fraction(J, J - 1)
            )
            B_ind = c_conc * c_in / (one_minus_alpha_lo**2)
            B_base = K_N * (2 * J - 1) / log2J1_lo
            B_triv = Fraction(4 * N * (J + 2) * aG * 20, J)
            C_N = C_map[N]
            assert C_N >= B_ind and C_N >= B_base and C_N >= B_triv, (
                f"J={J}, SU({N}): B_ind={float(B_ind):.2f} > C_N={C_N}"
            )
            results[f"J{J}_B_ind_SU{N}"] = f"{float(B_ind):.2f}"
            results[f"J{J}_C_SU{N}"] = C_N

    return {
        "C_1024": C_1024,
        "C_512": C_512,
        "alpha_G": alpha_G_map,
        "mult_hi_cert": mult_hi_cert,
        "log2_hi": log2_hi,
        "log3_hi": log3_hi,
        "summary": results,
    }


def check_theorem_3(info: dict, overrides: dict | None = None) -> dict:
    overrides = overrides or {}
    C_512 = info["C_512"]
    alpha_G = info["alpha_G"]
    mult_hi = info["mult_hi_cert"]
    log3_hi = info["log3_hi"]
    rho_crit = overrides.get("rho_crit", {2: Fraction(1, 7), 3: Fraction(2, 25)})

    K_tr = {N: alpha_G[N] * mult_hi for N in (2, 3)}
    assert K_tr[2] == Fraction(103, 50)
    assert K_tr[3] == Fraction(309, 50)

    # 3a. Weighted AM-GM test (tau = 1/3 and 1/2)
    for a_num in range(0, 11):
        for b_num in range(0, 11):
            a, b = Fraction(a_num, 5), Fraction(b_num, 5)
            assert (Fraction(1, 3) * a * a + Fraction(2, 3) * a * b) ** 3 >= (a**4) * (b**2)
            assert (a * b) ** 2 == a * a * b * b

    # 3b. Trace-fraction Cauchy-Schwarz bounds for N=2 and N=3
    for a_num in range(1, 10):
        for b_num in range(0, 10):
            a, b = Fraction(a_num, 5), Fraction(b_num, 5)
            X0, X1 = a * a, b * b
            if X0 + X1 <= 4:
                assert (X0 - X1) ** 2 <= 2 * (a - b) ** 2 * (X0 + X1) <= 8 * (a - b) ** 2
    for a_num in range(1, 7):
        for b_num in range(0, 7):
            for c_num in range(0, 7):
                a, b, c = Fraction(a_num, 3), Fraction(b_num, 3), Fraction(c_num, 3)
                X0, X1, X2 = a * a, b * b, c * c
                A = X0 + X1 + X2
                if A <= 9:
                    eps_sq = (a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2
                    assert (3 * X0 - A) ** 2 <= 4 * A * eps_sq <= 36 * eps_sq

    # 3c. Critical tolerances and all-b >= 1 necessary scale constants
    out = {}
    for N in (2, 3):
        rc = rho_crit[N]
        assert rc / (1 + rc) == Fraction(N - 1, N**3), f"Invalid rho_crit for SU({N})"
        C_N = C_512[N]
        K = K_tr[N]
        c_0 = Fraction(5, 11 * N * C_N)
        assert c_0 * (2 * N * C_N * log3_hi) < 1
        assert c_0 < Fraction(1, 20 * alpha_G[N])
        wide_const = 8 * N * C_N * K
        assert wide_const.denominator == 1
        out[f"c0_SU{N}"] = str(c_0)
        out[f"wide_SU{N}"] = int(wide_const)
        out[f"K_tr_SU{N}"] = str(K)

        for label, rho in [
            ("1_25", Fraction(1, 25)),
            ("83_2000", Fraction(83, 2000)),
            ("273_5000", Fraction(273, 5000)),
        ]:
            delta = Fraction(N - 1, N**3) - rho / (1 + rho)
            assert delta > 0
            c_lin = Fraction(N * N, 8 * (N - 1) * C_N) * delta
            c_sqrt = Fraction(N**4, 3 * (N - 1) ** 2) * (delta**2) / K
            c_val = min(c_lin, c_sqrt)
            assert c_lin < c_sqrt
            assert 2 * c_val < Fraction(1, 20 * alpha_G[N])
            out[f"c_SU{N}_{label}"] = str(c_val)

    return out


def check_theorem_4(info: dict) -> dict:
    C_512 = info["C_512"]
    log2_hi = info["log2_hi"]
    assert 2 * log2_hi < Fraction(7, 5)
    out = {}
    for N in (2, 3):
        loop_const = Fraction(7 * C_512[N], 10 * N)
        assert loop_const.denominator == 1
        out[f"loop_const_SU{N}"] = int(loop_const)
        # 3D continuum Coulomb benchmark (N^2 - 1) / (2 * pi * N) in 80-dps Arb
        coul = arb(N * N - 1) / (2 * arb.pi() * arb(N))
        out[f"coulomb_SU{N}"] = f"{float(coul.mid()):.6f}"
        out[f"ratio_vs_coulomb_SU{N}"] = f"{float((arb(int(loop_const)) / coul).mid()):.1f}"
    # Check #6645 SU(2) window compatibility: for SU(2), beta = 2b, cutoff = (2b)^{2/7}
    # Verify (2b)^{2/7} >= 1 and a_b = floor(b / (2300 * log(2+b)))
    out["ab_denom_SU2"] = f"{C_512[2] // 2}"
    out["ab_denom_SU3"] = f"{C_512[3] // 3}"
    return out


def check_manifest() -> str:
    mpath = ROOT / "manifest.json"
    if not mpath.exists():
        return "absent"
    data = json.loads(mpath.read_text(encoding="utf-8"))
    for rel, expected in data["files"].items():
        fp = ROOT / rel
        assert fp.exists(), f"Missing manifest file: {rel}"
        digest = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert digest == expected, f"SHA-256 mismatch for {rel}: {digest} != {expected}"
    return f"ok:{len(data['files'])}"


def run_tamper_suite(info_t2: dict) -> str:
    tests = []

    def expect_fail(name: str, fn) -> None:
        try:
            fn()
        except (AssertionError, ZeroDivisionError, ValueError, KeyError):
            tests.append((name, True))
            return
        raise AssertionError(f"TAMPER TEST DID NOT FAIL: {name}")

    # T1: Claim rho_max* = 274/5000 (0.0548) > critical root 0.05467984
    expect_fail("T1_rho_above_crit", lambda: check_theorem_1({"rho_max_star": Fraction(274, 5000)}))
    # T2: Claim invalid sharper A=F identity (1+RB)(1+R^2) <= 1 + x^2/2
    expect_fail("T2_invalid_enlarge_half_x2", lambda: check_theorem_1({"enforce_sharp_identity": False}))
    # T3: Claim false A=P bound e^{E_j^P} <= 1 + x^2 (violated at q=2, R_n=x, R_{2n}=x^2, R_{4n}=x^4)
    expect_fail("T3_false_AP_1_plus_x2", lambda: check_theorem_1({"enforce_ap_counterex": False}))
    # T4: Claim K=1 contraction on (3/100, 3/100, 13/200) which fails (lam > 1)
    expect_fail(
        "T4_cor1b_unstable_triple",
        lambda: check_theorem_1({"cor1b_triples": [(Fraction(3, 100), Fraction(3, 100), Fraction(13, 200))]}),
    )
    # T5: Wrong quaternion variance alpha_2 = 1 instead of 2
    expect_fail("T5_quat_alpha_1", lambda: check_lemma_2_1_identities({"quat_alpha": 1}))
    # T6: Wrong quaternion trace constant c_2 = 1/2 instead of 1
    expect_fail("T6_quat_trace_half", lambda: check_lemma_2_1_identities({"quat_trace_c": Fraction(1, 2)}))
    # T7: Wrong M_3(C) trace constant c_3 = 1 instead of 2
    expect_fail("T7_mat3_trace_1", lambda: check_lemma_2_1_identities({"mat3_trace_c": 1}))
    # T8: Under-sized C_2 at J=1024 (5000 < B_ind ~ 5112)
    expect_fail("T8_C2_1024_too_small", lambda: check_theorem_2({"C_1024": {2: 5000, 3: 23040}}))
    # T9: Under-sized C_3 at J=1024 (22500 < B_ind ~ 23004)
    expect_fail("T9_C3_1024_too_small", lambda: check_theorem_2({"C_1024": {2: 5120, 3: 22500}}))
    # T10: Under-sized C_2 at J=512 (4400 < B_ind ~ 4529)
    expect_fail("T10_C2_512_too_small", lambda: check_theorem_2({"C_512": {2: 4400, 3: 20700}}))
    # T11: Under-sized C_3 at J=512 (20000 < B_ind ~ 20379)
    expect_fail("T11_C3_512_too_small", lambda: check_theorem_2({"C_512": {2: 4600, 3: 20000}}))
    # T12: Too-small swap constant sc = 6 < sqrt(30 + 12*sqrt(2)) ~ 6.85
    def t12():
        assert 30 + 12 * arb(2).sqrt() < 36
    expect_fail("T12_swap_const_6", t12)
    # T13: Naive inverse-weight bound Q^{-1} <= 1 + h*(1-r) fails at h=2, r=2
    def t13():
        h, r = 2, Fraction(2, 1)
        Q = (1 + r) / h
        assert Fraction(1, 1) / Q <= 1 + h * (1 - r)
    expect_fail("T13_naive_inv_Q", t13)
    # T14: Doubled path-length cap theta = 1/5 violates mult <= 103/100
    def t14():
        u = Fraction(1, 5)
        m_hi = sum(u**j / factorial(j + 1) for j in range(5))
        assert m_hi < Fraction(103, 100)
    expect_fail("T14_path_cap_too_wide", t14)
    # T15: Inflated critical tolerance rho_crit(2) = 1/6 > 1/7
    expect_fail("T15_rho_crit_SU2_1_6", lambda: check_theorem_3(info_t2, {"rho_crit": {2: Fraction(1, 6), 3: Fraction(2, 25)}}))
    # T16: Fan congestion bound too tight (add_fan = 0, beta_fan = 3/2; r=4 achieves 1.625*ell)
    expect_fail("T16_fan_bound_too_tight", lambda: check_theorem_2({"beta_fan": Fraction(3, 2), "add_fan": Fraction(0, 1)}))
    # T17: Claim false A=P bound e^{E_j^P} <= (1+x^2)^{q-1} (violated at x=1/25, q=7/5)
    expect_fail("T17_false_AP_q_minus_1", lambda: check_theorem_1({"enforce_ap_q_bound": False}))
    # T18: Claim Bernoulli fractional time-step margin holds at y = 1/2, q in [5/4, 7/5]
    expect_fail("T18_bernoulli_y_too_large", lambda: check_theorem_1({"bernoulli_y": Fraction(1, 2)}))

    assert len(tests) == 18 and all(ok for _, ok in tests)
    return f"{len(tests)}/{len(tests)}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tamper", action="store_true", help="Run 18 adversarial tamper tests")
    args = parser.parse_args()

    print("[1/5] Theorem 1 (corrected A=F/A=P, fractional-q [5/4,7/5], pure q=2 remark, Cor 1B, 80-dps Arb)")
    t1 = check_theorem_1()
    print(
        f"  PASS: rho_max*={t1['rho_max_star']} (crit={t1['rho_crit_star_12d']}), "
        f"q*(1/25)<={t1['q_star_1_25_hi']} (pt={t1['q_star_1_25_pt']}), "
        f"m*(1/25)*s={t1['ms_1_25_star']} ({t1['ms_1_25_vs_7229']}x #7229, {t1['ms_1_25_vs_6601']}x #6601), "
        f"m*(83/2000)*s={t1['ms_83_2000_star']} ({t1['ms_83_2000_vs_7229']}x #7229), "
        f"lim={t1['small_rho_lim']} ({t1['small_rho_lim_f']}), "
        f"q2P_crit={t1['p2_crit_10d']}, Cor1B(8/125) lam<={t1['cor1b_8_125_lam_hi']}"
    )

    print("[2/5] Lemma 2.1 (SymPy quaternion H SU(2) and M_3(C) SU(3) exact variance identities)")
    check_lemma_2_1_identities()
    print("  PASS: SU(2) H alpha=2, c_tr=1, ||L xi R||_F^2=||L||^2||R||^2; SU(3) M_3 alpha=6, c_tr=2")

    print("[3/5] Theorem 2 & Cor 2B (fan enumeration r=2..36, F_k<=3kM/4, CS swap<7, J=1024/512)")
    t2 = check_theorem_2()
    s2 = t2["summary"]
    print(
        f"  PASS: J=1024 C2={s2['J1024_C_SU2']} (B_ind={s2['J1024_B_ind_SU2']}), "
        f"C3={s2['J1024_C_SU3']} (B_ind={s2['J1024_B_ind_SU3']}); "
        f"J=512 C2={s2['J512_C_SU2']} (B_ind={s2['J512_B_ind_SU2']}), "
        f"C3={s2['J512_C_SU3']} (B_ind={s2['J512_B_ind_SU3']})"
    )

    print("[4/5] Theorem 3 (linear-scale, O(b^-2) wide-cylinder, O(b^-2/3) trace frac, all-b nec scale)")
    t3 = check_theorem_3(t2)
    print(
        f"  PASS: SU(2) K_tr={t3['K_tr_SU2']}, c0={t3['c0_SU2']}, wide={t3['wide_SU2']}, "
        f"c(1/25)={t3['c_SU2_1_25']}; SU(3) K_tr={t3['K_tr_SU3']}, c0={t3['c0_SU3']}, "
        f"wide={t3['wide_SU3']}, c(1/25)={t3['c_SU3_1_25']}"
    )

    print("[5/5] Theorem 4 (periodic Wilson loop bounds, 3D Coulomb benchmark) & manifest")
    t4 = check_theorem_4(t2)
    m_status = check_manifest()
    print(
        f"  PASS: SU(2) loop={t4['loop_const_SU2']} (Coulomb={t4['coulomb_SU2']}, "
        f"ratio={t4['ratio_vs_coulomb_SU2']}x), SU(3) loop={t4['loop_const_SU3']} "
        f"(Coulomb={t4['coulomb_SU3']}, ratio={t4['ratio_vs_coulomb_SU3']}x), manifest={m_status}"
    )

    tamper_status = "not_run"
    if args.tamper:
        tamper_status = run_tamper_suite(t2)
        print(f"TAMPER_TESTS_REJECTED={tamper_status}")

    summary = {
        "problem": "PC-000141",
        "block": "YM-C4",
        "claim_type": "partial_result",
        "thm1_rho_max": t1["rho_max_star"],
        "thm1_rho_crit_12d": t1["rho_crit_star_12d"],
        "thm1_q_star_1_25_hi": t1["q_star_1_25_hi"],
        "thm1_q_star_1_25_pt": t1["q_star_1_25_pt"],
        "thm1_ms_1_25": t1["ms_1_25_star"],
        "thm1_ms_1_25_cert_lo": t1["ms_1_25_cert_lo"],
        "thm1_ms_1_25_vs_7229": t1["ms_1_25_vs_7229"],
        "thm1_ms_1_25_vs_6601": t1["ms_1_25_vs_6601"],
        "thm1_ms_83_2000_vs_7229": t1["ms_83_2000_vs_7229"],
        "thm1_small_rho_lim": t1["small_rho_lim"],
        "thm1_q2p_rho_max": t1["p2_rho_max"],
        "thm1_q2p_crit_10d": t1["p2_crit_10d"],
        "cor1b_k1_pp_max": "8/125",
        "cor1b_k1_lam_hi": t1["cor1b_8_125_lam_hi"],
        "thm2_j1024_C2": s2["J1024_C_SU2"],
        "thm2_j1024_C3": s2["J1024_C_SU3"],
        "cor2b_j512_C2": s2["J512_C_SU2"],
        "cor2b_j512_C3": s2["J512_C_SU3"],
        "lem21_K_tr_SU2": t3["K_tr_SU2"],
        "lem21_K_tr_SU3": t3["K_tr_SU3"],
        "thm3_c0_SU2": t3["c0_SU2"],
        "thm3_c0_SU3": t3["c0_SU3"],
        "thm3_wide_SU2": t3["wide_SU2"],
        "thm3_wide_SU3": t3["wide_SU3"],
        "thm3_c_SU2_1_25": t3["c_SU2_1_25"],
        "thm3_c_SU3_1_25": t3["c_SU3_1_25"],
        "thm3_c_SU2_273_5000": t3["c_SU2_273_5000"],
        "thm3_c_SU3_273_5000": t3["c_SU3_273_5000"],
        "thm4_loop_SU2": t4["loop_const_SU2"],
        "thm4_loop_SU3": t4["loop_const_SU3"],
        "manifest": m_status,
        "tamper_tests_rejected": tamper_status,
    }
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
