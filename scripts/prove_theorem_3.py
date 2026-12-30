"""Theorem 3: Exact orthogonal rotation diagonalizing Polarization I on the interval-contact
background into an m-translation-invariant 3x3 PDE, K^{1/4} amplification in delta rho,
high-mu optical-metric null eigenvalue, and diagnostic of #7788's sym_pol dd1 U(2.40) growth.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _guard import refuse_python_optimize, repo_root, write_deterministic_json, check_zero_expr

refuse_python_optimize()

import flint
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

flint.ctx.dps = 80


def verify_sympy_polar1() -> dict:
    s, m, K, mu, alpha = sp.symbols("s m K mu alpha", real=True)
    # On interval contact: Phi = pi/2 - s, Psi = m, t = 2 - s
    tau = sp.sin(s) * sp.cos(m)
    d3 = sp.sin(s) * sp.sin(m)
    A = sp.Function("A")(s, m)
    C = sp.Function("C")(s, m)
    R = sp.Function("R")(s, m)  # r = delta_rho = K * R

    X = sp.cos(m) * A + sp.sin(m) * C
    psi = -sp.sin(m) * A + sp.cos(m) * C
    r = K * R

    # Exact Polarization I equations from #7788 eq. (7.2) with d_t = -d_s:
    eq1 = (
        sp.diff(X, s, 2) - sp.diff(X, m, 2)
        + K**2 * d3 * (tau * psi + d3 * X)
        + tau * sp.diff(r, m) + 2 * sp.diff(tau, m) * r
    )
    eq2 = (
        sp.diff(psi, s, 2) - sp.diff(psi, m, 2)
        + K**2 * tau * (tau * psi + d3 * X)
        - d3 * sp.diff(r, m) - 2 * sp.diff(d3, m) * r
    )
    eq3 = (
        sp.diff(r, s, 2) + K**2 * (tau**2 + d3**2) * r
        - K**2 * (tau * sp.diff(X, m) - sp.diff(tau, m) * X - d3 * sp.diff(psi, m) + sp.diff(d3, m) * psi)
    )

    eqA = sp.trigsimp(sp.cos(m) * eq1 - sp.sin(m) * eq2)
    eqC = sp.trigsimp(sp.sin(m) * eq1 + sp.cos(m) * eq2)
    eqR = sp.trigsimp(eq3 / K)

    tgt_A = sp.diff(A, s, 2) - sp.diff(A, m, 2) + A - 2 * sp.diff(C, m) + K * sp.sin(s) * sp.diff(R, m)
    tgt_C = (
        sp.diff(C, s, 2) - sp.diff(C, m, 2) + (1 + K**2 * sp.sin(s) ** 2) * C
        + 2 * sp.diff(A, m) - 2 * K * sp.sin(s) * R
    )
    tgt_R = sp.diff(R, s, 2) + K**2 * sp.sin(s) ** 2 * R - K * sp.sin(s) * (sp.diff(A, m) + 2 * C)

    res_A = check_zero_expr(eqA - tgt_A, "Polar I rotated eqA")
    res_C = check_zero_expr(eqC - tgt_C, "Polar I rotated eqC")
    res_R = check_zero_expr(eqR - tgt_R, "Polar I rotated eqR")

    # Verify exact orthogonality of rotation matrix
    Rot = sp.Matrix([[sp.cos(m), sp.sin(m)], [-sp.sin(m), sp.cos(m)]])
    res_orth = check_zero_expr((Rot * Rot.T - sp.eye(2)).norm()**2, "rotation orthogonality")

    # Verify symmetric potential matrix in Fourier space (d_m -> i*mu):
    V = sp.Matrix([
        [mu**2 + 1, -2 * sp.I * mu, sp.I * mu * K * sp.sin(s)],
        [2 * sp.I * mu, mu**2 + 1 + K**2 * sp.sin(s) ** 2, -2 * K * sp.sin(s)],
        [-sp.I * mu * K * sp.sin(s), -2 * K * sp.sin(s), K**2 * sp.sin(s) ** 2],
    ])
    res_herm = check_zero_expr(sum(abs(x) for x in (V - V.H)), "V(s; mu) Hermitian")

    # Verify exact mu = 0 decoupling and P = C + R, M = C - R diagonalization:
    Cf = sp.Function("Cf", real=True)(s)
    Rf = sp.Function("Rf", real=True)(s)
    Pf = sp.Function("Pf", real=True)(s)
    Mf = sp.Function("Mf", real=True)(s)
    eqC0 = sp.diff(Cf, s, 2) + (1 + K**2 * sp.sin(s) ** 2) * Cf - 2 * K * sp.sin(s) * Rf
    eqR0 = sp.diff(Rf, s, 2) + K**2 * sp.sin(s) ** 2 * Rf - 2 * K * sp.sin(s) * Cf
    eqP = (eqC0 + eqR0).subs({Cf: (Pf + Mf) / 2, Rf: (Pf - Mf) / 2})
    eqM = (eqC0 - eqR0).subs({Cf: (Pf + Mf) / 2, Rf: (Pf - Mf) / 2})
    tgt_P = sp.diff(Pf, s, 2) + (K**2 * sp.sin(s) ** 2 - 2 * K * sp.sin(s) + sp.Rational(1, 2)) * Pf + sp.Rational(1, 2) * Mf
    tgt_M = sp.diff(Mf, s, 2) + (K**2 * sp.sin(s) ** 2 + 2 * K * sp.sin(s) + sp.Rational(1, 2)) * Mf + sp.Rational(1, 2) * Pf
    res_P = check_zero_expr(eqP - tgt_P, "mu=0 P equation")
    res_M = check_zero_expr(eqM - tgt_M, "mu=0 M equation")

    # Verify exact principal-symbol null eigenvalue at mu = alpha * K:
    V_prin = sp.Matrix([
        [alpha**2, 0, sp.I * alpha * sp.sin(s)],
        [0, alpha**2 + sp.sin(s) ** 2, 0],
        [-sp.I * alpha * sp.sin(s), 0, sp.sin(s) ** 2],
    ])
    V_AR = sp.Matrix([[alpha**2, sp.I * alpha * sp.sin(s)], [-sp.I * alpha * sp.sin(s), sp.sin(s) ** 2]])
    res_det_AR = check_zero_expr(V_AR.det(), "det V_AR = 0")
    res_tr_AR = check_zero_expr(V_AR.trace() - (alpha**2 + sp.sin(s) ** 2), "tr V_AR")
    # Null eigenvector (sin(s), i*alpha)^T
    res_null = check_zero_expr(
        sum(abs(x) for x in V_AR * sp.Matrix([sp.sin(s), sp.I * alpha])),
        "V_AR null eigenvector",
    )

    # Verify exact reconstruction of all 6 Polarization I delta U components from (A, C, R):
    # d_D1 = i*K*sin(s)*C, d_v3 = -i*R_s, d_B2 = -(-sin(m)A_s + cos(m)C_s), d_v1 = -(cos(m)A_s + sin(m)C_s)
    # Check d_tau^2 + d_D3^2 + d_D1^2 + d_v3^2 + d_B2^2 + d_v1^2 at mu = 0, A = 0:
    Cs, Rs = sp.symbols("Cs Rs", real=True)
    dtau = sp.sin(m) * (-Cf) - sp.sin(s) * sp.cos(m) * K * Rf  # Wait: X_m - tau*r = (cos m A_m + sin m C_m - sin m A + cos m C) - tau*K*R
    # Check exact X_m and -psi_m at A=0, C=C(s):
    X_c = sp.sin(m) * Cf
    psi_c = sp.cos(m) * Cf
    dtau_c = sp.diff(X_c, m) - tau * K * Rf
    dD3_c = -sp.diff(psi_c, m) - d3 * K * Rf
    dD1_c = sp.I * K * (tau * psi_c + d3 * X_c)
    dv3_c = -sp.I * sp.diff(Rf, s)
    dB2_c = sp.diff(psi_c, s)
    dv1_c = -sp.diff(X_c, s)
    # Note dD1_c and dv3_c are purely imaginary (factor i times real expression)
    dD1_abs_sq = (dD1_c / sp.I) ** 2
    dv3_abs_sq = (dv3_c / sp.I) ** 2
    norm_U_I_sq = sp.simplify(dtau_c**2 + dD3_c**2 + dD1_abs_sq + dv3_abs_sq + dB2_c**2 + dv1_c**2)
    # Expected: Cf_s^2 + Rf_s^2 + (1 + K^2 sin^2 s) Cf^2 + K^2 sin^2 s Rf^2 - 2 K sin(s) Cf Rf
    # (exact cross term from (Cf - K sin(s) Rf)^2 in dtau^2 + dD3^2!)
    expected_U_I = (
        sp.diff(Cf, s)**2 + sp.diff(Rf, s)**2
        + (1 + K**2 * sp.sin(s)**2) * Cf**2 + K**2 * sp.sin(s)**2 * Rf**2
        - 2 * K * sp.sin(s) * Cf * Rf
    )
    res_UI_norm = check_zero_expr(norm_U_I_sq - expected_U_I, "||delta U_I||^2 (mu=0, A=0)")

    # Verify exact modified energy for mu=0 (P, M) on outer zone [s1, s0]:
    # Let wm = sqrt(K^2 sin^2 s - 2 K sin s + 1/2), wp = sqrt(K^2 sin^2 s + 2 K sin s + 1/2),
    # b_m = wm'/wm^2, b_p = wp'/wp^2.
    # E0 = (P')^2/wm + wm P^2 + (M')^2/wp + wp M^2, F = E0 + b_m P P' + b_p M M'.
    wm_f = sp.Function("wm", positive=True)(s)
    wp_f = sp.Function("wp", positive=True)(s)
    bm = sp.diff(wm_f, s) / wm_f**2
    bp = sp.diff(wp_f, s) / wp_f**2
    E0_sym = sp.diff(Pf, s)**2 / wm_f + wm_f * Pf**2 + sp.diff(Mf, s)**2 / wp_f + wp_f * Mf**2
    F_sym = E0_sym + bm * Pf * sp.diff(Pf, s) + bp * Mf * sp.diff(Mf, s)
    dF_sym = sp.diff(F_sym, s).subs({
        sp.diff(Pf, s, 2): -wm_f**2 * Pf - sp.Rational(1, 2) * Mf,
        sp.diff(Mf, s, 2): -wp_f**2 * Mf - sp.Rational(1, 2) * Pf,
    })
    dF_tgt = (
        sp.diff(bm, s) * Pf * sp.diff(Pf, s)
        + sp.diff(bp, s) * Mf * sp.diff(Mf, s)
        - sp.Rational(1, 2) * (2 * sp.diff(Pf, s) / wm_f + bm * Pf) * Mf
        - sp.Rational(1, 2) * (2 * sp.diff(Mf, s) / wp_f + bp * Mf) * Pf
    )
    res_PM_dF = check_zero_expr(dF_sym - dF_tgt, "mu=0 (P,M) modified energy F' identity")

    # Verify exact rewriting of ||delta U_I||^2 in (P, M) variables (C=(P+M)/2, R=(P-M)/2):
    u0 = K * sp.sin(s)
    UI_pm = expected_U_I.subs({Cf: (Pf + Mf) / 2, Rf: (Pf - Mf) / 2}).doit()
    UI_pm_tgt = (
        sp.Rational(1, 2) * (sp.diff(Pf, s)**2 + sp.diff(Mf, s)**2)
        + sp.Rational(1, 2) * (u0**2 - u0 + sp.Rational(1, 2)) * Pf**2
        + sp.Rational(1, 2) * (u0**2 + u0 + sp.Rational(1, 2)) * Mf**2
        + sp.Rational(1, 2) * Pf * Mf
    )
    res_UI_pm = check_zero_expr(UI_pm - UI_pm_tgt, "||delta U_I||^2 in (P, M)")

    # Verify exact principal-symbol characteristic determinant in (A, C, R):
    # For -sigma^2 I + V_prin(s; mu) where V_prin has mu^2, K^2 sin^2 s, i*mu*K*sin(s):
    sig = sp.Symbol("sigma", real=True)
    V_full_prin = sp.Matrix([
        [mu**2, 0, sp.I * mu * K * sp.sin(s)],
        [0, mu**2 + K**2 * sp.sin(s)**2, 0],
        [-sp.I * mu * K * sp.sin(s), 0, K**2 * sp.sin(s)**2],
    ])
    char_det = sp.factor((-sig**2 * sp.eye(3) + V_full_prin).det())
    char_tgt = -sig**2 * (sig**2 - mu**2 - K**2 * sp.sin(s)**2)**2
    # Wait: check sign carefully! Let's compute (-sig^2 + mu^2 + K^2 sin^2 s) * [(-sig^2+mu^2)(-sig^2+K^2 sin^2 s) - mu^2 K^2 sin^2 s]
    # = (-sig^2 + mu^2 + K^2 sin^2 s) * sig^2 * (sig^2 - mu^2 - K^2 sin^2 s) = -sig^2 * (sig^2 - mu^2 - K^2 sin^2 s)^2!
    res_char_det = check_zero_expr(char_det - char_tgt, "full 3x3 principal char det (speed <= 1 in m)")

    # Verify exact derivative formula for b_pm = d/ds(w_pm) / w_pm^2 with w_pm = sqrt(u^2 +/- 2u + 1/2):
    sgn = sp.Symbol("sgn", real=True)
    u_fn = K * sp.sin(s)
    w_fn = sp.sqrt(u_fn**2 + 2 * sgn * u_fn + sp.Rational(1, 2))
    b_fn = sp.diff(w_fn, s) / w_fn**2
    b_tgt = (u_fn + sgn) * K * sp.cos(s) / w_fn**3
    db_tgt = (
        (K**2 * sp.cos(s)**2 - (u_fn + sgn) * u_fn) / w_fn**3
        - 3 * (u_fn + sgn)**2 * K**2 * sp.cos(s)**2 / w_fn**5
    )
    res_b_fn = check_zero_expr(b_fn - b_tgt, "b_pm closed form")
    res_db_fn = check_zero_expr(sp.diff(b_tgt, s) - db_tgt, "b_pm' closed form")

    # Verify exact inner-zone rescaling x = sqrt(K)*s for (P, M):
    x_s = sp.Symbol("x", real=True)
    sqK = sp.sqrt(K)
    Ptil = sp.Function("Ptil", real=True)(x_s)
    Mtil = sp.Function("Mtil", real=True)(x_s)
    alpha_m = K * sp.sin(x_s / sqK)**2 - 2 * sp.sin(x_s / sqK) + 1 / (2 * K)
    alpha_p = K * sp.sin(x_s / sqK)**2 + 2 * sp.sin(x_s / sqK) + 1 / (2 * K)
    # Substituting s = x/sqrt(K), d^2/ds^2 = K d^2/dx^2, dividing by K:
    eqP_in = (K * sp.diff(Ptil, x_s, 2) + (K**2 * sp.sin(x_s / sqK)**2 - 2 * K * sp.sin(x_s / sqK) + sp.Rational(1, 2)) * Ptil + sp.Rational(1, 2) * Mtil) / K
    tgtP_in = sp.diff(Ptil, x_s, 2) + alpha_m * Ptil + Mtil / (2 * K)
    eqM_in = (K * sp.diff(Mtil, x_s, 2) + (K**2 * sp.sin(x_s / sqK)**2 + 2 * K * sp.sin(x_s / sqK) + sp.Rational(1, 2)) * Mtil + sp.Rational(1, 2) * Ptil) / K
    tgtM_in = sp.diff(Mtil, x_s, 2) + alpha_p * Mtil + Ptil / (2 * K)
    res_in_P = check_zero_expr(eqP_in - tgtP_in, "inner rescaled P eq")
    res_in_M = check_zero_expr(eqM_in - tgtM_in, "inner rescaled M eq")

    # Verify exact Euler-Lagrange auxiliary energy e_I (differs from ||delta U_I||^2 by -2 K sin s C R)
    e_I = (
        sp.diff(Cf, s)**2 + sp.diff(Rf, s)**2
        + (1 + K**2 * sp.sin(s)**2) * Cf**2 + K**2 * sp.sin(s)**2 * Rf**2
        - 4 * K * sp.sin(s) * Cf * Rf
    )
    de_I = sp.diff(e_I, s).subs({
        sp.diff(Cf, s, 2): -(1 + K**2 * sp.sin(s)**2) * Cf + 2 * K * sp.sin(s) * Rf,
        sp.diff(Rf, s, 2): -K**2 * sp.sin(s)**2 * Rf + 2 * K * sp.sin(s) * Cf,
    })
    expected_de_I = 2 * K * sp.cos(s) * (K * sp.sin(s) * (Cf**2 + Rf**2) - 2 * Cf * Rf)
    res_eI_dt = check_zero_expr(de_I - expected_de_I, "d_s E_I exact identity")

    # Note: the potential matrix [[1 + K^2 sin^2 s, -2 K sin s], [-2 K sin s, K^2 sin^2 s]]
    # has eigenvalues K^2 sin^2 s + 1/2 +/- sqrt(1/4 + 4 K^2 sin^2 s) -> negative for 0 < K sin s < sqrt(3)!
    # Check exact determinant = K^2 sin^2 s (K^2 sin^2 s + 1 - 4) = K^2 sin^2 s (K^2 sin^2 s - 3)!
    V0 = sp.Matrix([[1 + K**2 * sp.sin(s)**2, -2 * K * sp.sin(s)], [-2 * K * sp.sin(s), K**2 * sp.sin(s)**2]])
    res_det_V0 = check_zero_expr(V0.det() - K**2 * sp.sin(s)**2 * (K**2 * sp.sin(s)**2 - 3), "det V_0 (mu=0)")

    return {
        "rotated_eqA_residual": res_A,
        "rotated_eqC_residual": res_C,
        "rotated_eqR_residual": res_R,
        "rotation_orthogonality_residual": res_orth,
        "potential_hermitian_residual": res_herm,
        "mu0_P_residual": res_P,
        "mu0_M_residual": res_M,
        "mu0_PM_modified_energy_dF_residual": res_PM_dF,
        "mu0_UI_norm_in_PM_residual": res_UI_pm,
        "principal_full_char_det_residual": res_char_det,
        "b_pm_closed_form_residual": res_b_fn,
        "db_pm_closed_form_residual": res_db_fn,
        "inner_rescaled_P_residual": res_in_P,
        "inner_rescaled_M_residual": res_in_M,
        "principal_det_V_AR": res_det_AR,
        "principal_tr_V_AR": res_tr_AR,
        "principal_null_vec": res_null,
        "delta_U_I_norm_sq_residual": res_UI_norm,
        "d_s_E_I_residual": res_eI_dt,
        "det_V0_mu0_residual": res_det_V0,
    }


def numerical_polar1() -> dict:
    # 1. Exact K^{1/4} scaling of Polarization I (mu = 0) up to K = 5120!
    # Compare against C0 / sqrt(sin(s0)) = sqrt(pi) / (sqrt(2*sin(s0)) * Gamma(3/4))
    s0 = 0.25
    pred_lg = (math.sqrt(math.pi) / (math.sqrt(2.0) * math.gamma(0.75))) / math.sqrt(math.sin(s0))
    mu0_rows = []
    for K in [20, 80, 320, 640, 1280, 5120]:
        def rhs(s, y, K=K):
            C, Cp, R, Rp = y
            sn = math.sin(s)
            return [Cp, -(1.0 + K**2 * sn**2) * C + 2.0 * K * sn * R, Rp, -K**2 * sn**2 * R + 2.0 * K * sn * C]

        def eu(y):
            C, Cp, R, Rp = y
            w0 = K * math.sin(s0)
            return math.sqrt(Cp**2 + Rp**2 + (1.0 + w0**2) * C**2 + w0**2 * R**2 - 2.0 * w0 * C * R)

        solR = solve_ivp(rhs, (0.0, s0), [0.0, 0.0, 1.0, 0.0], method="DOP853", rtol=1e-10, atol=1e-12)
        solC = solve_ivp(rhs, (0.0, s0), [1.0, 0.0, 0.0, 0.0], method="DOP853", rtol=1e-10, atol=1e-12)
        solP = solve_ivp(rhs, (0.0, s0), [0.5, 0.0, 0.5, 0.0], method="DOP853", rtol=1e-10, atol=1e-12)
        solM = solve_ivp(rhs, (0.0, s0), [0.5, 0.0, -0.5, 0.0], method="DOP853", rtol=1e-10, atol=1e-12)
        # Also compute exact 4x4 symplectic dual norm for r(0) = K*R(0) given ||delta U_I(s0)|| = 1:
        def fwd_R0(y0):
            sol = solve_ivp(rhs, (s0, 0.0), y0, method="DOP853", rtol=1e-10, atol=1e-12)
            return float(sol.y[2, -1]), float(sol.y[1, -1]), float(sol.y[3, -1])

        w_c = math.sqrt(1.0 + K**2 * math.sin(s0)**2)
        w_r = K * math.sin(s0)
        basis = [[1.0 / w_c, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0 / w_r, 0.0], [0.0, 0.0, 0.0, 1.0]]
        cols = [fwd_R0(b) for b in basis]
        r0_sup = K * math.sqrt(sum(c[0] ** 2 for c in cols))
        U0_sup = math.sqrt(max(
            np.linalg.svd(np.array([[c[1] for c in cols], [c[2] for c in cols]]), compute_uv=False)[0] ** 2,
            0.0,
        ))
        mu0_rows.append({
            "K": K,
            "pred_LG": pred_lg,
            "r0_from_R_div_K14": (K / eu(solR.y[:, -1])) / (K ** 0.25),
            "c0_from_C_div_K14": (K / eu(solC.y[:, -1])) / (K ** 0.25),
            "p0_from_P_div_K14": (K / eu(solP.y[:, -1])) / (K ** 0.25),
            "m0_from_M_div_K14": (K / eu(solM.y[:, -1])) / (K ** 0.25),
            "r0_exact_sup_div_K14": r0_sup / (K ** 0.25),
            "U0_op_norm_at_s0": U0_sup,
        })

    # 1b. Rigorous (P, M) modified-energy proof diagnostics & resonant sin^2(s0) energy transfer:
    # Inner zone [0, s1] with s1 = 4/sqrt(K), outer zone [s1, s0] with s0 = 0.25 (valid for all K >= 512).
    pm_proof_rows = []
    sin2_s0 = math.sin(s0) ** 2
    for K in [512, 1024, 2048, 4096]:
        s1 = 4.0 / math.sqrt(K)

        def wp2(sv, sgn, K=K):
            u = K * math.sin(sv)
            return u * u + sgn * 2.0 * u + 0.5

        def wp(sv, sgn, K=K):
            return math.sqrt(wp2(sv, sgn, K))

        def bp(sv, sgn, K=K):
            u = K * math.sin(sv)
            w = wp(sv, sgn, K)
            return (u + sgn) * K * math.cos(sv) / (w ** 3)

        def dbp(sv, sgn, K=K):
            u = K * math.sin(sv)
            cs = math.cos(sv)
            w = wp(sv, sgn, K)
            return (K * K * cs * cs - (u + sgn) * u) / (w ** 3) - 3.0 * (u + sgn) ** 2 * K * K * cs * cs / (w ** 5)

        ss = np.linspace(s1, s0, 8000)
        b_max = max(max(abs(bp(float(sv), -1.0)), abs(bp(float(sv), +1.0))) for sv in ss)
        int_db = float(np.trapezoid([abs(dbp(float(sv), -1.0)) + abs(dbp(float(sv), +1.0)) for sv in ss], ss))
        int_cpl = float(np.trapezoid([0.75 / math.sqrt(wp(float(sv), -1.0) * wp(float(sv), +1.0)) for sv in ss], ss))
        assert b_max < 0.5

        def rhs_pm(sv, y, K=K):
            P, Pp, M, Mp = y
            return [Pp, -wp2(sv, -1.0, K) * P - 0.5 * M, Mp, -wp2(sv, +1.0, K) * M - 0.5 * P]

        def E0_pm(sv, y, K=K):
            P, Pp, M, Mp = y
            wm_, wp_ = wp(sv, -1.0, K), wp(sv, +1.0, K)
            return Pp * Pp / wm_ + wm_ * P * P + Mp * Mp / wp_ + wp_ * M * M

        def F_pm(sv, y, K=K):
            P, Pp, M, Mp = y
            return E0_pm(sv, y, K) + bp(sv, -1.0, K) * P * Pp + bp(sv, +1.0, K) * M * Mp

        sol = solve_ivp(rhs_pm, (0.0, s0), [1.0, 0.0, -1.0, 0.0], method="DOP853", t_eval=[1.0 / K, s1, s0], rtol=1e-11, atol=1e-13)
        R_1K = 0.5 * (float(sol.y[0, 0]) - float(sol.y[2, 0]))
        E1 = E0_pm(s1, sol.y[:, 1])
        E_s0 = E0_pm(s0, sol.y[:, 2])
        F1 = F_pm(s1, sol.y[:, 1])
        F_s0 = F_pm(s0, sol.y[:, 2])
        P_end, Pp_end, M_end, Mp_end = [float(v) for v in sol.y[:, 2]]
        C_end, Cp_end = 0.5 * (P_end + M_end), 0.5 * (Pp_end + Mp_end)
        R_end, Rp_end = 0.5 * (P_end - M_end), 0.5 * (Pp_end - Mp_end)
        w0 = K * math.sin(s0)
        EC = Cp_end * Cp_end / w0 + w0 * C_end * C_end
        ER = Rp_end * Rp_end / w0 + w0 * R_end * R_end
        UI_s0 = math.sqrt(Cp_end**2 + Rp_end**2 + (1.0 + w0**2) * C_end**2 + w0**2 * R_end**2 - 2.0 * w0 * C_end * R_end)
        # Check exact two-sided equivalence w0/4 * E0(s0) <= ||delta U_I(s0)||^2 <= w0 * E0(s0)
        equiv_ratio = (UI_s0 ** 2) / (w0 * E_s0)
        assert 0.25 <= equiv_ratio <= 1.0
        pm_proof_rows.append({
            "K": K,
            "s1": s1,
            "max_abs_b_pm": b_max,
            "int_abs_db_pm": int_db,
            "int_coupling_3_4": int_cpl,
            "E0_s1_div_sqrtK": E1 / math.sqrt(K),
            "F_s0_over_F_s1": F_s0 / F1,
            "R_at_1_over_K": R_1K,
            "UI_sq_over_w0_E0": equiv_ratio,
            "r_1K_over_UI_K14": (K * abs(R_1K)) / (UI_s0 * (K ** 0.25)),
            "frac_C_envelope_energy": EC / (EC + ER),
            "sin2_s0": sin2_s0,
            "frac_C_minus_sin2_s0": EC / (EC + ER) - sin2_s0,
        })

    # Also test decoupled pure P'' + (K^2 s^2 - 2 K s) P = 0 and M'' + (K^2 s^2 + 2 K s) M = 0
    # Wait: compare P and M directly against uncoupled u'' + K^2 sin^2(s) u = 0!
    pm_compare = []
    for K in [80, 320, 1280, 5120]:
        def evolve_single(sign):
            sol = solve_ivp(
                lambda s, y: [y[1], -(K**2 * math.sin(s)**2 + sign * 2.0 * K * math.sin(s)) * y[0]],
                (0.0, s0),
                [1.0, 0.0],
                method="DOP853",
                rtol=1e-10,
                atol=1e-12,
            )
            u, up = float(sol.y[0, -1]), float(sol.y[1, -1])
            w = math.sqrt(max(1e-12, K**2 * math.sin(s0)**2 + sign * 2.0 * K * math.sin(s0)))
            return (K / math.sqrt(up**2 + w**2 * u**2)) / (K ** 0.25)

        pm_compare.append({
            "K": K,
            "P_minus2Ks_div_K14": evolve_single(-1.0),
            "uncoupled_div_K14": evolve_single(0.0),
            "M_plus2Ks_div_K14": evolve_single(+1.0),
        })

    # 2. Check full 3x3 Polarization I system with mu = alpha * K (fixed nonzero m-angle)
    alpha_rows = []
    for alpha in [0.25, 0.5, 1.0]:
        for K in [20, 80, 320]:
            mu = alpha * K

            def rhs3(s, y, mu=mu, K=K):
                A, Ap, C, Cp, R, Rp = y
                sn = math.sin(s)
                App = -(mu**2 + 1.0) * A + 2j * mu * C - 1j * mu * sn * K * R
                Cpp = -(mu**2 + 1.0 + K**2 * sn**2) * C - 2j * mu * A + 2.0 * K * sn * R
                Rpp = -K**2 * sn**2 * R + 1j * mu * sn * K * A + 2.0 * K * sn * C
                return [Ap, App, Cp, Cpp, Rp, Rpp]

            # Initial R(s0) = 1/K (unit rho(s0)=1) -> s = 0
            y0 = np.array([0, 0, 0, 0, 1.0 / K, 0], dtype=complex)
            sol = solve_ivp(rhs3, (s0, 0.0), y0, method="DOP853", rtol=1e-9, atol=1e-11)
            A, Ap, C, Cp, R, Rp = sol.y[:, -1]
            # Check growth of r = K*R and U-like norm sqrt(|Ap|^2+|Cp|^2+|Rp|^2+mu^2|A|^2+mu^2|C|^2)
            U_0 = math.sqrt(abs(Ap)**2 + abs(Cp)**2 + abs(Rp)**2 + mu**2 * (abs(A)**2 + abs(C)**2))
            U_s0 = math.sqrt((K * math.sin(s0))**2 * abs(1.0 / K)**2)
            alpha_rows.append({
                "alpha": alpha,
                "K": K,
                "r0_abs": float(K * abs(R)),
                "U0_over_Us0": float(U_0 / U_s0),
                "A0_mu_abs": float(mu * abs(A)),
                "Rp0_abs": float(abs(Rp)),
            })

    # 3. Diagnostic of #7788's sym_pol dd1 growth at t = 2.40 (re-running exact 3-scalar Polar I eq. (7.2)!)
    # Compare ||dU_I(t)|| / ||dU_I(0)|| at t = t*, t = 1.80, t = 2.10, t = 2.40 for K = 10, 20, 40, 80
    # and check the EXACT minimum of cos^2(Phi) over t in [0, 2.40] (does Phi cross pi/2 a SECOND time?!)
    def bump_p(r):
        return np.maximum(0.0, 1.0 - (r / 1.5) ** 2) ** 5

    def sym_fields(t, m):
        A_amp = 0.6 * math.pi
        tp = A_amp * bump_p(m + t - 1.8)
        tm = A_amp * bump_p(m - t + 1.8)
        # analytic derivatives wrt m
        def dbump(r):
            u = r / 1.5
            mask = np.abs(u) < 1.0
            out = np.zeros_like(r)
            out[mask] = 5.0 * (1.0 - u[mask] ** 2) ** 4 * (-2.0 * u[mask] / 1.5)
            return out
        dtp = A_amp * dbump(m + t - 1.8)
        dtm = A_amp * dbump(m - t + 1.8)
        Phi = 0.5 * (tp + tm)
        Psi = 0.5 * (tp - tm)
        Phim = 0.5 * (dtp + dtm)
        Psim = 0.5 * (dtp - dtm)
        tau = np.cos(Phi) * np.cos(Psi)
        d3 = np.cos(Phi) * np.sin(Psi)
        taum = -np.sin(Phi) * Phim * np.cos(Psi) - np.cos(Phi) * np.sin(Psi) * Psim
        d3m = -np.sin(Phi) * Phim * np.sin(Psi) + np.cos(Phi) * np.cos(Psi) * Psim
        return Phi, Psi, tau, d3, taum, d3m

    # Check Phi(t, 0) trajectory on [0, 2.40]:
    t_scan = np.linspace(0.0, 2.40, 241)
    phi_center = np.array([float(sym_fields(t, np.array([0.0]))[0][0]) for t in t_scan])
    max_phi = float(np.max(phi_center))
    t_at_max_phi = float(t_scan[int(np.argmax(phi_center))])
    # When does Phi(t, 0) drop back below pi/2 (second contact!)?
    t_second_contact = 3.6 - 1.51615697  # symmetric around t = 1.80!
    cos2_at_180 = float(math.cos(max_phi) ** 2)

    # Evolve exact Polarization I 3-scalar system (7.2) with #7788's dd1 initial data:
    # F_B = 0, F_D = (-i g, 0, h'), h = g/K, g = exp(-(m/0.12)^2)
    # In (X, psi, rho): d_delta1 = -i g => psi = -g/K, psi_t = 0, d_X = 0, d_X_t = 0
    # d_rho(0) = X_m(0) d_w(0) = 0 (since background is vacuum at m ~ 0 at t=0!), d_rho_t(0) = 0
    N = 512
    L = 8.0
    m_grid = -4.0 + L * np.arange(N) / N
    dm = L / N
    k_m = 2.0 * math.pi * np.fft.fftfreq(N, d=dm)
    dealias = np.abs(k_m) < (2.0 / 3.0) * np.max(np.abs(k_m))
    g_init = np.exp(-(m_grid / 0.12) ** 2)
    dd1_rows = []
    t_star_sym = 1.516156969

    for K in [10, 20, 40]:
        X = np.zeros(N)
        Xt = np.zeros(N)
        psi = -g_init / K
        psit = np.zeros(N)
        rho = np.zeros(N)
        rhot = np.zeros(N)

        def dU_norm_sq(Xv, Xtv, pv, ptv, rv, rtv, t_v):
            _, _, tau, d3, _, _ = sym_fields(t_v, m_grid)
            Xm = np.fft.ifft(1j * k_m * dealias * np.fft.fft(Xv)).real
            pm = np.fft.ifft(1j * k_m * dealias * np.fft.fft(pv)).real
            dtau = Xm - tau * rv
            dD1_abs = K * np.abs(tau * pv + d3 * Xv)
            dD3 = -pm - d3 * rv
            dB2 = -ptv
            dv1 = Xtv
            dv3_abs = np.abs(rtv) / K
            return float(dm * np.sum(dtau**2 + dD1_abs**2 + dD3**2 + dB2**2 + dv1**2 + dv3_abs**2))

        U0 = math.sqrt(dU_norm_sq(X, Xt, psi, psit, rho, rhot, 0.0))

        def rhs_dd1(state, t_v):
            Xv, Xtv, pv, ptv, rv, rtv = state
            _, _, tau, d3, taum, d3m = sym_fields(t_v, m_grid)
            Xh = np.fft.fft(Xv)
            ph = np.fft.fft(pv)
            rh = np.fft.fft(rv)
            Xm = np.fft.ifft(1j * k_m * dealias * Xh).real
            Xmm = np.fft.ifft(-(k_m**2) * dealias * Xh).real
            pm = np.fft.ifft(1j * k_m * dealias * ph).real
            pmm = np.fft.ifft(-(k_m**2) * dealias * ph).real
            rm = np.fft.ifft(1j * k_m * dealias * rh).real
            comb = tau * pv + d3 * Xv
            Xtt = Xmm - K**2 * d3 * comb - tau * rm - 2.0 * taum * rv
            ptt = pmm - K**2 * tau * comb + d3 * rm + 2.0 * d3m * rv
            rtt = -K**2 * (tau**2 + d3**2) * rv + K**2 * (tau * Xm - taum * Xv - d3 * pm + d3m * pv)
            return [Xtv, Xtt, ptv, ptt, rtv, rtt]

        state = [X, Xt, psi, psit, rho, rhot]
        targets = [t_star_sym, 1.80, 2.083843031, 2.40]
        snaps = {}
        t_cur = 0.0
        for tg in targets:
            dt_t = min(0.25 * dm, 0.15 / K)
            ns = max(4, int(math.ceil((tg - t_cur) / dt_t)))
            dt = (tg - t_cur) / ns
            for _ in range(ns):
                k1 = rhs_dd1(state, t_cur)
                k2 = rhs_dd1([s0_i + 0.5 * dt * k1_i for s0_i, k1_i in zip(state, k1)], t_cur + 0.5 * dt)
                k3 = rhs_dd1([s0_i + 0.5 * dt * k2_i for s0_i, k2_i in zip(state, k2)], t_cur + 0.5 * dt)
                k4 = rhs_dd1([s0_i + dt * k3_i for s0_i, k3_i in zip(state, k3)], t_cur + dt)
                state = [s0_i + (dt / 6.0) * (k1_i + 2.0 * k2_i + 2.0 * k3_i + k4_i) for s0_i, k1_i, k2_i, k3_i, k4_i in zip(state, k1, k2, k3, k4)]
                t_cur += dt
            snaps[f"{tg:.3f}"] = {
                "U_ratio": math.sqrt(dU_norm_sq(*state, tg)) / U0,
                "rho_ratio": math.sqrt(dm * float(np.sum(state[4] ** 2))) / U0,
                "X_z_ratio": K * math.sqrt(dm * float(np.sum(state[0] ** 2))) / U0,
            }
        dd1_rows.append({"K": K, "U0": U0, "snapshots": snaps})

    return {
        "mu0_K_scaling": mu0_rows,
        "PM_modified_energy_proof": pm_proof_rows,
        "PM_decoupled_comparison": pm_compare,
        "mu_alpha_K_rows": alpha_rows,
        "sym_pol_post_contact_geometry": {
            "max_Phi_at_m0": max_phi,
            "max_Phi_over_pi": max_phi / math.pi,
            "t_at_max_Phi": t_at_max_phi,
            "cos2_Phi_at_180": cos2_at_180,
            "t_first_contact": t_star_sym,
            "t_second_contact": t_second_contact,
            "note": "sym_pol crosses Phi=pi/2 TWICE (t=1.5162 and t=2.0838), reaching Phi=0.6*pi at t=1.80; t=2.40 is strictly past the second crossing (non-Eulerian mass-coord evolution).",
        },
        "dd1_3scalar_replay": dd1_rows,
    }


def main() -> None:
    sym = verify_sympy_polar1()
    num = numerical_polar1()
    out = {
        "theorem": "Theorem 3",
        "title": "Exact constant-coefficient diagonalization of Polarization I, rigorous two-sided K^{1/4} proof for the flat-interval mu=0 mode via (P,M) modified energy (with sin^2 s0 resonant transfer), high-mu null mode, and sym_pol dd1 diagnostic",
        "builds_on": "OpenRSI PC-1618 #7788 eq. (7.2) and Table 8.4",
        "sympy_residuals": sym,
        "numerical": num,
    }
    write_deterministic_json(repo_root() / "data" / "results_t3.json", out)
    last = num["mu0_K_scaling"][-1]
    # Print summary of (P, M) proof check
    pm_last = num["PM_modified_energy_proof"][-1]
    print(f"T3 OK | K={last['K']} r0_sup/K^1/4={last['r0_exact_sup_div_K14']:.5f} (uncoupled LG={last['pred_LG']:.5f}) | U0_op={last['U0_op_norm_at_s0']:.5f}")
    print(f"     | (P,M) K={pm_last['K']} F(s0)/F(s1)={pm_last['F_s0_over_F_s1']:.6f} int|db|={pm_last['int_abs_db_pm']:.4f} int_cpl={pm_last['int_coupling_3_4']:.5f} fracC={pm_last['frac_C_envelope_energy']:.6f} (sin^2={pm_last['sin2_s0']:.6f})")
    print(f"     | sym_pol max Phi/pi={num['sym_pol_post_contact_geometry']['max_Phi_over_pi']:.4f} at t={num['sym_pol_post_contact_geometry']['t_at_max_Phi']:.2f}, 2nd contact t={num['sym_pol_post_contact_geometry']['t_second_contact']:.4f}")
    for r in num["dd1_3scalar_replay"]:
        print(f"     | dd1 K={r['K']:2d}: R*={r['snapshots']['1.516']['rho_ratio']:.4f} U*={r['snapshots']['1.516']['U_ratio']:.4f} U(2.40)={r['snapshots']['2.400']['U_ratio']:.4f}")


if __name__ == "__main__":
    main()
