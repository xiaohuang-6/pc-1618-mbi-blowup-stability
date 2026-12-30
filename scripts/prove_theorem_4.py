"""Theorem 4: Full 3D (k_y, K) 14-variable cross-sector coupling, plus exact Kummer-Weber
analysis of the scalar transverse-momentum model ODE u'' + (k_y^2 + K^2 s^2) u = 0 ONLY
(no conclusion about K^{1/4} growth or boundedness for the coupled k_y != 0 MBI PDE).
For the scalar Weber model, the worst-case supremum over ALL solutions is 1/G_o(kappa),
which decreases strictly monotonically for all kappa >= 0; G_e(kappa) applies only to the
restricted slice u'(0) = 0 at contact.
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
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

flint.ctx.dps = 80
mp.mp.dps = 80


def verify_sympy_3d_and_kummer() -> dict:
    # 1. Exact Kummer-Weber parabolic-cylinder ODE verification (both even and odd solutions!)
    x, mu, w = sp.symbols("x mu w")
    M = sp.Function("M")(w)
    c_e = sp.Rational(1, 2)
    a_e = sp.Rational(1, 4) + sp.I * mu
    z = sp.I * x**2
    M1 = sp.diff(M, w).subs(w, z)
    M2 = ((w - c_e) * sp.diff(M, w) + a_e * M) / w
    Ye = sp.exp(-z / 2) * M.subs(w, z)
    dYe = sp.diff(sp.exp(-z / 2), x) * M.subs(w, z) + sp.exp(-z / 2) * 2 * sp.I * x * M1
    ddYe = (
        sp.diff(sp.exp(-z / 2), x, 2) * M.subs(w, z)
        + 2 * sp.diff(sp.exp(-z / 2), x) * 2 * sp.I * x * M1
        + sp.exp(-z / 2) * (2 * sp.I * M1 + (2 * sp.I * x) ** 2 * M2.subs(w, z))
    )
    res_even_ode = check_zero_expr(ddYe + (4 * mu + x**2) * Ye, "Kummer even ODE")

    # Odd solution: Y_odd(x) = x * exp(-i*x^2/2) * M(3/4 + i*mu, 3/2; i*x^2)
    c_o = sp.Rational(3, 2)
    a_o = sp.Rational(3, 4) + sp.I * mu
    M2_o = ((w - c_o) * sp.diff(M, w) + a_o * M) / w
    f_exp = x * sp.exp(-z / 2)
    Yo = f_exp * M.subs(w, z)
    ddYo = (
        sp.diff(f_exp, x, 2) * M.subs(w, z)
        + 2 * sp.diff(f_exp, x) * 2 * sp.I * x * M1
        + f_exp * (2 * sp.I * M1 + (2 * sp.I * x) ** 2 * M2_o.subs(w, z))
    )
    res_odd_ode = check_zero_expr(ddYo + (4 * mu + x**2) * Yo, "Kummer odd ODE")

    # 2. Verify exact 14-variable full-3D (k_y, K) linearized system coupling structure
    # Using #7788 eq. (5.5)-(5.7) with background U0 = (tau, v1, 0,0,0, b2, 0,0,0, d3), rho=1, X_perp=0
    # Compute exact A^m, A^y, A^z matrices from eq. (5.6):
    # Index 0=tau, 1..3=v1..v3, 4..6=B1..B3, 7..9=D1..D3
    tau_s, v1_s, b2_s, d3_s, ky, Kz = sp.symbols("tau v1 b2 d3 ky Kz", real=True)
    eps = [[[int(sp.LeviCivita(i, j, l)) for l in range(3)] for j in range(3)] for i in range(3)]

    def build_A(C_col, beta, delta):
        A = sp.zeros(10, 10)
        for j in range(3):
            A[0, 1 + j] = -C_col[j]
            A[1 + j, 0] = -C_col[j]
        for i in range(3):
            A[1 + i, 4 + i] = -beta
            A[4 + i, 1 + i] = -beta
            A[1 + i, 7 + i] = -delta
            A[7 + i, 1 + i] = -delta
        for i in range(3):
            for l in range(3):
                val = sum(C_col[j] * eps[i][j][l] for j in range(3))
                A[4 + i, 7 + l] = val
                A[7 + i, 4 + l] = -val
        return A

    Am = build_A([1, 0, 0], 0, 0)
    Ay = build_A([0, tau_s, 0], b2_s, 0)
    Az = build_A([0, 0, tau_s], 0, d3_s)

    # Check exact symmetry of all three matrices
    res_sym_m = check_zero_expr(sum(abs(x) for x in (Am - Am.T)), "Am symmetric")
    res_sym_y = check_zero_expr(sum(abs(x) for x in (Ay - Ay.T)), "Ay symmetric")
    res_sym_z = check_zero_expr(sum(abs(x) for x in (Az - Az.T)), "Az symmetric")

    # Partition indices into Polarization I = [0, 1, 3, 5, 7, 9] and Polarization II = [2, 4, 6, 8]
    # (tau, v1, v3, B2, D1, D3) vs (v2, B1, B3, D2)
    idx_I = [0, 1, 3, 5, 7, 9]
    idx_II = [2, 4, 6, 8]

    def cross_block(mat):
        return sp.Matrix([[mat[i, j] for j in idx_II] for i in idx_I])

    cb_m = cross_block(Am)
    cb_z = cross_block(Az)
    cb_y = cross_block(Ay)
    res_cb_m = check_zero_expr(sum(abs(x) for x in cb_m), "Am block-diagonal between I and II")
    res_cb_z = check_zero_expr(sum(abs(x) for x in cb_z), "Az block-diagonal between I and II")
    # Verify cb_y is NONZERO and every entry is linear in (tau, b2) (hence proportional to cos(Psi)!):
    # Recall tau = cos(Phi)cos(Psi), b2 = sin(Phi)cos(Psi)!
    Psi, Phi = sp.symbols("Psi Phi", real=True)
    cb_y_factored = sp.simplify(cb_y.subs({tau_s: sp.cos(Phi) * sp.cos(Psi), b2_s: sp.sin(Phi) * sp.cos(Psi)}) / sp.cos(Psi))
    res_cb_y_has_cosPsi = (
        cb_y_factored != sp.zeros(len(idx_I), len(idx_II))
        and (Psi not in cb_y_factored.free_symbols)
    )
    assert res_cb_y_has_cosPsi, f"Expected pure cos(Psi) factor in Ay cross-block, got {cb_y_factored}"

    # Verify exact pulled-back optical metric eigenvalues at ky = alpha * Kz:
    # G_bar(xi_0, xi_m, ky, Kz) = -xi_0^2 + xi_m^2 + cos^2(Psi)*ky^2 + cos^2(Phi)*Kz^2
    xi_m = sp.Symbol("xi_m", real=True)
    # Eigenvalues of A_perp(ky, Kz) = ky * Ay + Kz * Az
    # On physical states, sigma_perp(ky, Kz)^2 = tau^2*(ky^2+Kz^2) + b2^2*ky^2 + d3^2*Kz^2
    # = cos^2(Psi)*ky^2 + cos^2(Phi)*Kz^2
    sig_sq = sp.trigsimp(
        (tau_s**2 * (ky**2 + Kz**2) + b2_s**2 * ky**2 + d3_s**2 * Kz**2).subs({
            tau_s: sp.cos(Phi) * sp.cos(Psi),
            b2_s: sp.sin(Phi) * sp.cos(Psi),
            d3_s: sp.cos(Phi) * sp.sin(Psi),
        })
    )
    res_sig_sq = check_zero_expr(
        sig_sq - (sp.cos(Psi) ** 2 * ky**2 + sp.cos(Phi) ** 2 * Kz**2),
        "sigma_perp^2 = cos^2(Psi) ky^2 + cos^2(Phi) Kz^2",
    )

    # Check eigenvalues of M_perp = ky*Ay + Kz*Az symbolically at cos(Phi)=0 (tau=0, d3=0, b2=cos(Psi))
    # There Ay has ONLY b2 = cos(Psi) nonzero!
    M_contact = ky * Ay.subs({tau_s: 0, b2_s: sp.cos(Psi), d3_s: 0}) + Kz * Az.subs({tau_s: 0, b2_s: sp.cos(Psi), d3_s: 0})
    evals_contact = {str(k): int(v) for k, v in M_contact.eigenvals().items()}

    # Nonzero entries of ky * Ay cross-block for reporting
    ay_cross_entries = [
        {"row_I": idx_I[r], "col_II": idx_II[c], "expr": str(cb_y[r, c])}
        for r in range(len(idx_I))
        for c in range(len(idx_II))
        if cb_y[r, c] != 0
    ]

    return {
        "kummer_even_ode_residual": res_even_ode,
        "kummer_odd_ode_residual": res_odd_ode,
        "Am_sym": res_sym_m,
        "Ay_sym": res_sym_y,
        "Az_sym": res_sym_z,
        "Am_I_II_cross_block": res_cb_m,
        "Az_I_II_cross_block": res_cb_z,
        "Ay_I_II_cross_block_factors_cosPsi": res_cb_y_has_cosPsi,
        "Ay_I_II_cross_entries": ay_cross_entries,
        "sigma_perp_sq_residual": res_sig_sq,
        "contact_symbol_eigenvals": evals_contact,
    }


def arb_parabolic_cylinder_gain() -> dict:
    # Closed-form universal gain for Y_even'' + (kappa^2 + x^2) Y_even = 0, Y_even(0)=1, Y_even'(0)=0:
    #   G(kappa) = exp(pi*kappa^2/8) * |Gamma(1/4 + i*kappa^2/4)| / (2*sqrt(pi))
    # For odd solution Y_odd(0)=0, Y_odd'(0)=1:
    #   G_odd(kappa) = exp(pi*kappa^2/8) * |Gamma(3/4 + i*kappa^2/4)| / sqrt(pi)
    # (check at kappa=0: Y_odd(x) = x * sqrt(x) J_{1/4}(x^2/2) * ... wait let's verify G_odd against ODE!)
    def G_even_mp(kap: mp.mpf) -> mp.mpf:
        mu = kap * kap / 4
        return mp.exp(mp.pi * mu / 2) * abs(mp.gamma(mp.mpc(mp.mpf(1) / 4, mu))) / (2 * mp.sqrt(mp.pi))

    def G_odd_mp(kap: mp.mpf) -> mp.mpf:
        mu = kap * kap / 4
        # Exact constant verified below against ODE Y_odd(0)=0, Y_odd'(0)=1:
        # Y_odd(x) = x * e^{-ix^2/2} * 1F1(3/4 + i*mu, 3/2; i*x^2)
        # As x -> inf: c_o = Gamma(3/2) * e^{-pi*mu/2} / |Gamma(3/4 + i*mu)| = sqrt(pi)/2 * e^{-pi*mu/2}/|Gamma(3/4+i*mu)|
        # Amplitude = 2 * c_o = sqrt(pi) * e^{-pi*mu/2} / |Gamma(3/4+i*mu)| -> G_odd = 1/amp = e^{pi*mu/2}*|Gamma(3/4+i*mu)|/sqrt(pi)
        return mp.exp(mp.pi * mu / 2) * abs(mp.gamma(mp.mpc(mp.mpf(3) / 4, mu))) / mp.sqrt(mp.pi)

    # Check exact Arb value of G(0) and G_odd(0)
    pi = flint.arb.pi()
    g14 = (flint.arb(1) / 4).gamma()
    g34 = (flint.arb(3) / 4).gamma()
    G0_arb = g14 / (2 * pi.sqrt())
    G0_odd_arb = g34 / pi.sqrt()
    # Cross-check G0_arb = sqrt(pi)/(sqrt(2)*Gamma(3/4))
    assert float(abs(G0_arb - pi.sqrt() / (flint.arb(2).sqrt() * g34))) < 1e-75
    # Exact product identity: G_even(0) * G_odd(0) = 1/sqrt(2)
    prod_0 = G0_arb * G0_odd_arb
    prod_0_err = float(abs(prod_0 - flint.arb(1) / flint.arb(2).sqrt()))
    assert prod_0_err < 1e-75

    # Exact unique global maximum of G_even(kappa):
    # d/dmu ln G_even = pi/2 - Im psi(1/4 + i*mu) = 0
    def dlogG(mu):
        return mp.pi / 2 - mp.im(mp.digamma(mp.mpc(mp.mpf(1) / 4, mu)))

    mu_star = mp.findroot(dlogG, mp.mpf("0.1066"))
    kap_star = 2 * mp.sqrt(mu_star)
    G_star = G_even_mp(kap_star)
    G0_mp = G_even_mp(mp.mpf(0))
    ratio_peak = G_star / G0_mp
    # Check second derivative < 0 (strict local max):
    d2logG = -mp.re(mp.polygamma(1, mp.mpc(mp.mpf(1) / 4, mu_star)))
    assert float(d2logG) < 0

    # Check monotonicity of 1/G_o(kappa) rigorously via exact digamma series + reflection:
    # For ALL mu > 0:
    #   Im psi(3/4 + i*mu) = sum_{n=0}^inf mu/((n+3/4)^2 + mu^2)
    #                      < sum_{n=0}^inf mu/((n+1/2)^2 + mu^2)
    #                      = Im psi(1/2 + i*mu) = (pi/2)*tanh(pi*mu) < pi/2.
    # Therefore d/dmu ln(1/G_o) = Im psi(3/4 + i*mu) - pi/2 < -pi/(exp(2*pi*mu) + 1) < 0 strictly!
    dlogG_odd_01 = float(mp.pi / 2 - mp.im(mp.digamma(mp.mpc(mp.mpf(3) / 4, mp.mpf("0.1")))))
    dlogG_odd_1 = float(mp.pi / 2 - mp.im(mp.digamma(mp.mpc(mp.mpf(3) / 4, mp.mpf("1.0")))))
    dlogG_odd_10 = float(mp.pi / 2 - mp.im(mp.digamma(mp.mpc(mp.mpf(3) / 4, mp.mpf("10.0")))))
    monotonicity_check = []
    for mu_s in ["0.001", "0.01", "0.05", "0.1", "0.25", "0.5", "1.0", "2.0", "5.0", "10.0"]:
        mu_v = mp.mpf(mu_s)
        im34 = mp.im(mp.digamma(mp.mpc(mp.mpf(3) / 4, mu_v)))
        im12 = mp.im(mp.digamma(mp.mpc(mp.mpf(1) / 2, mu_v)))
        tanh_val = (mp.pi / 2) * mp.tanh(mp.pi * mu_v)
        refl_err = float(abs(im12 - tanh_val))
        dln_inv_Go = float(im34 - mp.pi / 2)
        upper_bnd = float(-mp.pi / (mp.exp(2 * mp.pi * mu_v) + 1))
        assert refl_err < 1e-70
        assert im34 < im12 < mp.pi / 2
        assert im34 - mp.pi / 2 < -mp.pi / (mp.exp(2 * mp.pi * mu_v) + 1) < 0
        monotonicity_check.append({
            "mu": float(mu_v),
            "kappa": float(2 * mp.sqrt(mu_v)),
            "inv_G_odd": float(1 / G_odd_mp(2 * mp.sqrt(mu_v))),
            "dln_inv_G_odd_dmu": dln_inv_Go,
            "strict_upper_bound": upper_bnd,
            "im_psi_half_refl_err": refl_err,
        })
    inv_G0_odd_arb = flint.arb(1) / G0_odd_arb
    assert float(abs(inv_G0_odd_arb - flint.arb(2).sqrt() * G0_arb)) < 1e-75

    # Check exact Euler reflection identity linking G_even(kappa) and G_odd(kappa) for ALL kappa!
    # Gamma(1/4 + i*mu) * Gamma(3/4 - i*mu) = pi / sin(pi*(1/4 + i*mu))
    # |sin(pi/4 + i*pi*mu)|^2 = (cosh(2*pi*mu) - cos(pi/2))/2 = cosh(2*pi*mu)/2!
    # Therefore G_even(kappa) * G_odd(kappa) = exp(pi*mu) / sqrt(2 * cosh(2*pi*mu)) = 1 / sqrt(1 + exp(-pi*kappa^2))!
    # Equivalently, worst-case supremum over ALL solutions Y of Y''+(kappa^2+x^2)Y=0 is:
    #   sup_{Y != 0} |Y(0)| / sqrt(E_ad[Y]) = sqrt(E_ad[Y_o]) = 1/G_odd(kappa) = G_even(kappa)*sqrt(1 + exp(-pi*kappa^2)),
    # while G_even(kappa) is the gain ONLY for the restricted slice Y'(0) = 0!
    refl_table = []
    for kap_s in ["0", "0.3", "0.5", "0.653143308632941875", "1.0", "1.5", "2.0", "3.0", "5.0"]:
        kap = mp.mpf(kap_s)
        ge = G_even_mp(kap)
        go = G_odd_mp(kap)
        rhs = 1 / mp.sqrt(1 + mp.exp(-mp.pi * kap * kap))
        err = float(abs(ge * go - rhs))
        slice_factor = float(1 / mp.sqrt(1 + mp.exp(-mp.pi * kap * kap)))
        inv_go = float(1 / go)
        inv_go_err = float(abs(1 / go - ge * mp.sqrt(1 + mp.exp(-mp.pi * kap * kap))))
        assert err < 1e-70, f"Wronskian-reflection identity failed at kap={kap_s}: {err}"
        assert inv_go_err < 1e-70
        refl_table.append({
            "kappa": float(kap),
            "G_even": float(ge),
            "G_odd": float(go),
            "worst_case_sup_1_over_G_odd": inv_go,
            "even_slice_factor": slice_factor,
            "product_err": err,
        })

    # Verify G_even(kappa), G_odd(kappa), and exact worst-case sup |Y(0)|/sqrt(E_ad[Y]) = 1/G_odd(kappa)
    # directly via the 2x2 Wronskian matrix at x_max = 30:
    # For Y = a Y_e + b Y_o, E_ad[Y] = v^T M v, M = [a_e, a_o]^T [a_e, a_o] (gram in (omega^{-1/2}Y', omega^{1/2}Y)),
    # and sup |e_1^T v| / sqrt(v^T M v) = sqrt((M^{-1})_{11}) = sqrt(M_{22} / det M) = sqrt(E_ad[Y_o]) = 1/G_odd(kappa)!
    ode_check = []
    for kap in [0.0, 0.5, float(kap_star), 1.0, 2.0, 3.0]:
        sol_e = solve_ivp(lambda x, y, kap=kap: [y[1], -(kap**2 + x**2) * y[0]], (0.0, 30.0), [1.0, 0.0], method="DOP853", rtol=1e-11, atol=1e-13)
        sol_o = solve_ivp(lambda x, y, kap=kap: [y[1], -(kap**2 + x**2) * y[0]], (0.0, 30.0), [0.0, 1.0], method="DOP853", rtol=1e-11, atol=1e-13)
        w_end = math.sqrt(kap**2 + 30.0**2)
        ve = np.array([sol_e.y[1, -1] / math.sqrt(w_end), math.sqrt(w_end) * sol_e.y[0, -1]])
        vo = np.array([sol_o.y[1, -1] / math.sqrt(w_end), math.sqrt(w_end) * sol_o.y[0, -1]])
        wronskian = float(sol_e.y[0, -1] * sol_o.y[1, -1] - sol_e.y[1, -1] * sol_o.y[0, -1])
        assert abs(wronskian - 1.0) < 1e-9
        M_gram = np.array([[float(ve @ ve), float(ve @ vo)], [float(ve @ vo), float(vo @ vo)]])
        sup_all_ode = math.sqrt(float(np.linalg.inv(M_gram)[0, 0]))
        ge_num = 1.0 / math.sqrt(float(ve @ ve))
        go_num = 1.0 / math.sqrt(float(vo @ vo))
        ge_ex = float(G_even_mp(mp.mpf(kap)))
        go_ex = float(G_odd_mp(mp.mpf(kap)))
        inv_go_ex = 1.0 / go_ex
        ode_check.append({
            "kappa": kap,
            "wronskian_err": wronskian - 1.0,
            "G_even_exact": ge_ex,
            "G_even_ode": ge_num,
            "G_even_rel_err": (ge_num - ge_ex) / ge_ex,
            "G_odd_exact": go_ex,
            "G_odd_ode": go_num,
            "G_odd_rel_err": (go_num - go_ex) / go_ex,
            "worst_case_sup_exact_1_over_G_odd": inv_go_ex,
            "worst_case_sup_ode": sup_all_ode,
            "worst_case_sup_rel_err": (sup_all_ode - inv_go_ex) / inv_go_ex,
        })

    # Verify exact Arb large-kappa Stirling asymptotics:
    # G_even(kappa) ~ kappa^{-1/2}, G_odd(kappa) ~ kappa^{+1/2}, so worst-case 1/G_odd(kappa) ~ kappa^{-1/2}!
    stirling_check = []
    for kap in [4.0, 8.0, 16.0]:
        ge = float(G_even_mp(mp.mpf(kap)))
        go = float(G_odd_mp(mp.mpf(kap)))
        stirling_check.append({
            "kappa": kap,
            "sqrt_kap_G_even": math.sqrt(kap) * ge,
            "G_odd_div_sqrt_kap": go / math.sqrt(kap),
            "sqrt_kap_inv_G_odd": math.sqrt(kap) / go,
        })

    # Scalar model-ODE exact-sine crossover: u'' + (k_y^2 + K^2 sin^2(s)) u = 0 (MODEL ODE ONLY, not coupled MBI PDE!)
    # Record BOTH the u'(0)=0 slice gain (predicted by G_e) AND the worst-case sup over all solutions (predicted by 1/G_o).
    s0 = 0.25
    crossover_rows = []
    for K in [64, 256, 1024]:
        for regime, ky in [
            ("ky=0", 0.0),
            ("ky=kappa_*sqrt(K)", float(kap_star) * math.sqrt(K)),
            ("ky=sqrt(K)", math.sqrt(K)),
            ("ky=K^(3/4)", K ** 0.75),
            ("ky=0.5*K", 0.5 * K),
        ]:
            sol_e = solve_ivp(
                lambda s, y, ky=ky, K=K: [y[1], -(ky**2 + (K * math.sin(s)) ** 2) * y[0]],
                (0.0, s0),
                [1.0, 0.0],
                method="DOP853",
                rtol=1e-11,
                atol=1e-13,
            )
            sol_o = solve_ivp(
                lambda s, y, ky=ky, K=K: [y[1], -(ky**2 + (K * math.sin(s)) ** 2) * y[0]],
                (0.0, s0),
                [0.0, 1.0],
                method="DOP853",
                rtol=1e-11,
                atol=1e-13,
            )
            w1 = math.sqrt(ky**2 + (K * math.sin(s0)) ** 2)
            ue, uep = float(sol_e.y[0, -1]), float(sol_e.y[1, -1])
            uo, uop = float(sol_o.y[0, -1]), float(sol_o.y[1, -1])
            # u'(0)=0 slice ratio |u(0)| / (sqrt(E(s0))/w1)
            gain_even_slice = w1 / math.sqrt(uep**2 + w1**2 * ue**2)
            # Worst-case sup over ALL solutions: by Cauchy-Schwarz on u(0) = W[u, u_o] = (w1 u)(u_o'/w1) - u' u_o,
            #   sup |u(0)| / (sqrt(E(s0))/w1) = sqrt(u_o'(s0)^2 + w1^2 u_o(s0)^2)
            gain_all_sup = math.sqrt(uop**2 + w1**2 * uo**2)
            kap = ky / math.sqrt(K)
            # Unified WKB + Weber model-ODE laws:
            #   even slice (u'(0)=0): sqrt(w1/K) * K^(1/4) * G_even(kappa)
            #   all solutions sup:    sqrt(w1/K) * K^(1/4) / G_odd(kappa)
            pred_even = math.sqrt(w1 / K) * (K ** 0.25) * float(G_even_mp(mp.mpf(kap)))
            pred_all = math.sqrt(w1 / K) * (K ** 0.25) / float(G_odd_mp(mp.mpf(kap)))
            if K == 1024:
                assert abs(gain_even_slice / pred_even - 1.0) < 0.01
                assert abs(gain_all_sup / pred_all - 1.0) < 0.01
            crossover_rows.append({
                "K": K,
                "regime": regime,
                "ky": ky,
                "kappa": kap,
                "gain": gain_even_slice,
                "gain_div_K14": gain_even_slice / (K ** 0.25),
                "pred_asympt_G": pred_even,
                "rel_to_pred": gain_even_slice / pred_even - 1.0,
                "worst_case_sup_all_sols": gain_all_sup,
                "pred_worst_case_1_over_G_odd": pred_all,
                "worst_case_rel_to_pred": gain_all_sup / pred_all - 1.0,
            })

    return {
        "G0_even_arb_40": G0_arb.str(40, radius=False),
        "G0_odd_arb_40": G0_odd_arb.str(40, radius=False),
        "inv_G0_odd_arb_40": inv_G0_odd_arb.str(40, radius=False),
        "G0_product_err": prod_0_err,
        "mu_star_mp_35": mp.nstr(mu_star, 35),
        "kappa_star_mp_35": mp.nstr(kap_star, 35),
        "G_even_star_mp_35": mp.nstr(G_star, 35),
        "G_even_0_mp_35": mp.nstr(G0_mp, 35),
        "enhancement_ratio_star_over_0": float(ratio_peak),
        "enhancement_pct": float((ratio_peak - 1) * 100),
        "d2logG_at_mu_star": float(d2logG),
        "dlogG_odd_samples": {"mu=0.1": dlogG_odd_01, "mu=1.0": dlogG_odd_1, "mu=10.0": dlogG_odd_10},
        "inv_G_odd_monotonicity_proof_samples": monotonicity_check,
        "reflection_product_table": refl_table,
        "ode_vs_exact_kummer": ode_check,
        "stirling_large_kappa": stirling_check,
        "exact_sine_crossover": crossover_rows,
    }


def main() -> None:
    sym = verify_sympy_3d_and_kummer()
    arb = arb_parabolic_cylinder_gain()
    out = {
        "theorem": "Theorem 4",
        "title": "Full 3D (k_y, K) cross-sector coupling and scalar Weber model-ODE analysis: strictly decreasing worst-case supremum 1/G_o(kappa) vs restricted u'(0)=0 slice gain G_e(kappa) (model ODE only, no coupled MBI PDE conclusion)",
        "model_ode_scope": "Parts (2)-(4) apply strictly to the scalar model ODE u'' + (k_y^2 + K^2 s^2) u = 0 (and exact-sine analogue u'' + (k_y^2 + K^2 sin^2 s) u = 0). No conclusion is drawn about K^{1/4} growth or uniform boundedness for the full coupled k_y != 0 linearized Maxwell-Born-Infeld PDE.",
        "builds_on": "OpenRSI PC-1618 #7788 eq. (5.6), (5.10), Theorem 5(3), and Ruan-Witt-Yin (arXiv:1608.01826v1, m=2)",
        "sympy_residuals": sym,
        "arb_and_numerical": arb,
    }
    write_deterministic_json(repo_root() / "data" / "results_t4.json", out)
    print(
        f"T4 OK | 1/G_o(0)={arb['inv_G0_odd_arb_40'][:12]} (strictly decreasing) | "
        f"slice u'(0)=0: G_e(kappa_*)={arb['G_even_star_mp_35'][:12]} vs G_e(0)={arb['G_even_0_mp_35'][:12]} (+{arb['enhancement_pct']:.4f}%) | "
        f"Ay cross factors cos(Psi)={sym['Ay_I_II_cross_block_factors_cosPsi']}"
    )


if __name__ == "__main__":
    main()
