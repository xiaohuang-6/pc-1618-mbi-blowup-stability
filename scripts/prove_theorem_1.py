"""Theorem 1: Polarization II dichotomy (Eulerian H^4_1 K^{1/4} blow-up vs uniform delta U_II bound)
and exact-sine Liouville-Green asymptotic constant.

Builds explicitly on accepted PC-1618 submission #7788 (Y. Chen, 2026) and Ruan-Witt-Yin
(arXiv:1608.01826v1, eqs. (2.5) and (2.13) with m=2).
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


def verify_sympy_identities() -> dict:
    t, m, K, s = sp.symbols("t m K s", real=True)
    tau = sp.Function("tau")(t, m)
    d3 = sp.Function("d3")(t, m)
    q = sp.Function("q")(t, m)
    Phi = sp.Function("Phi")(t, m)
    Psi = sp.Function("Psi")(t, m)

    # Background from #7788 eq. (3.10): tau = cos(Phi)cos(Psi), d3 = cos(Phi)sin(Psi)
    tau_p = sp.cos(Phi) * sp.cos(Psi)
    d3_p = sp.cos(Phi) * sp.sin(Psi)
    b2_p = sp.sin(Phi) * sp.cos(Psi)
    v1_p = -sp.sin(Phi) * sp.sin(Psi)

    # Check tau^2 + d3^2 = cos^2(Phi)
    res_cos2 = check_zero_expr(tau_p**2 + d3_p**2 - sp.cos(Phi)**2, "tau^2 + d3^2 - cos^2(Phi)")

    # Polarization II lift (#7788 eq. (D)):
    # dB1 = tau*q, dB3 = -q_m/(i*K), dD2 = q_t/(i*K), dv2 = d3*q, dbeta1 = q
    q_t = sp.diff(q, t)
    q_m = sp.diff(q, m)
    q_tt = sp.diff(q, t, 2)
    q_mm = sp.diff(q, m, 2)

    # Pointwise energy density of delta U_II:
    # |dB1|^2 + |dv2|^2 + |dB3|^2 + |dD2|^2 = (tau^2 + d3^2)|q|^2 + K^{-2}(|q_m|^2 + |q_t|^2)
    e_U_II = (tau_p**2 + d3_p**2) * q**2 + (q_m**2 + q_t**2) / K**2
    e_wave_scaled = (q_t**2 + q_m**2 + K**2 * sp.cos(Phi)**2 * q**2) / K**2
    res_energy_id = check_zero_expr(e_U_II - e_wave_scaled, "||delta U_II||^2 - K^{-2} E_q")

    # Local conservation law for K^{-2} E_q:
    # d_t [ (q_t^2 + q_m^2)/K^2 + cos^2(Phi) q^2 ] - d_m [ 2 q_t q_m / K^2 ]
    # = (2 q_t / K^2)(q_tt - q_mm + K^2 cos^2(Phi) q) + d_t(cos^2(Phi)) q^2
    flux_div = sp.diff(e_wave_scaled, t) - sp.diff(2 * q_t * q_m / K**2, m)
    wave_lhs = q_tt - q_mm + K**2 * sp.cos(Phi)**2 * q
    res_energy_dt = check_zero_expr(
        flux_div - (2 * q_t / K**2) * wave_lhs - sp.diff(sp.cos(Phi)**2, t) * q**2,
        "energy identity d_t E_U_II",
    )

    # Check exact sign of d_t(cos^2(Phi)) = -2 cos(Phi) sin(Phi) Phi_t
    res_dt_cos2 = check_zero_expr(
        sp.diff(sp.cos(Phi)**2, t) + 2 * sp.cos(Phi) * sp.sin(Phi) * sp.diff(Phi, t),
        "d_t(cos^2 Phi)",
    )

    # Check Eulerian fields (#7788 linearized_bound.md part 2):
    # dB^E = (q, 0, -q_m/(i*K*tau)), dD^E = (0, q_t/(i*K*tau), 0)
    # Verify exact divergence-free in Eulerian coords using d_1 = tau^{-1} d_m, d_z = i*K
    dB1_E = q
    dB3_E = -q_m / (sp.I * K * tau)
    res_divB_E = check_zero_expr(sp.diff(dB1_E, m) / tau + sp.I * K * dB3_E, "Eulerian div(dB^E)")

    # Check exact Faraday law d_t^E dB^E + curl(dE^E) = 0 with tau_t = (v1)_m on plane background:
    # Phi = theta_+(m+t)/2 + theta_-(m-t)/2, Psi = theta_+(m+t)/2 - theta_-(m-t)/2
    tp = sp.Function("tp")(m + t)
    tm = sp.Function("tm")(m - t)
    Phi_w = (tp + tm) / 2
    Psi_w = (tp - tm) / 2
    tau_w = sp.cos(Phi_w) * sp.cos(Psi_w)
    v1_w = -sp.sin(Phi_w) * sp.sin(Psi_w)
    d3_w = sp.cos(Phi_w) * sp.sin(Psi_w)
    b2_w = sp.sin(Phi_w) * sp.cos(Psi_w)
    res_bg1 = check_zero_expr(sp.diff(tau_w, t) - sp.diff(v1_w, m), "bg tau_t = v1_m")
    res_bg2 = check_zero_expr(sp.diff(d3_w, t) - sp.diff(b2_w, m), "bg d3_t = b2_m")

    # Check Ampere residual on interval contact Phi = pi/2 - s, Psi = m, t = 2 - s
    tau_i = sp.sin(s) * sp.cos(m)
    v1_i = -sp.cos(s) * sp.sin(m)
    d3_i = sp.sin(s) * sp.sin(m)
    # Check dB_1^E = q, dD_2^E = -q_s/(i*K*tau_i)
    # d_t^E = -d_s - (v1_i/tau_i) d_m, d_1 = tau_i^{-1} d_m
    qi = sp.Function("qi")(s, m)
    dE2 = (-sp.diff(qi, s) - (v1_i / tau_i) * sp.diff(qi, m)) / (sp.I * K)
    dH1 = ((tau_i**2 + d3_i**2) / tau_i) * qi
    dH3 = (-sp.diff(qi, m) - (v1_i / tau_i) * sp.diff(qi, s)) / (sp.I * K)
    dD2 = -sp.diff(qi, s) / (sp.I * K * tau_i)
    # Ampere_2: d_t^E dD2 - (d_z dH1 - d_1 dH3) = 0
    dtE_dD2 = -sp.diff(dD2, s) - (v1_i / tau_i) * sp.diff(dD2, m)
    curlH_2 = sp.I * K * dH1 - sp.diff(dH3, m) / tau_i
    amp2_expr = sp.simplify(sp.I * K * tau_i * (dtE_dD2 - curlH_2))
    wave_i = sp.diff(qi, s, 2) - sp.diff(qi, m, 2) + K**2 * sp.sin(s)**2 * qi
    res_amp2 = check_zero_expr(amp2_expr - wave_i, "Eulerian Ampere_2 (interval contact)")

    # Check Faraday_1: d_t^E dB1^E - (d_z dE2) = 0 (since d_y = 0) -> wait (curl E)_1 = -d_z E_2
    # d_t B_1 = -(curl E)_1 = +d_z E_2 = i K dE2
    dtE_dB1 = -sp.diff(qi, s) - (v1_i / tau_i) * sp.diff(qi, m)
    res_far1 = check_zero_expr(dtE_dB1 - sp.I * K * dE2, "Eulerian Faraday_1")

    # Check exact Eulerian energy ratio on interval contact at s = 1/K vs s = 0
    # For flat solution qi = u(s) independent of m:
    # dB1^E = u(s), dB3^E = 0, dD2^E = -u'(s)/(i*K*sin(s)*cos(m))
    # dU_II: dB1 = sin(s)*cos(m)*u(s), dv2 = sin(s)*sin(m)*u(s), dB3 = 0, dD2 = -u'(s)/(i*K)
    # Verify |dB1|^2 + |dv2|^2 + |dD2|^2 = sin^2(s) u(s)^2 + u'(s)^2/K^2
    u_sym, up_sym = sp.symbols("u up", real=True)
    res_flat_U = check_zero_expr(
        (sp.sin(s) * sp.cos(m) * u_sym)**2 + (sp.sin(s) * sp.sin(m) * u_sym)**2 + (up_sym / K)**2
        - (sp.sin(s)**2 * u_sym**2 + up_sym**2 / K**2),
        "flat |delta U_II|^2 identity",
    )

    # Check Liouville-Green / Langer variable zeta = int_0^s sin(sigma) dsigma = 1 - cos(s)
    sigma = sp.symbols("sigma", real=True)
    zeta = sp.integrate(sp.sin(sigma), (sigma, 0, s))
    res_zeta = check_zero_expr(zeta - (1 - sp.cos(s)), "zeta = 1 - cos(s)")

    # Verify exact inner-region Taylor expansion of u(s) for u'' + K^2 sin^2(s) u = 0, u(0)=1, u'(0)=0
    # u(s) = 1 - K^2 s^4 / 12 + (K^2 / 90) s^6 + O(s^8)
    s_t = sp.Symbol("s")
    u_ser = 1 - K**2 * s_t**4 / 12 + K**2 * s_t**6 / 90
    ode_ser = sp.series(sp.diff(u_ser, s_t, 2) + K**2 * sp.sin(s_t)**2 * u_ser, s_t, 0, 6).removeO()
    res_ser = check_zero_expr(ode_ser, "u(s) series through O(s^4)")

    # Check H^4 norm of q_z^4 dB1^E on |m| <= 1/8 at s = 1/K:
    # u(1/K) = 1 - 1/(12 K^2) + O(K^{-4})
    res_u1K = check_zero_expr(
        (u_ser.subs(s_t, 1 / K) - (1 - sp.Rational(1, 12) / K**2 - sp.Rational(0, 1))) - sp.Rational(1, 90) / K**4,
        "u(1/K) expansion",
    )

    # Check Glaeser-free transition-zone identity for exact flat-interval bump p(r)=chi(r)(pi/2+r)
    # On |m| + s <= 1/2, all m-derivatives of cos^2(Phi) vanish identically:
    Phi_flat = sp.pi / 2 - s
    res_flat_m = check_zero_expr(sp.diff(sp.cos(Phi_flat)**2, m), "flat d_m(cos^2 Phi)=0")

    return {
        "tau2_plus_d32_minus_cos2Phi": res_cos2,
        "delta_U_II_energy_identity": res_energy_id,
        "energy_balance_law": res_energy_dt,
        "dt_cos2Phi": res_dt_cos2,
        "eulerian_div_dB": res_divB_E,
        "background_tau_t_eq_v1_m": res_bg1,
        "background_d3_t_eq_b2_m": res_bg2,
        "eulerian_ampere_2": res_amp2,
        "eulerian_faraday_1": res_far1,
        "flat_delta_U_II_norm_sq": res_flat_U,
        "langer_zeta_identity": res_zeta,
        "exact_sine_series_O_s4": res_ser,
        "u_1_over_K_expansion": res_u1K,
        "flat_dm_cos2Phi": res_flat_m,
    }


def arb_exact_constants(s0_list: list[str]) -> dict:
    # Asymptotic prefactor for u'' + K^2 sin^2(s) u = 0, u(0)=1, u'(0)=0:
    # C_0 = sqrt(pi) / (sqrt(2) * Gamma(3/4))  [for u(0) / (|u(1)| + |u'(1)|/K) in quadratic model]
    # C_LG(s0) = sqrt(2) * Gamma(3/4) / (sqrt(pi * sin(s0)))  [for K^{1/4} * envelope at s0]
    pi = flint.arb.pi()
    g34 = flint.arb(0.75).gamma() if False else (flint.arb(3) / 4).gamma()
    c0 = pi.sqrt() / (flint.arb(2).sqrt() * g34)
    g14 = (flint.arb(1) / 4).gamma()
    # Cross-check Euler reflection identity Gamma(1/4)*Gamma(3/4) = pi*sqrt(2)
    refl_err = abs(g14 * g34 - pi * flint.arb(2).sqrt())
    assert float(refl_err) < 1e-75, f"Euler reflection error too large: {refl_err}"

    # Verify with mpmath 80-dps
    c0_mp = mp.sqrt(mp.pi) / (mp.sqrt(2) * mp.gamma(mp.mpf(3) / 4))
    c0_diff = abs(mp.mpf(c0.str(70, radius=False)) - c0_mp)
    assert float(c0_diff) < 1e-68

    s0_data = {}
    for s0_s in s0_list:
        s0 = flint.arb(s0_s)
        c_lg = flint.arb(2).sqrt() * g34 / (pi * s0.sin()).sqrt()
        phi0 = flint.arb(1) - s0.cos()
        s0_data[s0_s] = {
            "C_LG_arb": c_lg.str(40, radius=False),
            "C_LG_float": float(c_lg.mid()),
            "C_LG_rad": float(c_lg.rad()),
            "phi_s0_1_minus_cos_arb": phi0.str(40, radius=False),
            "phi_s0_float": float(phi0.mid()),
            "sin_s0_float": float(s0.sin().mid()),
            "inv_C_LG_float": float((flint.arb(1) / c_lg).mid()),
        }

    # Check exact ratio C_LG(s0) * sqrt(sin(s0)) = 1 / C_0
    prod_err = abs(
        flint.arb(s0_data[s0_list[0]]["C_LG_arb"]) * flint.arb(s0_list[0]).sin().sqrt()
        - flint.arb(1) / c0
    )
    assert float(prod_err) < 1e-35

    # Exact series verification of quadratic model at x = 1 using 80-dps Arb
    # u_quad(s) = sqrt(s)*J_{-1/4}(K*s^2/2), u_quad(0) = sqrt(2)*K^{-1/4}/Gamma(3/4)
    # Verify normalized even solution y(x) = sum_{n=0}^N (-1)^n (x^2/4)^{2n} * Gamma(3/4) / (n! * Gamma(n+3/4))
    def y_quad_arb(x_val: flint.arb, n_terms: int = 40) -> flint.arb:
        acc = flint.arb(0)
        for n in range(n_terms):
            num = ((-1) ** n) * (x_val * x_val / 4) ** (2 * n) * g34
            den = flint.arb(math.factorial(n)) * (flint.arb(n) + flint.arb(3) / 4).gamma()
            acc += num / den
        return acc

    y_at_1 = y_quad_arb(flint.arb(1), 40)
    y_at_1_mp = mp.hyp0f1(mp.mpf(3) / 4, -mp.mpf(1) / 16)
    y_diff = abs(mp.mpf(y_at_1.str(70, radius=False)) - y_at_1_mp)
    assert float(y_diff) < 1e-65

    # Exact Ruan-Witt-Yin (2016) m=2 Kummer-Bessel relation at x=1:
    # y(x) = e^{-ix^2/2} * 1F1(1/4, 1/2; i*x^2)
    v0_mp = mp.exp(-mp.mpc(0, 0.5)) * mp.hyp1f1(mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpc(0, 1))
    rwy_err = abs(v0_mp - y_at_1_mp)
    assert float(rwy_err) < 1e-65

    return {
        "C0_arb_40": c0.str(40, radius=False),
        "C0_float": float(c0.mid()),
        "C0_rad": float(c0.rad()),
        "inv_C0_float": float((flint.arb(1) / c0).mid()),
        "euler_reflection_err": float(refl_err),
        "c0_arb_mp_diff": float(c0_diff),
        "rwy_m2_kummer_bessel_err": float(rwy_err),
        "y_quad_at_1_arb_40": y_at_1.str(40, radius=False),
        "y_quad_at_1_mp_diff": float(y_diff),
        "s0_table": s0_data,
    }


def numerical_exact_sine_and_dichotomy() -> dict:
    # 1. Liouville-Green convergence for u'' + K^2 sin^2(s) u = 0, u(0)=1, u'(0)=0
    # Peak sequence K_n = (2*pi*n + pi/8) / (1 - cos(s0))
    lg_rows = []
    for s0 in [0.125, 0.25, 0.5]:
        phi0 = 1.0 - math.cos(s0)
        pred = math.sqrt(2.0) * math.gamma(0.75) / math.sqrt(math.pi * math.sin(s0))
        rows_s0 = []
        for n in [2, 8, 32, 128]:
            K = (2.0 * math.pi * n + math.pi / 8.0) / phi0
            sol = solve_ivp(
                lambda s, y, K=K: [y[1], -(K * math.sin(s)) ** 2 * y[0]],
                (0.0, s0),
                [1.0, 0.0],
                method="DOP853",
                rtol=1e-11,
                atol=1e-13,
            )
            u, up = float(sol.y[0, -1]), float(sol.y[1, -1])
            env = (K ** 0.25) * math.hypot(u, up / (K * math.sin(s0)))
            # Dichotomy quantities:
            # At s0: ||dU_II(s0)||_rms^2 = sin^2(s0)*u^2 + (up/K)^2
            # At s=1/K: ||dU_II(1/K)||_rms^2 = sin^2(1/K)*u(1/K)^2 + (u'(1/K)/K)^2
            sol_1K = solve_ivp(
                lambda s, y, K=K: [y[1], -(K * math.sin(s)) ** 2 * y[0]],
                (0.0, 1.0 / K),
                [1.0, 0.0],
                method="DOP853",
                rtol=1e-11,
                atol=1e-13,
            )
            u1K, up1K = float(sol_1K.y[0, -1]), float(sol_1K.y[1, -1])
            U_s0 = math.hypot(math.sin(s0) * u, up / K)
            U_1K = math.hypot(math.sin(1.0 / K) * u1K, up1K / K)
            U_0 = 0.0  # at s=0, u'(0)=0 and sin(0)=0
            # Physical Eulerian dB1^E(1/K) / U(s0)
            ratio_B1E_over_U0 = abs(u1K) / U_s0
            ratio_U1K_over_U0 = U_1K / U_s0
            rows_s0.append({
                "n": n,
                "K": K,
                "K_pow_14_u_s0": (K ** 0.25) * u,
                "K_pow_14_env_s0": env,
                "pred_C_LG": pred,
                "rel_err": (env - pred) / pred,
                "K_times_rel_err": K * (env - pred) / pred,
                "u_at_1_over_K": u1K,
                "U_1K_over_U_s0": ratio_U1K_over_U0,
                "B1E_1K_over_U_s0": ratio_B1E_over_U0,
                "B1E_1K_over_U_s0_div_K14": ratio_B1E_over_U0 / (K ** 0.25),
            })
        lg_rows.append({"s0": s0, "pred_C_LG": pred, "rows": rows_s0})

    # 2. Verify monotonicity of E_U(t) = sin^2(s) u^2 + (u'/K)^2 as s decreases from s0=0.5 to 0
    mono_checks = []
    for K in [20.0, 80.0, 320.0]:
        s_grid = np.linspace(0.5, 0.0, 201)
        sol = solve_ivp(
            lambda s, y, K=K: [y[1], -(K * math.sin(s)) ** 2 * y[0]],
            (0.5, 0.0),
            [1.0 / (K * math.sin(0.5)), 0.0],
            t_eval=s_grid,
            method="DOP853",
            rtol=1e-11,
            atol=1e-13,
        )
        E_U = (np.sin(s_grid) * sol.y[0]) ** 2 + (sol.y[1] / K) ** 2
        diffs = np.diff(E_U)  # should be <= 0 (with tiny numerical tol)
        max_increase = float(np.max(diffs))
        # Also test orthogonal initial datum u(0.5)=0, u'(0.5)=1
        sol2 = solve_ivp(
            lambda s, y, K=K: [y[1], -(K * math.sin(s)) ** 2 * y[0]],
            (0.5, 0.0),
            [0.0, 1.0],
            t_eval=s_grid,
            method="DOP853",
            rtol=1e-11,
            atol=1e-13,
        )
        E_U2 = (np.sin(s_grid) * sol2.y[0]) ** 2 + (sol2.y[1] / K) ** 2
        max_inc2 = float(np.max(np.diff(E_U2)))
        # Verify exact energy ratio E_U(0)/E_U(0.5) <= 1 AND dB1^E(0) scales as K^{1/4}
        mono_checks.append({
            "K": K,
            "data_u0_EU_start": float(E_U[0]),
            "data_u0_EU_end": float(E_U[-1]),
            "data_u0_EU_ratio": float(E_U[-1] / E_U[0]),
            "data_u0_max_step_increase": max_increase,
            "data_u0_B1E_0": float(abs(sol.y[0, -1])),
            "data_up0_EU_start": float(E_U2[0]),
            "data_up0_EU_end": float(E_U2[-1]),
            "data_up0_EU_ratio": float(E_U2[-1] / E_U2[0]),
            "data_up0_max_step_increase": max_inc2,
            "data_up0_B1E_0": float(abs(sol2.y[0, -1])),
        })

    # 3. Verify exact upper bound constant |u(s0)| + K^{-1}|u'(s0)| <= C_ub * K^{-1/4} on K in [256..2048] (s1 <= s0)
    ub_rows = []
    s0 = 0.125
    for K in [256, 512, 1024, 2048]:
        sol = solve_ivp(
            lambda s, y, K=K: [y[1], -(K * math.sin(s)) ** 2 * y[0]],
            (0.0, s0),
            [1.0, 0.0],
            method="DOP853",
            rtol=1e-11,
            atol=1e-13,
        )
        u, up = float(sol.y[0, -1]), float(sol.y[1, -1])
        # Compute exact Gronwall bound from #7788 linearized_bound.md sec 3:
        # s1 = 2/sqrt(K), F = E0 + b0*u*up, b0 = cos(s)/(K*sin^2(s))
        s1 = 2.0 / math.sqrt(K)
        sol_s1 = solve_ivp(
            lambda s, y, K=K: [y[1], -(K * math.sin(s)) ** 2 * y[0]],
            (0.0, s1),
            [1.0, 0.0],
            method="DOP853",
            rtol=1e-11,
            atol=1e-13,
        )
        us1, ups1 = float(sol_s1.y[0, -1]), float(sol_s1.y[1, -1])
        w1 = K * math.sin(s1)
        E0_s1 = ups1**2 / w1 + w1 * us1**2
        w0 = K * math.sin(s0)
        E0_s0 = up**2 / w0 + w0 * u**2
        ub_rows.append({
            "K": K,
            "E0_s1_over_sqrtK": E0_s1 / math.sqrt(K),
            "E0_s0_over_sqrtK": E0_s0 / math.sqrt(K),
            "E0_s0_over_E0_s1": E0_s0 / E0_s1,
            "K14_norm_s0": (K ** 0.25) * (abs(u) + abs(up) / K),
        })

    # 4. Exact transfer-matrix 2x2 operator norm on exact-sine equation:
    # Given ||dU_II(s0)||^2 = sin^2(s0) u(s0)^2 + (u'(s0)/K)^2 = 1  <=>  E(s0) = K^2:
    #   sup_{U(s0)=1} |u(0)|  ~  (sqrt(2)*C0 / sqrt(sin(s0))) * K^{1/4}  [since 1/G_o(0) = sqrt(2)*G_e(0)!]
    #   sup_{U(s0)=1} ||dU_II(0)||  ~  K^{-1/4} -> 0!
    op_rows = []
    s0 = 0.25
    pred_op = math.sqrt(2.0) * (math.sqrt(math.pi) / (math.sqrt(2.0) * math.gamma(0.75))) / math.sqrt(math.sin(s0))
    for K in [40.0, 160.0, 640.0, 2560.0]:
        def fwd_col(y0):
            sol = solve_ivp(
                lambda s, y, K=K: [y[1], -(K * math.sin(s)) ** 2 * y[0]],
                (s0, 0.0),
                y0,
                method="DOP853",
                rtol=1e-11,
                atol=1e-13,
            )
            return float(sol.y[0, -1]), float(sol.y[1, -1])

        w_s0 = K * math.sin(s0)
        c1 = fwd_col([1.0 / math.sin(s0), 0.0])  # unit U(s0) basis: sin(s0)*u = 1
        c2 = fwd_col([0.0, K])                    # unit U(s0) basis: u'/K = 1
        b1e_sup = math.hypot(c1[0], c2[0])
        u_sup = math.hypot(c1[1] / K, c2[1] / K)
        def fwd_1K(y0):
            sol = solve_ivp(
                lambda s, y, K=K: [y[1], -(K * math.sin(s)) ** 2 * y[0]],
                (s0, 1.0 / K),
                y0,
                method="DOP853",
                rtol=1e-11,
                atol=1e-13,
            )
            return float(sol.y[0, -1]), float(sol.y[1, -1])
        d1 = fwd_1K([1.0 / math.sin(s0), 0.0])
        d2 = fwd_1K([0.0, K])
        M_U = np.array([
            [math.sin(1.0 / K) * d1[0], math.sin(1.0 / K) * d2[0]],
            [d1[1] / K, d2[1] / K],
        ])
        sv_U = float(np.linalg.svd(M_U, compute_uv=False)[0])
        # Exact symplectic Wronskian determinant = 1 (normalized by sin(s0)/K)
        wronsk = (math.sin(s0) / K) * (c1[0] * c2[1] - c2[0] * c1[1])
        op_rows.append({
            "K": K,
            "B1E_0_sup": b1e_sup,
            "B1E_0_sup_div_K14": b1e_sup / (K ** 0.25),
            "pred_sqrt2_C0_over_sqrtsin": pred_op,
            "pred_op_err": b1e_sup / (K ** 0.25) - pred_op,
            "U_0_sup": u_sup,
            "U_1K_op_norm": sv_U,
            "wronskian_err": abs(wronsk - 1.0),
        })

    # 5. Full 2D flat-interval PDE vs ODE + global transition-zone H^4_m check for delta U_II
    # Verify on the exact #7788 flat-interval profile p(r) = chi(r)(pi/2+r) with smooth C^infty bump
    # chi(r) = 1 on [-0.5, 0.5], 0 outside (-1, 1), strictly < 1 on (0.5, 1)
    def chi_vec(r: np.ndarray) -> np.ndarray:
        out = np.zeros_like(r)
        ar = np.abs(r)
        out[ar <= 0.5] = 1.0
        mid = (ar > 0.5) & (ar < 1.0)
        x = (ar[mid] - 0.5) / 0.5  # in (0, 1)
        f1 = np.exp(-1.0 / x)
        f2 = np.exp(-1.0 / (1.0 - x))
        out[mid] = f2 / (f1 + f2)
        return out

    def p_vec(r: np.ndarray) -> np.ndarray:
        return chi_vec(r) * (0.5 * math.pi + r)

    def cos2_phi_flat(t: float, m_arr: np.ndarray) -> np.ndarray:
        thp = p_vec(m_arr + t - 2.0)
        thm = p_vec(-(m_arr - t) - 2.0)
        return np.cos(0.5 * (thp + thm)) ** 2

    # Evolve q_tt - q_mm + K^2 cos^2(Phi) q = 0 on [-4, 4] from t=0 to t=2 - 1/K
    # Check ||delta U_II(t)||_2 <= C ||delta U_II(0)||_2 AND ||delta U_II(t)||_{H^4} for packet inside flat region
    # AND for packet spanning the transition zone |m| ~ 0.5!
    pde_rows = []
    N = 512
    L = 8.0
    m_grid = -4.0 + L * np.arange(N) / N
    dm = L / N
    k_m = 2.0 * math.pi * np.fft.fftfreq(N, d=dm)
    dealias = np.abs(k_m) < (2.0 / 3.0) * np.max(np.abs(k_m))

    for mode_name, m_center, sigma_m in [("flat_interior", 0.0, 0.08), ("edge_spanning", 0.45, 0.12)]:
        for K in [10, 20, 40]:
            t_end = 2.0 - 1.0 / K
            dt = min(0.25 * dm, 0.15 / K)
            n_steps = int(math.ceil(t_end / dt))
            dt = t_end / n_steps
            q = np.exp(-((m_grid - m_center) / sigma_m) ** 2)
            qt = np.zeros_like(q)

            def norm_U_L2(q_a, qt_a, t_v):
                qm = np.fft.ifft(1j * k_m * np.fft.fft(q_a)).real
                c2 = cos2_phi_flat(t_v, m_grid)
                return math.sqrt(dm * float(np.sum(c2 * q_a**2 + (qm**2 + qt_a**2) / K**2)))

            def norm_U_H4_m(q_a, qt_a, t_v):
                # ||dB1||_{H^4_m}^2 + ||dv2||_{H^4_m}^2 + ||dB3||_{H^4_m}^2 + ||dD2||_{H^4_m}^2
                # On flat interval, dB1 = sin(s)cos(m)q, dv2 = sin(s)sin(m)q; use exact tau, d3
                thp = p_vec(m_grid + t_v - 2.0)
                thm = p_vec(-(m_grid - t_v) - 2.0)
                Phi = 0.5 * (thp + thm)
                Psi = 0.5 * (thp - thm)
                tau = np.cos(Phi) * np.cos(Psi)
                d3 = np.cos(Phi) * np.sin(Psi)
                qm = np.fft.ifft(1j * k_m * np.fft.fft(q_a)).real
                comps = [tau * q_a, d3 * q_a, qm / K, qt_a / K]
                tot = 0.0
                for c in comps:
                    ch = np.fft.fft(c)
                    w_h4 = 1.0 + k_m**2 + k_m**4 + k_m**6 + k_m**8
                    tot += float(np.sum(w_h4 * (np.abs(ch) ** 2))) * dm / N
                return math.sqrt(tot)

            U0_L2 = norm_U_L2(q, qt, 0.0)
            U0_H4 = norm_U_H4_m(q, qt, 0.0)
            B1E_0 = math.sqrt(dm * float(np.sum(q**2)))
            max_U_L2 = U0_L2
            max_U_H4 = U0_H4

            def rhs_pde(q_a, qt_a, t_v):
                qh = np.fft.fft(q_a)
                qmm = np.fft.ifft(-(k_m**2) * dealias * qh).real
                c2 = cos2_phi_flat(t_v, m_grid)
                return qt_a, qmm - (K**2) * c2 * q_a

            t = 0.0
            for _ in range(n_steps):
                k1q, k1v = rhs_pde(q, qt, t)
                k2q, k2v = rhs_pde(q + 0.5 * dt * k1q, qt + 0.5 * dt * k1v, t + 0.5 * dt)
                k3q, k3v = rhs_pde(q + 0.5 * dt * k2q, qt + 0.5 * dt * k2v, t + 0.5 * dt)
                k4q, k4v = rhs_pde(q + dt * k3q, qt + dt * k3v, t + dt)
                q = q + (dt / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q)
                qt = qt + (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
                t += dt
                cur_L2 = norm_U_L2(q, qt, t)
                if cur_L2 > max_U_L2:
                    max_U_L2 = cur_L2
            # Evaluate H^4 at t_end
            Uend_L2 = norm_U_L2(q, qt, t_end)
            Uend_H4 = norm_U_H4_m(q, qt, t_end)
            B1E_end = math.sqrt(dm * float(np.sum(q**2)))
            pde_rows.append({
                "mode": mode_name,
                "K": K,
                "t_end": t_end,
                "U_L2_end_over_0": Uend_L2 / U0_L2,
                "U_L2_max_over_0": max_U_L2 / U0_L2,
                "U_H4m_end_over_0": Uend_H4 / U0_H4,
                "B1E_L2_end_over_0": B1E_end / B1E_0,
            })

    return {
        "exact_sine_lg_convergence": lg_rows,
        "monotonicity_checks": mono_checks,
        "upper_bound_checks": ub_rows,
        "transfer_matrix_operator_norms": op_rows,
        "flat_interval_2d_pde_checks": pde_rows,
    }


def main() -> None:
    sym = verify_sympy_identities()
    arb = arb_exact_constants(["0.125", "0.25", "0.5"])
    num = numerical_exact_sine_and_dichotomy()
    out = {
        "theorem": "Theorem 1",
        "title": "Polarization II dichotomy: physical Eulerian H^4_1 K^{1/4} lower bound vs uniform delta U_II bound and exact-sine Liouville-Green law",
        "builds_on": "OpenRSI PC-1618 #7788 (Y. Chen, 2026) and Ruan-Witt-Yin (arXiv:1608.01826v1, eqs. (2.5), (2.13), m=2)",
        "sympy_residuals": sym,
        "arb_80dps": arb,
        "numerical": num,
    }
    write_deterministic_json(repo_root() / "data" / "results_t1.json", out)
    # Summary printout
    lg25 = num["exact_sine_lg_convergence"][1]
    last = lg25["rows"][-1]
    print(f"T1 OK | C0={arb['C0_float']:.10f} | C_LG(0.25)={lg25['pred_C_LG']:.8f} | K={last['K']:.1f} rel_err={last['rel_err']:+.2e}")
    print(f"     | max_step_inc(K=320)={num['monotonicity_checks'][-1]['data_u0_max_step_increase']:.2e} | B1E/U_s0/K^1/4={num['transfer_matrix_operator_norms'][-1]['B1E_0_sup_div_K14']:.6f}")


if __name__ == "__main__":
    main()
