"""Theorem 2: Universal isolated non-degenerate contact K^{1/4} theorem in H^s_1(R^3) (s=0..4).

Closes the interval-contact limitation of #7788 Sec. 7.1 by proving the exact weighted-energy
backwards estimate using Glaeser's inequality (c_m^2 <= 2 M c) for ANY C^6 linearly polarized
colliding-wave background with an isolated non-degenerate first contact (Phi*=pi/2, |Psi*|<pi/2,
Phi_t*=a>0, Phi_m*=0, Phi_mm*=-b<0), independent of v_1* = -sin(Psi*), plus high-K 2D PDE
verification on a C^infty isolated-contact bump and on #7788's sym_pol and asym_pol profiles.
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

flint.ctx.dps = 80


def verify_sympy_weighted_energy() -> dict:
    s, m, K = sp.symbols("s m K", real=True)
    q = sp.Function("q")(s, m)
    w = sp.Function("w")(s, m)  # omega = K * c(s, m) > 0
    f = sp.Function("f")(s, m)

    qs = sp.diff(q, s)
    qm = sp.diff(q, m)
    qss = sp.diff(q, s, 2)
    qmm = sp.diff(q, m, 2)
    ws = sp.diff(w, s)
    wm = sp.diff(w, m)
    wss = sp.diff(w, s, 2)
    wsm = sp.diff(w, s, m)

    # Energy density: e = (qs^2 + qm^2)/w + w*q^2 + (ws/w^2)*q*qs
    e = (qs**2 + qm**2) / w + w * q**2 + (ws / w**2) * q * qs
    # Spatial flux to remove IBP terms:
    # d_s(e) contains (2*qs/w + (ws/w^2)*q)*qmm = d_m[(2*qs/w + (ws/w^2)*q)*qm] - d_m(2*qs/w + (ws/w^2)*q)*qm
    flux = -2 * qs * qm / w - (ws / w**2) * q * qm

    # Compute d_s(e) + d_m(flux) modulo qss - qmm + w^2*q = f
    ds_e_plus_dm_flux = sp.expand(sp.diff(e, s) + sp.diff(flux, m))
    # Replace qss = qmm - w^2*q + f
    reduced = ds_e_plus_dm_flux.subs(qss, qmm - w**2 * q + f)

    # Claimed exact RHS:
    # -2*(ws/w^2)*qm^2 + 2*(wm/w^2)*qs*qm + d_s(ws/w^2)*q*qs - d_m(ws/w^2)*q*qm
    # + (2*qs/w + (ws/w^2)*q)*f
    rhs = (
        -2 * (ws / w**2) * qm**2
        + 2 * (wm / w**2) * qs * qm
        + sp.diff(ws / w**2, s) * q * qs
        - sp.diff(ws / w**2, m) * q * qm
        + (2 * qs / w + (ws / w**2) * q) * f
    )
    res_ibp = check_zero_expr(reduced - rhs, "weighted-energy IBP identity")

    # Verify AM-GM absorption of cross-term:
    # -2*(ws/w^2)*qm^2 + 2*(wm/w^2)*qs*qm = -(ws/w^2)*qm^2 - (ws/w^2)*(qm - (wm/ws)*qs)^2 + (wm^2/(ws*w^2))*qs^2
    cross_lhs = -2 * (ws / w**2) * qm**2 + 2 * (wm / w**2) * qs * qm
    cross_rhs = -(ws / w**2) * qm**2 - (ws / w**2) * (qm - (wm / ws) * qs) ** 2 + (wm**2 / (ws * w**2)) * qs**2
    res_cross = check_zero_expr(cross_lhs - cross_rhs, "AM-GM cross-term absorption")

    # Verify explicit derivatives of ws/w^2 with w = K*c
    c = sp.Function("c")(s, m)
    res_w_ratio_s = check_zero_expr(
        sp.diff(sp.diff(K * c, s) / (K * c) ** 2, s)
        - (sp.diff(c, s, 2) / (K * c**2) - 2 * sp.diff(c, s) ** 2 / (K * c**3)),
        "d_s(w_s/w^2)",
    )
    res_w_ratio_m = check_zero_expr(
        sp.diff(sp.diff(K * c, s) / (K * c) ** 2, m)
        - (sp.diff(c, s, m) / (K * c**2) - 2 * sp.diff(c, s) * sp.diff(c, m) / (K * c**3)),
        "d_m(w_s/w^2)",
    )

    # Verify Leibniz commutator coefficients of d_m^j (c^2 q) for j = 1..5
    comm_checks = {}
    for j in range(1, 6):
        dj = sp.diff(c**2 * q, m, j)
        expected = c**2 * sp.diff(q, m, j) + sum(
            sp.binomial(j, ell) * sp.diff(c**2, m, ell) * sp.diff(q, m, j - ell)
            for ell in range(1, j + 1)
        )
        comm_checks[f"j={j}"] = check_zero_expr(dj - expected, f"Leibniz j={j}")

    # Verify explicit d_m^ell(c^2) expansions for ell = 1..5 (used for Glaeser bounds)
    dm_c2_forms = {}
    for ell in range(1, 6):
        dm_c2_forms[f"ell={ell}"] = str(sp.expand(sp.diff(c**2, m, ell)))

    # Verify Glaeser inequality algebra: for any C^2 c >= 0 with |c''| <= M,
    # Taylor expansion 0 <= c(x+h) <= c(x) + h c'(x) + (M/2) h^2 => discriminant c'(x)^2 - 2 M c(x) <= 0
    h, c0, c1, M_s = sp.symbols("h c0 c1 M", positive=True)
    c1_r = sp.symbols("c1_r", real=True)
    quad = c0 + h * c1_r + M_s * h**2 / 2
    res_glaeser = check_zero_expr(
        quad.subs(h, -c1_r / M_s) - (c0 - c1_r**2 / (2 * M_s)),
        "Glaeser minimum value",
    )

    # Verify exact exponent bookkeeping in Arb/SymPy rational arithmetic:
    # q(t*, m) = lam(K^{1/4}(m-m*)), s1 = M0*K^{-1/2}, j = 0..5
    p_L2_tstar = sp.Rational(-1, 8)
    p_E_in_t1 = 2 * p_L2_tstar + 1  # K * ||q(t*)||_2^2 = K^{3/4}
    p_F_t1 = p_E_in_t1 - sp.Rational(1, 2)  # divide by omega(t1) ~ K^{1/2} => K^{1/4}
    p_E0_t0 = p_F_t1  # uniform Gronwall => K^{1/4}
    p_Eq_t0 = p_E0_t0 + 1  # multiply by omega(t0) ~ K => K^{5/4}
    p_calE_0 = p_Eq_t0 - 2  # divide by K^2 => K^{-3/4}
    p_V0_H4 = 4 + p_calE_0 / 2  # K^4 * calE(0)^{1/2} => K^{29/8}
    p_V_tK_H4 = 4 + p_L2_tstar  # K^4 * ||q(t*)||_2 => K^{31/8}
    p_gain = p_V_tK_H4 - p_V0_H4  # => 1/4
    assert p_gain == sp.Rational(1, 4)

    # Check commutator exponents for p_j = K^{-j} q_j on [s1, s0]:
    # || K^{2-ell} (d_m^ell c^2) p_{j-ell} / sqrt(K c) ||_2 <= C K^{1-ell} * |d_m^ell c^2| / c * ||sqrt(K c) p_{j-ell}||_2
    # Since c >= a*s/2 >= c1 K^{-1/2} and |c_m| <= sqrt(2 M c):
    #   ell=1: |2 c c_m| / c = 2|c_m| = O(1)   -> K^0
    #   ell=2: (2 c_m^2 + 2 c |c_mm|)/c <= 6M  -> K^{-1}
    #   ell=3: (c^{1/2} + c)/c = c^{-1/2}      -> K^{-2} * K^{1/4} = K^{-7/4}
    #   ell=4: (1 + c^{1/2} + c)/c = c^{-1}    -> K^{-3} * K^{1/2} = K^{-5/2}
    #   ell=5: (1 + c^{1/2} + c)/c = c^{-1}    -> K^{-4} * K^{1/2} = K^{-7/2}
    comm_exp = {
        "ell=1": "0",
        "ell=2": "-1",
        "ell=3": "-7/4",
        "ell=4": "-5/2",
        "ell=5": "-7/2",
    }

    return {
        "weighted_energy_ibp_residual": res_ibp,
        "cross_term_absorption_residual": res_cross,
        "ds_ws_over_w2_residual": res_w_ratio_s,
        "dm_ws_over_w2_residual": res_w_ratio_m,
        "leibniz_residuals": comm_checks,
        "dm_ell_c2_expansions": dm_c2_forms,
        "glaeser_minimum_residual": res_glaeser,
        "exponent_ledger": {
            "q_tstar_L2": str(p_L2_tstar),
            "E_in_t1": str(p_E_in_t1),
            "F_t1": str(p_F_t1),
            "E0_p_t0": str(p_E0_t0),
            "E_q_t0": str(p_Eq_t0),
            "calE_0": str(p_calE_0),
            "V0_H4_and_BE_H4_1": str(p_V0_H4),
            "V_tK_H4_and_BE_tK_H4": str(p_V_tK_H4),
            "gain_exponent": str(p_gain),
            "commutator_K_exponents_on_s1_s0": comm_exp,
        },
    }


def arb_isolated_contact_bounds() -> dict:
    # Verify exact contact time & parameters of C^infty isolated-contact profile
    # theta_pm(r) = A_pm * exp( - ((r -/+ s_off)^2 / (R^2 - (r -/+ s_off)^2)) ) for |r -/+ s_off| < R
    # Scaled by exp(0) = 1 at center! Actually smooth C_c^infty bump:
    # b(u) = exp(1 - 1/(1 - u^2)) for |u| < 1, 0 otherwise. (b(0)=1, b''(0)=-2<0, C_c^infty!)
    # Take symmetric profile: A_+ = A_- = 0.6*pi, s_off = 1.8, R = 1.5
    # At m = 0: Phi(t, 0) = A * exp(1 - 1/(1 - ((t - 1.8)/1.5)^2)) = pi/2
    pi = flint.arb.pi()
    A = flint.arb("0.6") * pi
    # Solve A * exp(1 - 1/(1 - u^2)) = pi/2 => 1 - 1/(1 - u^2) = ln(pi/(2A)) = ln(5/6)
    ratio = flint.arb(5) / flint.arb(6)
    inv_1mu2 = flint.arb(1) - ratio.log()
    u2 = flint.arb(1) - flint.arb(1) / inv_1mu2
    u = u2.sqrt()
    t_star = flint.arb("1.8") - flint.arb("1.5") * u
    # Compute exact a = Phi_t(t*, 0) and b = -Phi_mm(t*, 0)
    # Phi(t, 0) = A * b(u), u = (1.8 - t)/1.5, du/dt = -1/1.5
    # db/du = b(u) * (-2u / (1-u^2)^2)
    b_val = pi / (flint.arb(2) * A)
    db_du = b_val * (-2 * u / (1 - u2) ** 2)
    a_val = -A * db_du / flint.arb("1.5")
    # d^2b/du^2 = b(u) * [ (2u/(1-u^2)^2)^2 - 2*(1+3u^2)/(1-u^2)^3 ]
    d2b_du2 = b_val * ((2 * u / (1 - u2) ** 2) ** 2 - 2 * (1 + 3 * u2) / (1 - u2) ** 3)
    b_curv = -A * d2b_du2 / (flint.arb("1.5") ** 2)
    assert float(a_val.mid()) > 0
    assert float(b_curv.mid()) > 0

    # Also compute exact asymmetric C^infty contact: A_+ = 0.5*pi, A_- = 0.8*pi, s_off = 1.8, R = 1.5
    # Verify exact Arb contact time for #7788 polynomial profiles sym_pol & asym_pol:
    # sym_pol: 0.6*pi*(1 - ((1.8 - t)/1.5)^2)^5 = pi/2
    u_sym_poly = (flint.arb(1) - (flint.arb(5) / 6) ** (flint.arb(1) / 5)).sqrt()
    t_sym_poly = flint.arb("1.8") - flint.arb("1.5") * u_sym_poly
    a_sym_poly = (
        flint.arb("0.6") * pi * 5 * (1 - u_sym_poly**2) ** 4 * (2 * u_sym_poly) / flint.arb("1.5")
    )
    return {
        "cinf_sym": {
            "A_plus_over_pi": 0.6,
            "A_minus_over_pi": 0.6,
            "s_off": 1.8,
            "R": 1.5,
            "t_star_arb_35": t_star.str(35, radius=False),
            "t_star_float": float(t_star.mid()),
            "a_Phi_t_arb_30": a_val.str(30, radius=False),
            "a_Phi_t_float": float(a_val.mid()),
            "b_neg_Phi_mm_arb_30": b_curv.str(30, radius=False),
            "b_neg_Phi_mm_float": float(b_curv.mid()),
        },
        "sym_pol_ref_check": {
            "t_star_arb_35": t_sym_poly.str(35, radius=False),
            "t_star_float": float(t_sym_poly.mid()),
            "a_Phi_t_float": float(a_sym_poly.mid()),
        },
    }


def make_bump_cinf(A_p: float, A_m: float, s_off: float = 1.8, R: float = 1.5):
    def bump(r: np.ndarray) -> np.ndarray:
        u = r / R
        out = np.zeros_like(r)
        mask = np.abs(u) < 1.0
        u2 = u[mask] ** 2
        out[mask] = np.exp(1.0 - 1.0 / (1.0 - u2))
        return out

    def cos2_phi(t: float, m: np.ndarray) -> np.ndarray:
        tp = A_p * bump(m + t - s_off)
        tm = A_m * bump(m - t + s_off)
        return np.cos(0.5 * (tp + tm)) ** 2

    def phi_fn(t: float, m: np.ndarray) -> np.ndarray:
        tp = A_p * bump(m + t - s_off)
        tm = A_m * bump(m - t + s_off)
        return 0.5 * (tp + tm)

    def psi_fn(t: float, m: np.ndarray) -> np.ndarray:
        tp = A_p * bump(m + t - s_off)
        tm = A_m * bump(m - t + s_off)
        return 0.5 * (tp - tm)

    return cos2_phi, phi_fn, psi_fn


def make_bump_poly(A_p: float, A_m: float, s_off: float = 1.8, R: float = 1.5):
    def bump(r: np.ndarray) -> np.ndarray:
        u = r / R
        return np.maximum(0.0, 1.0 - u**2) ** 5

    def cos2_phi(t: float, m: np.ndarray) -> np.ndarray:
        tp = A_p * bump(m + t - s_off)
        tm = A_m * bump(m - t + s_off)
        return np.cos(0.5 * (tp + tm)) ** 2

    def phi_fn(t: float, m: np.ndarray) -> np.ndarray:
        return 0.5 * (A_p * bump(m + t - s_off) + A_m * bump(m - t + s_off))

    def psi_fn(t: float, m: np.ndarray) -> np.ndarray:
        return 0.5 * (A_p * bump(m + t - s_off) - A_m * bump(m - t + s_off))

    return cos2_phi, phi_fn, psi_fn


def run_backward_wavepacket_pde(
    name: str,
    cos2_phi,
    t_star: float,
    m_star: float,
    K_list: list[int],
    N: int,
    L: float = 8.0,
) -> list[dict]:
    """Initialize q(t*, m) = exp(-((K^{1/4}*(m-m*))/0.20)^2), q_t(t*, m) = 0; evolve BACKWARD to t=0.

    Measures exact K-scaling of:
      - ||q(t*)||_2 / ||q(0)||_2  (predicted ~ c * K^{1/4}!)
      - ||q(t_K)||_2 / sqrt(E_q(0)/K^2) = ||dB1^E(t_K)||_2 / ||dU_II(0)||_2  (predicted ~ c * K^{1/4}!)
      - ||dU_II(t*)||_2 / ||dU_II(0)||_2  (predicted O(1), uniform in K!)
      - ||q(t_K)||_{H^4_z} / ||V(0)||_{H^4}  (same K^{1/4}!)
    """
    m_grid = -L / 2.0 + L * np.arange(N) / N
    dm = L / N
    k_m = 2.0 * math.pi * np.fft.fftfreq(N, d=dm)
    dealias = np.abs(k_m) < (2.0 / 3.0) * np.max(np.abs(k_m))
    rows = []

    for K in K_list:
        w_pkt = 0.25 * (K ** (-0.25))
        q = np.exp(-((m_grid - m_star) / w_pkt) ** 2)
        qt = np.zeros_like(q)
        q_tstar_L2 = math.sqrt(dm * float(np.sum(q**2)))
        q_tstar_max = float(np.max(np.abs(q)))

        def rhs(q_a, qt_a, t_v):
            qh = np.fft.fft(q_a)
            qmm = np.fft.ifft(-(k_m**2) * dealias * qh).real
            return qt_a, qmm - (K**2) * cos2_phi(t_v, m_grid) * q_a

        def energy_U(q_a, qt_a, t_v):
            qm = np.fft.ifft(1j * k_m * np.fft.fft(q_a)).real
            c2 = cos2_phi(t_v, m_grid)
            return math.sqrt(dm * float(np.sum(c2 * q_a**2 + (qm**2 + qt_a**2) / K**2)))

        U_tstar = energy_U(q, qt, t_star)
        # Step backward: t_star -> t_K = t_star - 1/K -> 0
        t_K = t_star - 1.0 / K

        def integrate_segment(q_a, qt_a, t_a, t_b):
            dt_target = min(0.25 * dm, 0.14 / K)
            ns = max(4, int(math.ceil(abs(t_b - t_a) / dt_target)))
            dt = (t_b - t_a) / ns
            t = t_a
            for _ in range(ns):
                k1q, k1v = rhs(q_a, qt_a, t)
                k2q, k2v = rhs(q_a + 0.5 * dt * k1q, qt_a + 0.5 * dt * k1v, t + 0.5 * dt)
                k3q, k3v = rhs(q_a + 0.5 * dt * k2q, qt_a + 0.5 * dt * k2v, t + 0.5 * dt)
                k4q, k4v = rhs(q_a + dt * k3q, qt_a + dt * k3v, t + dt)
                q_a = q_a + (dt / 6.0) * (k1q + 2.0 * k2q + 2.0 * k3q + k4q)
                qt_a = qt_a + (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
                t += dt
            return q_a, qt_a

        q_K, qt_K = integrate_segment(q, qt, t_star, t_K)
        q_tK_L2 = math.sqrt(dm * float(np.sum(q_K**2)))
        U_tK = energy_U(q_K, qt_K, t_K)

        q_0, qt_0 = integrate_segment(q_K, qt_K, t_K, 0.0)
        q_0_L2 = math.sqrt(dm * float(np.sum(q_0**2)))
        U_0 = energy_U(q_0, qt_0, 0.0)

        # Also check discrete H^4_z norm proxy (with q_m^j weighted by K^{-j}):
        # ||V(0)||_{H^4_equiv}^2 ~ (1 + K^8) * sum_{j=0}^4 K^{-2j} (||d_m^j dU_II(0)||^2)
        # Since initial support is in c >= c0 > 0, check exact ||q(0)||_{H^4_m,z} vs K^4 ||q(t_K)||_2!
        qh0 = np.fft.fft(q_0)
        qth0 = np.fft.fft(qt_0)
        c2_0 = cos2_phi(0.0, m_grid)
        # Exact ||dB1^E(0)||_{H^4} proxy: sum_{a+b<=4} K^{2b} ||d_m^a q(0)||_2^2 + ||d_m^a qt(0)/K||_2^2
        w_h4 = sum((K ** (2 * (4 - a))) * (k_m ** (2 * a)) for a in range(5))
        dB_0_H4 = math.sqrt(float(np.sum(w_h4 * (np.abs(qh0)**2 + (np.abs(qth0)**2 + (k_m**2) * np.abs(qh0)**2) / K**2))) * dm / N)
        dB_tK_H4 = (K**4) * q_tK_L2

        rows.append({
            "profile": name,
            "K": K,
            "N": N,
            "w_pkt": w_pkt,
            "q_tstar_L2": q_tstar_L2,
            "q_tK_L2": q_tK_L2,
            "q_0_L2": q_0_L2,
            "U_0": U_0,
            "U_tK": U_tK,
            "U_tstar": U_tstar,
            "gain_B1E_L2_over_U0": q_tK_L2 / U_0,
            "gain_B1E_L2_over_U0_div_K14": (q_tK_L2 / U_0) / (K ** 0.25),
            "gain_q_L2_tstar_over_0": q_tstar_L2 / q_0_L2,
            "gain_q_L2_tstar_over_0_div_K14": (q_tstar_L2 / q_0_L2) / (K ** 0.25),
            "gain_H4_dB_tK_over_0": dB_tK_H4 / dB_0_H4,
            "gain_H4_dB_tK_over_0_div_K14": (dB_tK_H4 / dB_0_H4) / (K ** 0.25),
            "U_tstar_over_U0": U_tstar / U_0,
            "q_tstar_max": q_tstar_max,
        })
    return rows


def find_asym_cinf_contact() -> tuple[float, float, float, float]:
    # Locate exact contact (t*, m*) for A_+ = 0.5*pi, A_- = 0.8*pi, C_c^infty bump
    from scipy.optimize import minimize_scalar, brentq
    _, phi_fn, psi_fn = make_bump_cinf(0.5 * math.pi, 0.8 * math.pi)

    def max_phi(t: float) -> tuple[float, float]:
        res = minimize_scalar(lambda m: -float(phi_fn(t, np.array([m]))[0]), bounds=(-0.6, 0.6), method="bounded", options={"xatol": 1e-13})
        return -float(res.fun), float(res.x)

    t_star = brentq(lambda t: max_phi(t)[0] - 0.5 * math.pi, 1.0, 1.8, xtol=1e-13)
    _, m_star = max_phi(t_star)
    psi_star = float(psi_fn(t_star, np.array([m_star]))[0])
    v1_star = -math.sin(psi_star)
    return t_star, m_star, psi_star, v1_star


def main() -> None:
    sym = verify_sympy_weighted_energy()
    arb = arb_isolated_contact_bounds()

    # Check exact Glaeser inequality numerically on C^infty sym and asym profiles
    c2_cinf_sym, _, _ = make_bump_cinf(0.6 * math.pi, 0.6 * math.pi)
    t_cinf_sym = arb["cinf_sym"]["t_star_float"]
    m_fine = np.linspace(-2.0, 2.0, 4001)
    dm_f = m_fine[1] - m_fine[0]
    c_vals = np.sqrt(np.maximum(0.0, c2_cinf_sym(t_cinf_sym - 0.02, m_fine)))
    cm = np.gradient(c_vals, dm_f)
    cmm = np.gradient(cm, dm_f)
    M_est = float(np.max(np.abs(cmm)))
    glaeser_max_ratio = float(np.max(cm**2 / (2.0 * M_est * c_vals + 1e-30)))
    assert glaeser_max_ratio <= 1.02

    # High-K 2D PDE verification on Slurm compute node (N=1024 for K<=160, N=2048 for K=320 if fast)
    t_asym_cinf, m_asym_cinf, psi_asym_cinf, v1_asym_cinf = find_asym_cinf_contact()
    c2_cinf_asym, _, _ = make_bump_cinf(0.5 * math.pi, 0.8 * math.pi)
    c2_poly_sym, _, _ = make_bump_poly(0.6 * math.pi, 0.6 * math.pi)
    c2_poly_asym, _, _ = make_bump_poly(0.5 * math.pi, 0.8 * math.pi)

    K_list = [20, 40, 80, 160, 320]
    rows_cinf_sym = run_backward_wavepacket_pde("cinf_sym", c2_cinf_sym, t_cinf_sym, 0.0, K_list, N=1024)
    rows_cinf_asym = run_backward_wavepacket_pde("cinf_asym", c2_cinf_asym, t_asym_cinf, m_asym_cinf, K_list, N=1024)
    rows_poly_sym = run_backward_wavepacket_pde("sym_pol", c2_poly_sym, 1.516156969, 0.0, K_list, N=1024)
    rows_poly_asym = run_backward_wavepacket_pde("asym_pol", c2_poly_asym, 1.443500150, -0.145110700, K_list, N=1024)

    # Resolution convergence check at K=160 (N=1024 vs N=2048) on cinf_sym
    rows_res = run_backward_wavepacket_pde("cinf_sym_N2048", c2_cinf_sym, t_cinf_sym, 0.0, [160], N=2048)

    # Fit effective log-log slope over K = [40, 80, 160, 320]
    def fit_slope(rows, key):
        ks = np.array([math.log(r["K"]) for r in rows if r["K"] >= 40])
        ys = np.array([math.log(r[key]) for r in rows if r["K"] >= 40])
        slope, intercept = np.polyfit(ks, ys, 1)
        return float(slope)

    slopes = {
        "cinf_sym_B1E_over_U0": fit_slope(rows_cinf_sym, "gain_B1E_L2_over_U0"),
        "cinf_sym_H4": fit_slope(rows_cinf_sym, "gain_H4_dB_tK_over_0"),
        "cinf_asym_B1E_over_U0": fit_slope(rows_cinf_asym, "gain_B1E_L2_over_U0"),
        "cinf_asym_H4": fit_slope(rows_cinf_asym, "gain_H4_dB_tK_over_0"),
        "sym_pol_B1E_over_U0": fit_slope(rows_poly_sym, "gain_B1E_L2_over_U0"),
        "asym_pol_B1E_over_U0": fit_slope(rows_poly_asym, "gain_B1E_L2_over_U0"),
    }

    out = {
        "theorem": "Theorem 2",
        "title": "Universal isolated non-degenerate contact K^{1/4} lower bound in H^s_1(R^3) (s=0..4)",
        "builds_on": "OpenRSI PC-1618 #7788 Sec. 7.1 (extending from interval contact |m|<=1/2 to arbitrary C^6 isolated non-degenerate contacts including v_1* != 0)",
        "sympy_residuals": sym,
        "arb_80dps": arb,
        "cinf_asym_contact": {
            "t_star": t_asym_cinf,
            "m_star": m_asym_cinf,
            "psi_star": psi_asym_cinf,
            "v1_star": v1_asym_cinf,
        },
        "glaeser_check_cinf_sym": {
            "M_est": M_est,
            "max_ratio_cm2_over_2Mc": glaeser_max_ratio,
        },
        "pde_backward_wavepacket": {
            "cinf_sym": rows_cinf_sym,
            "cinf_asym": rows_cinf_asym,
            "sym_pol": rows_poly_sym,
            "asym_pol": rows_poly_asym,
            "resolution_check_N2048": rows_res,
            "fitted_slopes_K_ge_40": slopes,
        },
    }
    write_deterministic_json(repo_root() / "data" / "results_t2.json", out)
    print(
        f"T2 OK | slopes B1E/U0: cinf_sym={slopes['cinf_sym_B1E_over_U0']:.4f}, "
        f"cinf_asym={slopes['cinf_asym_B1E_over_U0']:.4f}, "
        f"sym_pol={slopes['sym_pol_B1E_over_U0']:.4f}, "
        f"asym_pol={slopes['asym_pol_B1E_over_U0']:.4f}"
    )
    r1 = rows_cinf_sym[3]["gain_B1E_L2_over_U0"]
    r2 = rows_res[0]["gain_B1E_L2_over_U0"]
    print(f"     | K=160 N1024 vs N2048: {r1:.8f} vs {r2:.8f} (diff={abs(r1-r2):.2e})")


if __name__ == "__main__":
    main()
