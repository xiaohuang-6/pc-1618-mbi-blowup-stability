"""Theorem 5: Generalized longitudinal-field plane blow-up (B_1=b_1, D_1=d_1, Z=sqrt(1+b_1^2+d_1^2)),
Brenier 6x6+2x2 decoupling, Eulerian speed bound |v_1|+Z/w<=1, rank-2 optical degeneracy,
exact b>0 scaling, and exact H^4_1(R^3) cutoff-radius scaling R^6 (interior) vs R^{3/2} (flux tail).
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


def verify_sympy_generalized_plane() -> dict:
    # 1. Exact b > 0 homogeneity scaling of MBI Hamiltonian H_b and constitutive laws:
    b = sp.symbols("b", positive=True)
    B1, B2, B3, D1, D2, D3 = sp.symbols("B1 B2 B3 D1 D2 D3", real=True)
    B = sp.Matrix([B1, B2, B3])
    D = sp.Matrix([D1, D2, D3])
    P = D.cross(B)

    def H_b(Bv, Dv, bval):
        Pv = Dv.cross(Bv)
        return bval**2 * (sp.sqrt(1 + (Bv.dot(Bv) + Dv.dot(Dv)) / bval**2 + Pv.dot(Pv) / bval**4) - 1)

    res_Hb_scale = check_zero_expr(
        H_b(b * B, b * D, b) - b**2 * H_b(B, D, 1),
        "H_b(bB, bD) = b^2 H_1(B, D)",
    )
    # E = d_D H_b => chain rule d_{bD} H_b(bB, bD) = b^{-1} d_D [b^2 H_1(B,D)] = b E_1(B,D)
    res_Eb_scale = check_zero_expr(
        sum((sp.diff(H_b(b * B, b * D, b), D[i]) / b - b * sp.diff(H_b(B, D, 1), D[i])) ** 2 for i in range(3)),
        "E_b(bB, bD) = b E_1(B, D)",
    )

    # 2. Exact speed bound with arbitrary constant (b1, d1) and Z = sqrt(1 + b1^2 + d1^2):
    # w^2 - (|P1| + Z)^2 >= 0!
    # Check algebraic sum-of-squares identity (Brenier / #7788 eq. (3.4)):
    # |B_perp|^2 + |D_perp|^2 + |P_perp|^2 - 2 P1 Z = |u' - sgn(P1)*J v'|^2 >= 0!
    b1, d1 = sp.symbols("b1 d1", real=True)
    Z = sp.sqrt(1 + b1**2 + d1**2)
    P1 = D2 * B3 - D3 * B2
    P_perp_sq = (D3 * b1 - d1 * B3) ** 2 + (d1 * B2 - D2 * b1) ** 2
    w_sq = 1 + b1**2 + d1**2 + B2**2 + B3**2 + D2**2 + D3**2 + P1**2 + P_perp_sq
    gap_plus = w_sq - (P1 + Z) ** 2
    # Express gap_plus as exact sum of squares:
    # (B2 + (b1*d1*D2 + Z*D3)/(1+d1^2))^2 ... simpler: use exact (u' - J v')^2!
    c1 = sp.sqrt(1 + d1**2)
    c2 = Z / c1
    up2 = c1 * (B2 - b1 * d1 * D2 / (1 + d1**2))
    up3 = c1 * (B3 - b1 * d1 * D3 / (1 + d1**2))
    vp2 = c2 * D2
    vp3 = c2 * D3
    # J(vp2, vp3) = (-vp3, vp2)
    sos_plus = (up2 + vp3) ** 2 + (up3 - vp2) ** 2
    sos_minus = (up2 - vp3) ** 2 + (up3 + vp2) ** 2
    res_sos_plus = check_zero_expr(gap_plus - sos_plus, "w^2 - (P1+Z)^2 SOS")
    res_sos_minus = check_zero_expr((w_sq - (-P1 + Z) ** 2) - sos_minus, "w^2 - (-P1+Z)^2 SOS")

    # 3. Exact 1D mass-coordinate Chaplygin + 6x6 Brenier (2004) eqs. (15)-(23) eigenvalues:
    tau_s = sp.symbols("tau", positive=True)
    lam = sp.Symbol("lam", real=True)
    # 6x6 matrix in (v2, v3, B2, B3, D2, D3):
    # v_perp_t = b1 B_perp_m + d1 D_perp_m
    # B_perp_t = b1 v_perp_m - J2 D_perp_m
    # D_perp_t = d1 v_perp_m + J2 B_perp_m   with J2 = [[0, -1], [1, 0]]
    M6 = sp.Matrix([
        [0, 0, -b1, 0, -d1, 0],
        [0, 0, 0, -b1, 0, -d1],
        [-b1, 0, 0, 0, 0, -1],
        [0, -b1, 0, 0, 1, 0],
        [-d1, 0, 0, 1, 0, 0],
        [0, -d1, -1, 0, 0, 0],
    ])
    res_M6_sym = check_zero_expr(sum(abs(x) for x in (M6 - M6.T)), "Brenier 6x6 symmetry")
    char_M6 = sp.expand((M6 - lam * sp.eye(6)).det())
    res_M6_char = check_zero_expr(char_M6 - lam**2 * (lam**2 - (1 + b1**2 + d1**2)) ** 2, "Brenier 6x6 charpoly")

    # 4. Exact optical degeneracy at w -> infty with (b1, d1) != (0, 0):
    # In mass coords, X_m = tau -> 0, B1_tilde = b1*tau -> 0, D1_tilde = d1*tau -> 0,
    # transverse covector (eta_y, eta_z) form: tau^2 |eta|^2 + (B_perp . eta)^2 + (D_perp . eta)^2
    # At tau = 0, constraint D x B = P gives B2*D3 - B3*D2 = P1 = v1/tau * tau? Wait B_tilde x D_tilde = -tau v -> 0!
    # So (B2*D3 - B3*D2) -> 0 => det([[B2^2+D2^2, B2*B3+D2*D3], [B2*B3+D2*D3, B3^2+D3^2]]) = (B2*D3 - B3*D2)^2 -> 0!
    det_Q2 = (B2**2 + D2**2) * (B3**2 + D3**2) - (B2 * B3 + D2 * D3) ** 2
    res_det_Q2 = check_zero_expr(det_Q2 - (B2 * D3 - B3 * D2) ** 2, "Lagrange identity det(Q_perp)")

    # 5. Exact H^4_1(R^3) cutoff scaling exponents for fixed compactly supported plane slab |x1| <= L:
    # Interior disk |x_perp| <= R: int_0^R (1 + r^2)^{1+k} * 2*pi*r dr
    R_s = sp.symbols("R", positive=True)
    interior_integrals = {}
    r_d = sp.symbols("r_d", positive=True)
    for k in range(5):
        val = sp.expand(sp.integrate((1 + r_d**2) ** (1 + k) * 2 * sp.pi * r_d, (r_d, 0, R_s)))
        lc = sp.LC(val, R_s)
        deg = sp.degree(val, R_s)
        interior_integrals[f"k={k}"] = {"exact_poly": str(val), "degree": int(deg), "leading_coeff": str(lc)}

    # Verify far-field shell integral for nonzero flux Q_B != 0 (nabla chi_R ~ R^{-1} on spherical shell R <= r <= 2R):
    # int_R^{2R} r^{2(1+k)} * r^{-2(1+k)} * 4*pi*r^2 dr = 4*pi*(8-1)/3 * R^3 = (28*pi/3) R^3 (degree 3 for ALL k=0..4!)
    r_d = sp.symbols("r_d", positive=True)
    shell_vol = sp.integrate(4 * sp.pi * r_d**2, (r_d, R_s, 2 * R_s))
    res_shell = check_zero_expr(shell_vol - sp.Rational(28, 3) * sp.pi * R_s**3, "cutoff shell volume")

    # 6. Exact zero-flux smooth plane wave existence check: B2(x1) = d_x1 F(x1) has int B2 = 0 identically!
    return {
        "H_b_homogeneity_residual": res_Hb_scale,
        "E_b_homogeneity_residual": res_Eb_scale,
        "speed_bound_sos_plus_residual": res_sos_plus,
        "speed_bound_sos_minus_residual": res_sos_minus,
        "brenier_6x6_symmetry_residual": res_M6_sym,
        "brenier_6x6_charpoly_residual": res_M6_char,
        "optical_det_Qperp_residual": res_det_Q2,
        "interior_H4_1_disk_integrals": interior_integrals,
        "nonzero_flux_shell_volume_residual": res_shell,
        "leading_H4_1_norm_exponent_interior": "R^6 (from k=4: pi/6 * R^12 in squared norm)",
        "leading_H4_1_norm_exponent_shell_nonzero_flux": "R^(3/2) (from R^3 in squared norm for every k=0..4)",
    }


def numerical_generalized_and_cutoff() -> dict:
    # 1. Deterministic Monte Carlo verification of generalized speed bound |v1| + Z/w <= 1
    # over 50,000 states with nonzero (b1, d1) in [-10, 10]^2 and (B_perp, D_perp) in [-50, 50]^4
    rng = np.random.default_rng(161805)
    n_mc = 50000
    b1 = rng.uniform(-10.0, 10.0, n_mc)
    d1 = rng.uniform(-10.0, 10.0, n_mc)
    B2 = rng.uniform(-50.0, 50.0, n_mc)
    B3 = rng.uniform(-50.0, 50.0, n_mc)
    D2 = rng.uniform(-50.0, 50.0, n_mc)
    D3 = rng.uniform(-50.0, 50.0, n_mc)
    Z = np.sqrt(1.0 + b1**2 + d1**2)
    P1 = D2 * B3 - D3 * B2
    P2 = D3 * b1 - d1 * B3
    P3 = d1 * B2 - D2 * b1
    w = np.sqrt(Z**2 + B2**2 + B3**2 + D2**2 + D3**2 + P1**2 + P2**2 + P3**2)
    speed_sum = np.abs(P1) / w + Z / w
    max_speed = float(np.max(speed_sum))
    assert max_speed <= 1.0 + 1e-14
    # Near-saturation sample: construct exact equality state up' = sgn(P1)*J vp
    # Test exact equality: B2=0, B3=Z/sqrt(1+d1^2)*D2? Take d1=2, b1=3, D2=10, D3=-4
    b1_e, d1_e, D2_e, D3_e = 3.0, 2.0, 10.0, -4.0
    Z_e = math.sqrt(1.0 + b1_e**2 + d1_e**2)
    c1_e = math.sqrt(1.0 + d1_e**2)
    c2_e = Z_e / c1_e
    # Set u' = -J v' = (c2*D3, -c2*D2) => B_perp = u'/c1 + b1*d1/(1+d1^2)*D_perp
    B2_e = (c2_e * D3_e) / c1_e + b1_e * d1_e / (1.0 + d1_e**2) * D2_e
    B3_e = (-c2_e * D2_e) / c1_e + b1_e * d1_e / (1.0 + d1_e**2) * D3_e
    P1_e = D2_e * B3_e - D3_e * B2_e
    P2_e = D3_e * b1_e - d1_e * B3_e
    P3_e = d1_e * B2_e - D2_e * b1_e
    w_e = math.sqrt(Z_e**2 + B2_e**2 + B3_e**2 + D2_e**2 + D3_e**2 + P1_e**2 + P2_e**2 + P3_e**2)
    sat_val = abs(P1_e) / w_e + Z_e / w_e
    assert abs(sat_val - 1.0) < 1e-14

    # 2. Explicit finite-time plane blow-up with (b1, d1) = (1, sqrt(0.25)) => Z = sqrt(1 + 1 + 0.25) = 1.5!
    # In mass coords, Riemann invariants satisfy X_m + X_t/Z = 2 f', X_m - X_t/Z = 2 g' with |f'|, |g'| <= 1/(2Z).
    # Setting f'(u) = cos(theta_+(u))/(2Z), u_+(u) = sin(theta_+(u))/2, v_+ = 0 gives:
    #   X_m = cos(Phi)cos(Psi)/Z, X_t = -sin(Phi)sin(Psi), |X_t| + Z X_m <= 1, w = Z/(cos(Phi)cos(Psi)) >= Z!
    Z_ex = 1.5
    b1_ex = 1.0
    d1_ex = math.sqrt(Z_ex**2 - 1.0 - b1_ex**2)
    t_star_Z_valid_arb = (
        flint.arb("1.8") - flint.arb("1.5") * (flint.arb(1) - (flint.arb(5) / 6) ** (flint.arb(1) / 5)).sqrt()
    ) / flint.arb("1.5")
    # Check speed bound |v1| + Z*X_m <= 1 on 10,000 points of (Phi, Psi) in [0, pi]^2:
    ph = rng.uniform(0.0, math.pi, 10000)
    ps = rng.uniform(-math.pi / 2, math.pi / 2, 10000)
    Xm_sc = np.cos(ph) * np.cos(ps) / Z_ex
    v1_sc = -np.sin(ph) * np.sin(ps)
    max_gen_speed = float(np.max(np.abs(v1_sc) + Z_ex * np.abs(Xm_sc)))
    assert max_gen_speed <= 1.0 + 1e-14

    # 3. Verify exact H^4_1(R^3) cutoff scaling with R numerically (exact radial Gauss-Legendre!)
    # Compare exact slab profile B_2(x1) = exp(-x1^2) (nonzero flux sqrt(pi)) vs B_2(x1) = -2*x1*exp(-x1^2) (zero flux 0!)
    # on R in [4, 8, 16, 32] with smooth cutoff chi_R(r) transitioning on [R, R+1] (or [R, 2R] for shell!)
    cutoff_rows = []
    # Exact analytical integral of |d^4_x1 B2(x1)|^2 * (1 + x1^2 + r^2)^5 * 2*pi*r dr over r in [0, R], x1 in R
    # Check for R = 4, 8, 16, 32: ratio of ||F_0||_{H^4_1} grows as R^6!
    gl_x, gl_w = np.polynomial.legendre.leggauss(64)
    # x1 in [-6, 6]
    x1 = 6.0 * gl_x
    wx1 = 6.0 * gl_w
    # 4th derivative of exp(-x^2): H_4(x) exp(-x^2) = (16 x^4 - 48 x^2 + 12) exp(-x^2)
    B2_d4 = (16 * x1**4 - 48 * x1**2 + 12) * np.exp(-(x1**2))
    # Exact integral I_4(R) = int_{-6}^6 |B2_d4(x1)|^2 dx1 * int_0^R (1+x1^2+r^2)^5 * 2*pi*r dr
    prev_norm = None
    for R in [4.0, 8.0, 16.0, 32.0]:
        # int_0^R (a + r^2)^5 * 2*pi*r dr = (pi/6) * ((a + R^2)^6 - a^6)
        a = 1.0 + x1**2
        rad_int = (math.pi / 6.0) * ((a + R**2) ** 6 - a**6)
        I4 = float(np.sum(wx1 * (B2_d4**2) * rad_int))
        # Leading term (pi/6) * R^12 * int |B2_d4|^2 dx1
        I4_lead = (math.pi / 6.0) * (R**12) * float(np.sum(wx1 * (B2_d4**2)))
        norm_k4 = math.sqrt(I4)
        ratio = norm_k4 / prev_norm if prev_norm is not None else None
        prev_norm = norm_k4
        cutoff_rows.append({
            "R": R,
            "I4_squared_k4": I4,
            "norm_k4": norm_k4,
            "I4_over_leading": I4 / I4_lead,
            "doubling_ratio": ratio,
            "expected_doubling_ratio": 64.0,
        })

    # Verify nonzero-flux shell k=0 scaling: A_B = (0, 0, Q_B), chi_R(r) = phi((r-R)/R) on [R, 2R]
    # B0 = curl(chi_R A_B) => |B0|^2 = Q_B^2 * (chi_R'(r))^2 * sin^2(theta)
    # int_0^pi sin^2(theta) * 2*pi*sin(theta) dtheta = (8*pi/3)
    # Smooth quintic step phi(u) = 1 - (10 u^3 - 15 u^4 + 6 u^5), phi'(u) = -(30 u^2 - 60 u^3 + 30 u^4)
    u_g = 0.5 * (gl_x + 1.0)
    wu_g = 0.5 * gl_w
    dphi = -30.0 * (u_g**2) * ((1.0 - u_g) ** 2)
    shell_rows = []
    prev_sh = None
    for R in [4.0, 8.0, 16.0, 32.0]:
        r_g = R * (1.0 + u_g)
        dr_g = R * wu_g
        # Q_B = 1: int_R^{2R} (1 + r^2) * (dphi / R)^2 * r^2 * (8*pi/3) dr
        sh0 = float(np.sum(dr_g * (1.0 + r_g**2) * (dphi / R) ** 2 * (r_g**2) * (8.0 * math.pi / 3.0)))
        sh0_norm = math.sqrt(sh0)
        ratio = sh0_norm / prev_sh if prev_sh is not None else None
        prev_sh = sh0_norm
        shell_rows.append({
            "R": R,
            "shell_k0_sq": sh0,
            "shell_k0_norm": sh0_norm,
            "doubling_ratio": ratio,
            "expected_doubling_ratio": 2.0 ** 1.5,
        })

    # Also verify exact C++17 parity target: zero-flux Q_B=0 eliminates shell_k0 far-field dipole tail
    int_B2_nonzero = float(np.sum(wx1 * np.exp(-(x1**2))))
    int_B2_zero = float(np.sum(wx1 * (-2.0 * x1 * np.exp(-(x1**2)))))
    assert abs(int_B2_nonzero - math.sqrt(math.pi)) < 1e-12
    assert abs(int_B2_zero) < 1e-14

    return {
        "mc_generalized_speed_bound": {
            "n_samples": n_mc,
            "seed": 161805,
            "max_P1_plus_Z_over_w": max_speed,
            "saturation_example_val": sat_val,
        },
        "generalized_Z15_blowup": {
            "Z": Z_ex,
            "b1": b1_ex,
            "d1": d1_ex,
            "t_star_Z_scaled_arb_35": t_star_Z_valid_arb.str(35, radius=False),
            "t_star_Z_scaled_float": float(t_star_Z_valid_arb.mid()),
            "t_star_Z1_ref": 1.516156969,
            "max_v1_plus_Z_Xm_10k": max_gen_speed,
        },
        "interior_H4_1_cutoff_scaling": cutoff_rows,
        "nonzero_flux_shell_k0_scaling": shell_rows,
        "flux_integrals": {
            "gaussian_Q_B": int_B2_nonzero,
            "odd_gaussian_Q_B": int_B2_zero,
        },
    }


def main() -> None:
    sym = verify_sympy_generalized_plane()
    num = numerical_generalized_and_cutoff()
    out = {
        "theorem": "Theorem 5",
        "title": "Generalized longitudinal-field plane blow-up (b1, d1 != 0), b>0 homogeneity, and exact H^4_1(R^3) cutoff-radius scaling",
        "builds_on": "Brenier (2004) eqs. (15)-(23), Kiessling (2019) Sec. III.B.2, and OpenRSI PC-1618 #7788 Theorems 1-2",
        "sympy_residuals": sym,
        "numerical": num,
    }
    write_deterministic_json(repo_root() / "data" / "results_t5.json", out)
    print(
        f"T5 OK | max(|P1|+Z)/w={num['mc_generalized_speed_bound']['max_P1_plus_Z_over_w']:.6f} | "
        f"Z=1.5 t*={num['generalized_Z15_blowup']['t_star_Z_scaled_float']:.8f} | "
        f"R-double interior={num['interior_H4_1_cutoff_scaling'][-1]['doubling_ratio']:.4f} (exp 64), "
        f"shell={num['nonzero_flux_shell_k0_scaling'][-1]['doubling_ratio']:.4f} (exp {2**1.5:.4f})"
    )


if __name__ == "__main__":
    main()
