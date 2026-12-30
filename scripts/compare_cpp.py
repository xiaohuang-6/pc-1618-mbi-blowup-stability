"""Compare zero-warning ISO C++17 crosscheck output against Python T1-T5 results."""
from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _guard import refuse_python_optimize, repo_root, write_deterministic_json

refuse_python_optimize()


def main() -> None:
    root = repo_root()
    data = root / "data"
    t1 = json.loads((data / "results_t1.json").read_text())
    t2 = json.loads((data / "results_t2.json").read_text())
    t3 = json.loads((data / "results_t3.json").read_text())
    t4 = json.loads((data / "results_t4.json").read_text())
    t5 = json.loads((data / "results_t5.json").read_text())

    with tempfile.TemporaryDirectory() as td:
        bin_path = Path(td) / "crosscheck"
        subprocess.run(
            [
                "g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                str(root / "cpp" / "crosscheck.cpp"), "-o", str(bin_path),
            ],
            check=True,
        )
        res = subprocess.run([str(bin_path)], check=True, capture_output=True, text=True)
        cpp = json.loads(res.stdout)

    # Extract Python counterparts
    lg25 = [g for g in t1["numerical"]["exact_sine_lg_convergence"] if abs(g["s0"] - 0.25) < 1e-9][0]
    py_env_n32 = [r for r in lg25["rows"] if r["n"] == 32][0]["K_pow_14_env_s0"]
    py_pred_lg = lg25["pred_C_LG"]
    py_t2_tstar = t2["arb_80dps"]["cinf_sym"]["t_star_float"]
    py_t2_gain40 = [r for r in t2["pde_backward_wavepacket"]["cinf_sym"] if r["K"] == 40][0]["gain_B1E_L2_over_U0"]
    py_t3_640 = [r for r in t3["numerical"]["mu0_K_scaling"] if r["K"] == 640][0]["r0_from_R_div_K14"]
    # Compare against K=640 from t3 or check exact t3 K=320/1280 range (note we put K=640 in C++; let's check both!)
    py_t3_320 = [r for r in t3["numerical"]["mu0_K_scaling"] if r["K"] == 320][0]["r0_from_R_div_K14"]
    py_t3_1280 = [r for r in t3["numerical"]["mu0_K_scaling"] if r["K"] == 1280][0]["r0_from_R_div_K14"]
    py_t3_fracC_1024 = [r for r in t3["numerical"]["PM_modified_energy_proof"] if r["K"] == 1024][0]["frac_C_envelope_energy"]
    py_g0 = float(t4["arb_and_numerical"]["G_even_0_mp_35"])
    py_gstar = float(t4["arb_and_numerical"]["G_even_star_mp_35"])
    py_g2 = [r for r in t4["arb_and_numerical"]["ode_vs_exact_kummer"] if abs(r["kappa"] - 2.0) < 1e-9][0]["G_even_exact"]
    py_inv_go0 = float(t4["arb_and_numerical"]["inv_G0_odd_arb_40"])
    py_inv_gostar = [r for r in t4["arb_and_numerical"]["ode_vs_exact_kummer"] if abs(r["kappa"] - 0.6531433086329419) < 1e-6][0]["worst_case_sup_exact_1_over_G_odd"]
    py_inv_go2 = [r for r in t4["arb_and_numerical"]["ode_vs_exact_kummer"] if abs(r["kappa"] - 2.0) < 1e-9][0]["worst_case_sup_exact_1_over_G_odd"]
    py_i4_r32 = [r for r in t5["numerical"]["interior_H4_1_cutoff_scaling"] if abs(r["R"] - 32.0) < 1e-9][0]["norm_k4"]

    checks = {
        "T1_env_n32_rel_diff": abs(cpp["T1_env_n32_s025"] - py_env_n32) / py_env_n32,
        "T1_pred_LG_rel_diff": abs(cpp["T1_pred_LG_s025"] - py_pred_lg) / py_pred_lg,
        "T1_mono_max_inc_K80": cpp["T1_mono_max_inc_K80"],
        "T2_t_star_rel_diff": abs(cpp["T2_t_star_cinf_sym"] - py_t2_tstar) / py_t2_tstar,
        "T2_fd_vs_spectral_gain40_rel_diff": abs(cpp["T2_fd_gain_K40"] - py_t2_gain40) / py_t2_gain40,
        "T3_K640_rel_diff": abs(cpp["T3_polar1_mu0_K640"] - py_t3_640) / py_t3_640,
        "T3_cpp_K640_between_py_320_and_1280": (py_t3_320 * 0.99 <= cpp["T3_polar1_mu0_K640"] <= py_t3_1280 * 1.01),
        "T3_fracC_K1024_rel_diff": abs(cpp["T3_fracC_K1024"] - py_t3_fracC_1024) / py_t3_fracC_1024,
        "T4_G0_rel_diff": abs(cpp["T4_G_0"] - py_g0) / py_g0,
        "T4_Gstar_rel_diff": abs(cpp["T4_G_star"] - py_gstar) / py_gstar,
        "T4_G2_rel_diff": abs(cpp["T4_G_2"] - py_g2) / py_g2,
        "T4_inv_Go0_rel_diff": abs(cpp["T4_inv_Go_0"] - py_inv_go0) / py_inv_go0,
        "T4_inv_Gostar_rel_diff": abs(cpp["T4_inv_Go_star"] - py_inv_gostar) / py_inv_gostar,
        "T4_inv_Go2_rel_diff": abs(cpp["T4_inv_Go_2"] - py_inv_go2) / py_inv_go2,
        "T4_inv_Go_strictly_decreasing_samples": (cpp["T4_inv_Go_0"] > cpp["T4_inv_Go_star"] > cpp["T4_inv_Go_2"]),
        "T5_max_speed_mc50k": cpp["T5_max_speed_mc50k"],
        "T5_I4_R32_rel_diff": abs(cpp["T5_I4_norm_R32"] - py_i4_r32) / py_i4_r32,
    }

    assert checks["T1_env_n32_rel_diff"] < 1e-10
    assert checks["T1_pred_LG_rel_diff"] < 1e-14
    assert checks["T1_mono_max_inc_K80"] <= 1e-12
    assert checks["T2_t_star_rel_diff"] < 1e-14
    assert checks["T2_fd_vs_spectral_gain40_rel_diff"] < 1e-2  # 4th-order FD vs spectral
    assert checks["T3_K640_rel_diff"] < 1e-8
    assert checks["T3_cpp_K640_between_py_320_and_1280"]
    assert checks["T3_fracC_K1024_rel_diff"] < 1e-7
    assert checks["T4_G0_rel_diff"] < 1e-3  # x_max=30 truncation
    assert checks["T4_Gstar_rel_diff"] < 1e-3
    assert checks["T4_G2_rel_diff"] < 1e-3
    assert checks["T4_inv_Go0_rel_diff"] < 1e-3
    assert checks["T4_inv_Gostar_rel_diff"] < 1e-3
    assert checks["T4_inv_Go2_rel_diff"] < 1e-3
    assert checks["T4_inv_Go_strictly_decreasing_samples"]
    assert checks["T5_max_speed_mc50k"] <= 1.0 + 1e-14
    assert checks["T5_I4_R32_rel_diff"] < 1e-13

    out = {
        "compiler_flags": "g++ -std=c++17 -O2 -Wall -Wextra -Werror",
        "warnings": 0,
        "cpp_raw": cpp,
        "comparisons": checks,
        "all_passed": True,
    }
    write_deterministic_json(data / "cpp_crosscheck.json", out)
    print(
        f"CPP OK | T1={checks['T1_env_n32_rel_diff']:.2e} | T1_LG={checks['T1_pred_LG_rel_diff']:.2e} | "
        f"T2_t*={checks['T2_t_star_rel_diff']:.2e} | T2_FD={checks['T2_fd_vs_spectral_gain40_rel_diff']:.2e} | "
        f"T3_640={checks['T3_K640_rel_diff']:.2e} | T3_fC={checks['T3_fracC_K1024_rel_diff']:.2e} | "
        f"T4_G0={checks['T4_G0_rel_diff']:.2e} | T4_1/Go0={checks['T4_inv_Go0_rel_diff']:.2e} | T5_I4={checks['T5_I4_R32_rel_diff']:.2e}"
    )


if __name__ == "__main__":
    main()
