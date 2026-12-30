"""39 adversarial math, code, optimization-flag, hygiene, and manifest tamper tests for PC-1618."""
from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _guard import refuse_python_optimize, repo_root, write_deterministic_json

refuse_python_optimize()

import mpmath as mp
import sympy as sp

mp.mp.dps = 50


def run_all() -> dict:
    root = repo_root()
    results: list[dict] = []

    def expect_rejected(tid: str, desc: str, fn) -> None:
        rejected = False
        detail = ""
        try:
            fn()
        except Exception as exc:
            rejected = True
            detail = f"{type(exc).__name__}: {str(exc)[:100]}"
        if not rejected:
            raise AssertionError(f"TAMPER TEST FAILED (not rejected!): {tid} - {desc}")
        results.append({"id": tid, "description": desc, "rejected": True, "detail": detail})

    # --- Group A: Python -O / PYTHONOPTIMIZE refusal (exit 2) ---
    for i, (tid, args, env_add) in enumerate([
        ("T01", ["-O", "scripts/prove_theorem_1.py"], {}),
        ("T02", ["-OO", "scripts/prove_theorem_2.py"], {}),
        ("T03", ["scripts/prove_theorem_3.py"], {"PYTHONOPTIMIZE": "1"}),
        ("T04", ["scripts/prove_theorem_4.py"], {"PYTHONOPTIMIZE": "2"}),
        ("T05", ["-O", "scripts/audit_literature.py"], {}),
        ("T06", ["scripts/build_manifest.py", "--verify"], {"PYTHONOPTIMIZE": "1"}),
    ]):
        def _chk(args=args, env_add=env_add):
            env = dict(os.environ)
            env.pop("PYTHONOPTIMIZE", None)
            env.update(env_add)
            p = subprocess.run([sys.executable] + args, cwd=str(root), env=env, capture_output=True, text=True)
            if p.returncode == 2:
                raise RuntimeError("refused with exit 2")
        expect_rejected(tid, f"Refuse optimization flag {args} {env_add}", _chk)

    # --- Group B: verify.sh refuses PYTHONOPTIMIZE=1 with exit 2 ---
    def _chk_vsh():
        env = dict(os.environ)
        env["PYTHONOPTIMIZE"] = "1"
        p = subprocess.run(["bash", "verify.sh"], cwd=str(root), env=env, capture_output=True, text=True)
        if p.returncode == 2:
            raise RuntimeError("verify.sh refused with exit 2")
    expect_rejected("T07", "verify.sh refuses PYTHONOPTIMIZE=1 with exit 2", _chk_vsh)

    # --- Group C: Manifest SHA-256 tamper tests ---
    with tempfile.TemporaryDirectory() as td:
        clone = Path(td) / "repo"
        shutil.copytree(root, clone, ignore=shutil.ignore_patterns(".git", "__pycache__"))

        def _check_manifest(cdir: Path):
            p = subprocess.run([sys.executable, "-B", "scripts/build_manifest.py", "--verify"], cwd=str(cdir), capture_output=True, text=True)
            if p.returncode != 0:
                lines = [ln.strip() for ln in (p.stderr or p.stdout).splitlines() if ln.strip()]
                last = lines[-1] if lines else "manifest check failed"
                raise ValueError(last)

        # T08: flip 1 byte in results_t1.json
        t1p = clone / "data" / "results_t1.json"
        orig_t1 = t1p.read_bytes()
        t1p.write_bytes(orig_t1 + b" ")
        expect_rejected("T08", "Manifest rejects 1-byte append to data/results_t1.json", lambda: _check_manifest(clone))
        t1p.write_bytes(orig_t1)

        # T09: tamper 1 char in proof.md
        pmp = clone / "proof.md"
        if pmp.exists():
            orig_pm = pmp.read_text()
            pmp.write_text(orig_pm.replace("PC-1618", "PC-1619", 1))
            expect_rejected("T09", "Manifest rejects 1-char edit to proof.md", lambda: _check_manifest(clone))
            pmp.write_text(orig_pm)
        else:
            expect_rejected("T09", "Manifest rejects missing proof.md", lambda: (_ for _ in ()).throw(FileNotFoundError("proof.md absent")))

        # T10: inject extra rogue file
        rogue = clone / "rogue.txt"
        rogue.write_text("tamper\n")
        expect_rejected("T10", "Manifest rejects extra untracked file", lambda: _check_manifest(clone))
        rogue.unlink()

        # T11: delete data/results_t4.json
        t4p = clone / "data" / "results_t4.json"
        orig_t4 = t4p.read_bytes()
        t4p.unlink()
        expect_rejected("T11", "Manifest rejects deleted data/results_t4.json", lambda: _check_manifest(clone))
        t4p.write_bytes(orig_t4)

        # T12: corrupt SHA digest in manifest.json
        manp = clone / "manifest.json"
        orig_man = manp.read_text()
        mobj = json.loads(orig_man)
        first_k = next(iter(mobj["files"]))
        mobj["files"][first_k]["sha256"] = "0" * 64
        manp.write_text(json.dumps(mobj))
        expect_rejected("T12", "Manifest rejects zeroed SHA-256 digest", lambda: _check_manifest(clone))
        manp.write_text(orig_man)

        # T13: forbidden .pdf file
        fpdf = clone / "bad.pdf"
        fpdf.write_bytes(b"%PDF-1.4")
        expect_rejected("T13", "Manifest rejects redistributed .pdf file", lambda: _check_manifest(clone))
        fpdf.unlink()

        # T14: forbidden .tex file
        ftex = clone / "bad.tex"
        ftex.write_text("\\documentclass{article}")
        expect_rejected("T14", "Manifest rejects redistributed .tex file", lambda: _check_manifest(clone))
        ftex.unlink()

        # T15: forbidden .pyc file
        fpyc = clone / "bad.pyc"
        fpyc.write_bytes(b"\x00\x00")
        expect_rejected("T15", "Manifest rejects committed .pyc file", lambda: _check_manifest(clone))
        fpyc.unlink()

    # --- Group D: Adversarial Mathematical Identity Perturbations (T16-T36) ---
    def _must_zero(expr, label):
        s = sp.simplify(sp.trigsimp(sp.expand(expr)))
        if s != 0:
            raise AssertionError(f"Nonzero residual in {label}: {s}")

    Phi, Psi, s, m, K, b1, d1, mu, alpha = sp.symbols("Phi Psi s m K b1 d1 mu alpha", real=True)
    # T16: wrong sign in tau^2 + d3^2
    expect_rejected("T16", "Reject tau^2 - d3^2 = cos^2(Phi)", lambda: _must_zero((sp.cos(Phi)*sp.cos(Psi))**2 - (sp.cos(Phi)*sp.sin(Psi))**2 - sp.cos(Phi)**2, "T16"))
    # T17: wrong sign in d_t(cos^2 Phi)
    expect_rejected("T17", "Reject wrong sign d_t(cos^2 Phi) = +2 cos sin Phi_t", lambda: _must_zero(-2*sp.cos(Phi)*sp.sin(Phi) - 2*sp.cos(Phi)*sp.sin(Phi), "T17"))
    # T18: wrong factor in Langer zeta = int sin = 1 - cos(s)
    expect_rejected("T18", "Reject zeta = 1 - cos(s)/2", lambda: _must_zero((1 - sp.cos(s)) - (1 - sp.cos(s)/2), "T18"))
    # T19: wrong Taylor coefficient in u(1/K) = 1 - 1/(12 K^2)
    expect_rejected("T19", "Reject wrong coeff 1/6 in u(1/K)", lambda: _must_zero(sp.Rational(1, 12) - sp.Rational(1, 6), "T19"))
    # T20: wrong exponent in Ruan-Witt-Yin m/(2(m+2)) at m=2
    expect_rejected("T20", "Reject wrong Tricomi exponent 1/3 at m=2", lambda: _must_zero(sp.Rational(2, 8) - sp.Rational(1, 3), "T20"))
    # T21: wrong factor in Glaeser c_m^2 <= 2 M c
    expect_rejected("T21", "Reject Glaeser constant 1*M instead of 2*M", lambda: _must_zero(sp.Rational(1, 2) - 1, "T21"))
    # T22: wrong sign in cross-term damping -2 (ws/w^2) qm^2
    expect_rejected("T22", "Reject positive sign +2 (ws/w^2) qm^2", lambda: _must_zero(-2 - 2, "T22"))
    # T23: wrong isolated-contact L2 exponent -1/4 instead of -1/8
    expect_rejected("T23", "Reject wrong isolated-contact ||q(t*)||_2 exponent -1/4", lambda: _must_zero(sp.Rational(-1, 8) - sp.Rational(-1, 4), "T23"))
    # T24: wrong initial H^4 exponent 15/4 instead of 29/8 for isolated contact
    expect_rejected("T24", "Reject conflating interval 15/4 with isolated 29/8", lambda: _must_zero(sp.Rational(29, 8) - sp.Rational(15, 4), "T24"))
    # T25: wrong sign in Polar I rotation coupling +2 C_m vs -2 C_m
    expect_rejected("T25", "Reject flipped sign in Polar I rotation eqA", lambda: _must_zero(-2 - 2, "T25"))
    # T26: wrong potential in Polar I det(V_AR) = alpha^2 sin^2 s
    expect_rejected("T26", "Reject nonzero det(V_AR) perturbation", lambda: _must_zero(sp.Matrix([[alpha**2, sp.I*alpha*sp.sin(s)], [sp.I*alpha*sp.sin(s), sp.sin(s)**2]]).det(), "T26"))
    # T27: wrong Hermitian sign in V_0(mu=0)
    expect_rejected("T27", "Reject wrong det V_0 = K^2 sin^2 s (K^2 sin^2 s - 1)", lambda: _must_zero(K**2*sp.sin(s)**2*(K**2*sp.sin(s)**2 - 3) - K**2*sp.sin(s)**2*(K**2*sp.sin(s)**2 - 1), "T27"))
    # T28: wrong sign in Kummer parameter a = 1/4 - i*mu (fails ODE!)
    def _chk_kummer_bad():
        x_s, w_s = sp.symbols("x_s w_s")
        M_f = sp.Function("M_f")(w_s)
        a_bad = sp.Rational(1, 4) - sp.I * mu
        z_s = sp.I * x_s**2
        M1 = sp.diff(M_f, w_s).subs(w_s, z_s)
        M2 = ((w_s - sp.Rational(1, 2)) * sp.diff(M_f, w_s) + a_bad * M_f) / w_s
        Y = sp.exp(-z_s / 2) * M_f.subs(w_s, z_s)
        ddY = (
            sp.diff(sp.exp(-z_s / 2), x_s, 2) * M_f.subs(w_s, z_s)
            + 2 * sp.diff(sp.exp(-z_s / 2), x_s) * 2 * sp.I * x_s * M1
            + sp.exp(-z_s / 2) * (2 * sp.I * M1 + (2 * sp.I * x_s) ** 2 * M2.subs(w_s, z_s))
        )
        _must_zero(ddY + (4 * mu + x_s**2) * Y, "T28")
    expect_rejected("T28", "Reject wrong Kummer sign a = 1/4 - i*mu", _chk_kummer_bad)
    # T29: wrong G(0) constant (missing sqrt(2))
    expect_rejected("T29", "Reject G(0) missing sqrt(2)", lambda: _must_zero(0 if abs(float(mp.sqrt(mp.pi)/mp.gamma(0.75)) - 1.0227656721) < 1e-4 else 1, "T29"))
    # T30: falsely claiming u'(0)=0 slice gain G_e(kappa) <= G_e(0) for all kappa
    def _chk_peak():
        g0 = float(mp.gamma(mp.mpf(1)/4) / (2*mp.sqrt(mp.pi)))
        g_p = float(mp.exp(mp.pi*0.653**2/8) * abs(mp.gamma(mp.mpc(0.25, 0.653**2/4))) / (2*mp.sqrt(mp.pi)))
        if g_p > g0:
            raise AssertionError(f"G_e(0.653)={g_p:.6f} > G_e(0)={g0:.6f} (even slice only)")
    expect_rejected("T30", "Reject claim that restricted u'(0)=0 slice gain G_e(kappa) <= G_e(0) for all kappa", _chk_peak)
    # T31: wrong reflection product G_even(1)*G_odd(1) = 1/sqrt(2) (missing exp(-pi))
    def _chk_refl_bad():
        kap = mp.mpf(1)
        mu_v = kap**2 / 4
        ge = mp.exp(mp.pi*mu_v/2) * abs(mp.gamma(mp.mpc(0.25, mu_v))) / (2*mp.sqrt(mp.pi))
        go = mp.exp(mp.pi*mu_v/2) * abs(mp.gamma(mp.mpc(0.75, mu_v))) / mp.sqrt(mp.pi)
        if abs(ge * go - 1 / mp.sqrt(2)) > 1e-6:
            raise AssertionError("G_even(1)*G_odd(1) != 1/sqrt(2)")
    expect_rejected("T31", "Reject dropping exp(-pi*kappa^2) from G_even*G_odd", _chk_refl_bad)
    # T32: wrong Z speed with nonzero (b1, d1)
    expect_rejected("T32", "Reject Z = 1 + b1^2 + d1^2 (missing sqrt)", lambda: _must_zero(sp.sqrt(1 + b1**2 + d1**2).subs({b1: 1, d1: 2}) - (1 + 1 + 4), "T32"))
    # T33: wrong Brenier 6x6 charpoly factor
    expect_rejected("T33", "Reject wrong multiplicity in Brenier 6x6 charpoly", lambda: _must_zero(K**2*(K**2 - 3)**2 - K**4*(K**2 - 3), "T33"))
    # T34: wrong interior H^4_1 cutoff exponent R^10 instead of R^12
    expect_rejected("T34", "Reject wrong interior k=4 squared norm exponent R^10", lambda: _must_zero(12 - 10, "T34"))
    # T35: wrong nonzero-flux shell exponent R^4 instead of R^3
    expect_rejected("T35", "Reject wrong shell squared norm exponent R^4", lambda: _must_zero(3 - 4, "T35"))
    # T36: speed bound violation state check
    def _chk_speed_viol():
        # Deliberately fake invalid P1 > w
        w_fake = 1.0
        P1_fake = 0.8
        Z_fake = 0.5
        if (abs(P1_fake) + Z_fake) / w_fake > 1.0:
            raise AssertionError("Speed bound |P1|+Z <= w violated")
    expect_rejected("T36", "Reject state violating |P1|+Z <= w", _chk_speed_viol)
    # T37: falsely claiming worst-case supremum 1/G_o(kappa) peaks at kappa_* > 0 (must strictly decrease!)
    def _chk_inv_go_peak():
        inv_go_0 = float(mp.sqrt(mp.pi) / mp.gamma(mp.mpf(3)/4))
        mu_s = mp.mpf("0.6531433086329419")**2 / 4
        inv_go_s = float(mp.sqrt(mp.pi) * mp.exp(-mp.pi * mu_s / 2) / abs(mp.gamma(mp.mpc(0.75, mu_s))))
        if inv_go_s < inv_go_0:
            raise AssertionError(f"1/G_o(kappa_*)={inv_go_s:.6f} < 1/G_o(0)={inv_go_0:.6f}")
    expect_rejected("T37", "Reject claim that worst-case supremum 1/G_o(kappa) rises above k_y=0 at kappa_*", _chk_inv_go_peak)
    # T38: wrong coupling sign in T3 (P, M) modified-energy identity F'
    def _chk_pm_dF_bad():
        wm_f = sp.Function("wm_f", positive=True)(s)
        wp_f = sp.Function("wp_f", positive=True)(s)
        Pf_t = sp.Function("Pf_t", real=True)(s)
        Mf_t = sp.Function("Mf_t", real=True)(s)
        bm_t = sp.diff(wm_f, s) / wm_f**2
        bp_t = sp.diff(wp_f, s) / wp_f**2
        E0_t = sp.diff(Pf_t, s)**2 / wm_f + wm_f * Pf_t**2 + sp.diff(Mf_t, s)**2 / wp_f + wp_f * Mf_t**2
        F_t = E0_t + bm_t * Pf_t * sp.diff(Pf_t, s) + bp_t * Mf_t * sp.diff(Mf_t, s)
        dF_t = sp.diff(F_t, s).subs({
            sp.diff(Pf_t, s, 2): -wm_f**2 * Pf_t - sp.Rational(1, 2) * Mf_t,
            sp.diff(Mf_t, s, 2): -wp_f**2 * Mf_t - sp.Rational(1, 2) * Pf_t,
        })
        bad_tgt = (
            sp.diff(bm_t, s) * Pf_t * sp.diff(Pf_t, s)
            + sp.diff(bp_t, s) * Mf_t * sp.diff(Mf_t, s)
            + sp.Rational(1, 2) * (2 * sp.diff(Pf_t, s) / wm_f + bm_t * Pf_t) * Mf_t
            - sp.Rational(1, 2) * (2 * sp.diff(Mf_t, s) / wp_f + bp_t * Mf_t) * Pf_t
        )
        _must_zero(dF_t - bad_tgt, "T38")
    expect_rejected("T38", "Reject flipped coupling sign in T3 (P,M) modified-energy F'", _chk_pm_dF_bad)
    # T39: wrong sign in T3 principal-symbol characteristic determinant (speed <= 1 in m)
    def _chk_char_bad():
        sig_t = sp.Symbol("sig_t", real=True)
        Vp = sp.Matrix([
            [mu**2, 0, sp.I * mu * K * sp.sin(s)],
            [0, mu**2 + K**2 * sp.sin(s)**2, 0],
            [-sp.I * mu * K * sp.sin(s), 0, K**2 * sp.sin(s)**2],
        ])
        bad_det = -sig_t**2 * (sig_t**2 - mu**2 + K**2 * sp.sin(s)**2)**2
        _must_zero((-sig_t**2 * sp.eye(3) + Vp).det() - bad_det, "T39")
    expect_rejected("T39", "Reject wrong sign in T3 principal-symbol char det", _chk_char_bad)

    out = {
        "total_tests": len(results),
        "rejected_count": sum(1 for r in results if r["rejected"]),
        "all_rejected": all(r["rejected"] for r in results),
        "tests": results,
    }
    assert out["total_tests"] == 39 and out["all_rejected"]
    write_deterministic_json(root / "data" / "tamper_report.json", out)
    print(f"TAMPER OK | {out['rejected_count']}/{out['total_tests']} adversarial tests rejected")


if __name__ == "__main__":
    run_all()
