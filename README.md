# PC-1618 — Maxwell–Born–Infeld Blow-Up: Polarization II Dichotomy, Isolated-Contact $K^{1/4}$ Law, Polarization I $(P,M)$ Proof, Weber Model-ODE Gain $1/\mathcal{G}_o(\kappa)$, and Cutoff Scaling

**Verdict:** Strictly a **partial result** on OpenRSI Physics Commons problem [`PC-1618`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1618) (`PC-001618`). Whether any smooth finite-energy localized plane-wave blow-up datum admits an open neighborhood in constrained weighted Sobolev space $H^4_1(\mathbb{R}^3)$ in which every datum has finite maximal classical lifetime remains strictly **open**.

**Builds directly on:** Accepted community solution [`#7788`](https://github.com/OpenRSI-Foundation/physics-commons/issues/7788) (Yixiong Chen, Dec 25, 2026; accepted Dec 27, 2026; commit `6fff2930216e3608c03bcd91ca3df434e2bad76a`) and Ruan, Witt, and Yin (`arXiv:1608.01826v1`, *Pacific J. Math.* 296 (2018), 181–226, eqs. (2.5) and (2.13) with $m=2$).

## Summary of five theorems (`proof.md`)

1. **Theorem 1 — Polarization II dichotomy & exact-sine Liouville–Green law (`scripts/prove_theorem_1.py`, `data/results_t1.json`).**
   - Exact energy identity $\|\delta U_{\mathrm{II}}(t)\|_{L^2_m}^2 = K^{-2} E_q(t)$ with $\frac{d}{dt}\|\delta U_{\mathrm{II}}(t)\|_{L^2_m}^2 = \int (\partial_t\cos^2\Phi)\,|q|^2\,dm \le 0$ wherever $\Phi\in[0,\pi/2]$ and $\Phi_t \ge 0$ (`max_step_inc = -2.36e-11` at $K=320$). Because $dx_1 = X_m\,dm \le dm$ everywhere and $X_m(0)\ge c_0>0$, normalized $\delta U_{\mathrm{II}}$ stays **uniformly bounded in both $L^2_m$ and Eulerian $L^2_x$** (with flat-interval/edge-spanning $H^4_m$ ratios `1.0000–1.1014` up to $t=2-1/K$).
   - Sharp contrast with $\delta\beta_1 = \delta B_1^E = q e^{iKz}$: from initial $H^s_1(\mathbb{R}^3_x)$ data ($\le C_s K^{s-1/4}$), $\partial_z^s\delta\beta_1(2-1/K)$ grows by $\ge c_s K^{1/4}$ in $L^2_{m,y,z}$ and Eulerian $L^\infty_x$, while the Jacobian $\sqrt{X_m}\asymp K^{-1/2}$ drops pure $\partial_z^s\delta B_1^E(2-1/K)$ in Eulerian $L^2_x$ to $K^{s-1/2}$.
   - Exact-sine Liouville–Green constant $C_{\mathrm{LG}}(s_0) = \sqrt{2}\,\Gamma(3/4)/\sqrt{\pi\sin s_0}$ (`2.76907445` at $s_0=1/8$, `1.96571492` at $s_0=0.25$, `1.41209292` at $s_0=0.5$; relative error `-1.95e-6` at $s_0=0.25, K=25883$), and exact dual operator constant $\sqrt{2}C_0/\sqrt{\sin 0.25} = 2.907956$ (`2.906695` at $K=2560$).

2. **Theorem 2 — Universal isolated non-degenerate contact $K^{1/4}$ theorem (`scripts/prove_theorem_2.py`, `data/results_t2.json`).**
   - Extends `#7788` Sec. 7.1 from the artificial flat interval contact ($|m|\le 1/2$) to **any** $C^6_c$ linearly polarized background with an isolated non-degenerate first contact ($\Phi^*=\pi/2, |\Psi^*|<\pi/2, \Phi_t^*=a>0, \Phi_m^*=0, \Phi_{mm}^*=-b<0$, independent of $v_1^*=-\sin\Psi^*$).
   - Uses Glaeser's inequality ($c_m^2 \le 2Mc$, max ratio `0.3379`) and an exact 2D weighted-energy functional (8/8 SymPy residuals `"0"`) to prove $\|V(0)\|_{H^s_{m,y,z}}, \|(\delta B^E,\delta D^E)(0)\|_{H^s_1(\mathbb{R}^3_x)} \le C_s K^{s-3/8}$ and $\|\partial_z^s\delta\beta_1(t^*-1/K)\|_{L^2_{m,y,z}} \ge c_s K^{s-1/8}$ (ratio $\ge c' K^{1/4}$, with $\sqrt{X_m}\asymp K^{-1/4}$ Jacobian explicitly noted in $L^2_x$).
   - Verified on `cinf_sym`, `cinf_asym` ($v_1^*=0.5110$), `sym_pol`, and `asym_pol` up to $K=320$ (`K=160` $N=1024$ vs $N=2048$: `3.27927736` vs `3.27927736`, diff `4.44e-16`), and cross-checked against 4th-order FD ISO C++17 (`6.38e-4` at $K=40$).

3. **Theorem 3 — Exact Polarization I diagonalization & rigorous two-sided $\delta\rho$ $K^{1/4}$ proof on $[t_0, 2-1/K]$ (`scripts/prove_theorem_3.py`, `data/results_t3.json`).**
   - Orthogonal rotation $A = \cos m\,\delta X - \sin m\,\delta\bar\psi$, $C = \sin m\,\delta X + \cos m\,\delta\bar\psi$, $R = \delta\rho/K$ converts `#7788` eq. (7.2) on the interval-contact background into an exact $m$-translation-invariant Hermitian system with principal char det $-\sigma^2(\sigma^2 - \mu^2 - K^2\sin^2 s)^2$ (speed $\le 1$ in $m$; 20/20 SymPy residuals `"0"`).
   - At $\mu=0$, $A_{ss}+A=0$ decouples while $P=C+R, M=C-R$ diagonalizes the resonant $2K\sin s$ coupling into $P''+\omega_-^2 P = -\frac12 M$, $M''+\omega_+^2 M = -\frac12 P$ ($\omega_\pm^2 = K^2\sin^2 s \pm 2K\sin s + \frac12$). An inner rescaling ($s\in[0, 4/\sqrt{K}]$) plus outer modified-energy Grönwall estimate ($F = E_0 + b_-PP' + b_+MM'$, $s\in[4/\sqrt{K}, s_0]$) proves the two-sided $K^{1/4}$ law $cK^{1/4}\le |r(1/K)|/\|\delta U_{\mathrm{I}}(s_0)\|\le CK^{1/4}$ (and flat-interval PDE cone bound on $[2-s_0, 2-1/K]$; lifting to $t=0$ with $\delta X(0)=0$ is explicitly outside Theorem 3(2)'s claim). Phase splitting $\Delta\phi = 2s_0 + O(K^{-1/2})$ transfers a fraction $\sin^2 s_0 + o(1)$ of envelope energy into $C$ at $s_0$.
   - At $\mu=\alpha K$, the $(A,R)$ principal block has determinant identically zero (null eigenvector $(\sin s, i\alpha)^T$).
   - Independent 3-scalar eq. (7.2) replay reproduces `#7788` Table 8.4 `dd1` to 4 decimals (`K=10`: `R*=0.7031, U*=0.9421, U(2.40)=4.2455`; `K=20`: `1.2102, 0.8180, 11.9233`; `K=40`: `1.8678, 0.6168, 37.4238`), noting `sym_pol` crosses $\Phi=\pi/2$ twice ($t_1^*=1.5162$, $t_2^*=2.0838$).

4. **Theorem 4 — Full 3D $(k_y, K)$ coupling & scalar Weber model-ODE gain $1/\mathcal{G}_o(\kappa)$ (`scripts/prove_theorem_4.py`, `data/results_t4.json`).**
   - $\mathcal{A}^m, \mathcal{A}^z$ are strictly block-diagonal between Polarization I and II; every nonzero cross entry of $\mathcal{A}^y$ factors out $\cos\Psi$ exactly (11/11 SymPy residuals `"0"`), so the two polarizations couple when $k_y\ne 0$.
   - **Scalar model ODE only** ($u''+(k_y^2+K^2 s^2)u=0$, no conclusion about $K^{1/4}$ growth or boundedness for the coupled $k_y\ne 0$ linearized MBI PDE): closed-form basis gains $\mathcal{G}_e(\kappa) = e^{\pi\kappa^2/8}|\Gamma(\frac14+i\frac{\kappa^2}{4})|/(2\sqrt{\pi})$ and $\mathcal{G}_o(\kappa) = e^{\pi\kappa^2/8}|\Gamma(\frac34+i\frac{\kappa^2}{4})|/\sqrt{\pi}$ obey $\mathcal{G}_e\mathcal{G}_o = (1+e^{-\pi\kappa^2})^{-1/2}$ to `< 8e-81` (80-dps Arb/mpmath).
   - Over **all** solutions of the Weber model, the worst-case supremum $\sup_{Y\not\equiv 0}|Y(0)|/\sqrt{E_{\mathrm{ad}}[Y]} = 1/\mathcal{G}_o(\kappa)$ **decreases strictly monotonically** from $1/\mathcal{G}_o(0) = \sqrt{\pi}/\Gamma(3/4) \approx 1.446409$ (proved via $\operatorname{Im}\psi(\frac34+i\mu) < \frac{\pi}{2}\tanh(\pi\mu) < \frac{\pi}{2}$), so $k_y\ne 0$ does **not** raise the worst-case peak above $k_y=0$. Only the restricted $u'(0)=0$ slice gain $\mathcal{G}_e(\kappa) = (1/\mathcal{G}_o(\kappa))(1+e^{-\pi\kappa^2})^{-1/2}$ peaks at $\kappa_*=0.6531433086$ (`+8.0185%` above $\mathcal{G}_e(0)=1.0227656721$). As $\kappa\to\infty$, $\mathcal{G}_e\sim\kappa^{-1/2}$ and $\mathcal{G}_o\sim\kappa^{+1/2}$, so both $1/\mathcal{G}_o$ and $\mathcal{G}_e$ decay like $\kappa^{-1/2}$ (scalar model ODE only).

5. **Theorem 5 — Generalized longitudinal fields $(b_1, d_1)\ne(0,0)$ & exact $H^4_1$ cutoff scaling (`scripts/prove_theorem_5.py`, `data/results_t5.json`).**
   - Exact $b>0$ homogeneity, SOS speed bound $|P_1|+Z \le w$ (50,000-state MC max `0.99999989`, exact saturation `1.0`), Brenier $6\times 6$ charpoly $\lambda^2(\lambda^2-Z^2)^2$ (11/11 SymPy residuals `"0"`), admissible Riemann-invariant blow-up at $Z=1.5$ ($t^* = 1.01077131$), and exact rank-$\le 2$ transverse optical degeneracy $\det Q_\perp = (B_2D_3 - B_3D_2)^2$.
   - Exact $H^4_1(\mathbb{R}^3)$ cutoff scaling: interior slab dominates at $\|(B_0,D_0)\|_{H^4_1} \sim c R^6$ ($k=4$ doubling ratio `63.1412` $\to 64$), while nonzero transverse flux adds an $O(R^{3/2})$ far-field shell (`2.8267` $\to 2\sqrt{2}=2.8284$), eliminated by zero-flux plane waves ($Q_B=Q_D=0$).

## Dynamic audit & cross-check
- `scripts/audit_literature.py` (`data/audit_report.json`): `13` `checked_by_calculation` (**`4` programmatically flagged**: `AUD-03`, `AUD-07`, `AUD-08`, `AUD-09`; zero hardcoded booleans), `11` `manual_reading_only` entries spanning `11` visually inspected primary PDFs (cached outside repo; zero PDFs/`.tex` redistributed).
- `cpp/crosscheck.cpp` (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`, zero warnings): `T1=1.54e-11`, `T1_LG=1.13e-15`, `T2_t*=1.10e-15`, `T2_FD=6.38e-4`, `T3_640=4.88e-11`, `T3_fC=7.38e-12`, `T4_G0=1.83e-4`, `T4_G*=3.28e-5`, `T4_G2=2.71e-4`, `T4_1/Go0=2.09e-4`, `T4_1/Go*=2.04e-4`, `T4_1/Go2=2.71e-4`, `T5_I4=2.13e-15`.

## Reproduction

```bash
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash verify.sh
```

Python optimization flags (`-O`, `-OO`, `PYTHONOPTIMIZE=1`) are refused with exit code `2`.

## Files
- `proof.md`: complete analytic proofs of Theorems 1–5 and explicit open scope.
- `scripts/prove_theorem_{1..5}.py`, `scripts/audit_literature.py`, `scripts/compare_cpp.py`, `scripts/tamper_tests.py`, `scripts/build_manifest.py`, `scripts/validate_issue_md.py`, `scripts/_guard.py`.
- `cpp/crosscheck.cpp`: zero-dependency ISO C++17 cross-check.
- `data/*.json`: deterministic computed outputs (`results_t1..t5.json`, `audit_report.json`, `cpp_crosscheck.json`, `tamper_report.json`).
- `manifest.json`: SHA-256 manifest; `verify.sh`: full self-verification gate (`64` SymPy check entries across `T1–T5`, zero nonzero residuals; `39/39` adversarial tamper tests rejected).
- `log.md`, `trace/events.jsonl`: chronological research/bug-catch log and redacted `pc-trace/1` provenance log.
