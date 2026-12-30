# PC-1618 — Analytic Proofs of Theorems 1–5

**Problem:** [PC-1618 · Open-neighborhood stability of finite-time blow-up in source-free Maxwell–Born–Infeld electrodynamics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1618) (`PC-001618`).

**Scope:** Strictly a **partial result**. The nonlinear open-neighborhood blow-up stability conjecture in constrained $H^4_1(\mathbb{R}^3)$ remains **open**.

**Prior work built on:** This paper builds directly on accepted Physics Commons submission [`#7788`](https://github.com/OpenRSI-Foundation/physics-commons/issues/7788) (Yixiong Chen, Dec 25, 2026; commit `6fff2930216e3608c03bcd91ca3df434e2bad76a`), adopting its $b=1$ normalization, Brenier-style $S^9$ symmetric hyperbolic variables $U = (\tilde\tau, v, \tilde B, \tilde D) = (1, D\times B, B, D)/w$, partial-Lagrangian coordinates $(t,m,y,z)$ with $\rho = w X_m$, $\beta_1 = B_1 - B_\perp\cdot\bar\partial_\perp X$, $\delta_1 = D_1 - D_\perp\cdot\bar\partial_\perp X$, linearly polarized colliding waves (eq. (3.10)), and Polarization I/II decoupled reductions (eqs. (7.1)–(7.2)), together with the generalized Tricomi ($m=2$) identification of Ruan, Witt, and Yin (`arXiv:1608.01826v1`, *Pacific J. Math.* 296 (2018), 181–226, eqs. (2.5) and (2.13)). We address **five concrete gaps** left open in `#7788`.

---

## Theorem 1 — Sharp Polarization II dichotomy: $K^{1/4}$ amplification in $\delta\beta_1$ / Eulerian $L^\infty_x$ vs. uniform-in-$K$ $L^2_{m,x}$ monotonicity of $\delta U_{\mathrm{II}}$, Eulerian $X_m$ Jacobian, and exact-sine Liouville–Green law

### Context and gap closed
In `#7788` Section 7.1 (`linearized_bound.md`), a $K^{1/4}$ lower bound was proved on one affine-angle plane background with simultaneous first contact on $|m|\le 1/2$ at $t^*=2$, using an equal-order unweighted $H^4_{m,y,z}$ norm on all 14 variables $V = (\delta U, \delta X, \delta\rho, \delta\beta_1, \delta\delta_1)$ including $\delta\beta_1$. `#7788` explicitly noted that it gave **no conclusion for $\delta U$ alone**, **no upper bound**, and did not compare mass-coordinate $H^s_{m,y,z}$ against physical Eulerian $L^2_x$ / $L^\infty_x$ norms or PC-1618's initial $H^4_1(\mathbb{R}^3)$ norm.

### Statement
Let $U_0$ be any smooth linearly polarized colliding-wave background (`#7788` eq. (3.10)) on $[0, t^*)$ with $\tilde\tau = X_m = \cos\Phi\cos\Psi \in (0, 1]$, $\tilde d_3 = \cos\Phi\sin\Psi$, and let $(\delta U_{\mathrm{II}}, \delta X=0, \delta\rho=0, \delta\beta_1=q e^{iKz}, \delta\delta_1=0)$ be a smooth constrained Polarization II perturbation (`#7788` eq. (D)):
$$\delta\tilde B_1 = \tilde\tau q, \qquad \delta v_2 = \tilde d_3 q, \qquad \delta\tilde B_3 = -\frac{q_m}{iK}, \qquad \delta\tilde D_2 = \frac{q_t}{iK}, \qquad (\bar\partial_t^2 - \bar\partial_m^2 + K^2\cos^2\Phi)\,q = 0.$$

1. **(Exact $\delta U_{\mathrm{II}}$ energy identity and monotonicity in both $L^2_m$ and Eulerian $L^2_x$).** For every $t \in [0, t^*)$ and every $K \ne 0$,
   $$\|\delta U_{\mathrm{II}}(t)\|_{L^2_m}^2 = K^{-2}\!\left(\|q_t(t)\|_2^2 + \|q_m(t)\|_2^2 + K^2\|\cos\Phi(t,\cdot)\,q(t)\|_2^2\right) =: K^{-2} E_q(t),$$
   and
   $$\frac{d}{dt}\|\delta U_{\mathrm{II}}(t)\|_{L^2_m}^2 = \int_{\mathbb{R}} \big(\partial_t\cos^2\Phi(t,m)\big)\,|q(t,m)|^2\,dm = -2\int_{\mathbb{R}} \cos\Phi\sin\Phi\,\Phi_t\,|q|^2\,dm.$$
   In particular, on any time interval and spatial support where $\Phi \in [0, \pi/2]$ and $\Phi_t \ge 0$, $\|\delta U_{\mathrm{II}}(t)\|_{L^2_m}$ is **monotonically non-increasing** all the way to $t^*$, with **zero $K^{1/4}$ growth**. Because the Eulerian Jacobian satisfies $dx_1 = X_m\,dm \le dm$ everywhere on $[0, t^*)$ and $X_m(0, m) \ge c_0 > 0$ uniformly at $t=0$, the same uniform-in-$K$ bound holds in physical Eulerian $L^2(\mathbb{R}^3_x)$:
   $$\|\delta U_{\mathrm{II}}(t)\|_{L^2(\mathbb{R}^3_x)} \le \|\delta U_{\mathrm{II}}(t)\|_{L^2_{m,y,z}} \le C\|\delta U_{\mathrm{II}}(0)\|_{L^2_{m,y,z}} \le C c_0^{-1/2}\|\delta U_{\mathrm{II}}(0)\|_{L^2(\mathbb{R}^3_x)}.$$
   On the flat interval-contact region $|m| + (2-t) \le 1/2$ of `#7788` Sec. 7.1, all $\partial_m^\ell(\cos^2\Phi) \equiv 0$, so every $\partial_m^j\partial_z^r \delta U_{\mathrm{II}}$ shares the same monotone $L^2_m$ decrease.

2. **(Initial $H^s_1(\mathbb{R}^3_x)$ equivalence, Eulerian $L^\infty_x$ gain, and exact $X_m$ Jacobian effect in $L^2_x$).** On the interval-contact background of `#7788` Sec. 7.1, take the exact compactly supported divergence-free curl-localized Eulerian initial datum $(\delta B^E(0), \delta D^E(0))$ of `#7788` eq. (G) (whose pulled-back solution on $|(y,z)| < 4-t$ equals eq. (D) with $\delta X = 0$, $\delta B^E_1 = \delta\beta_1 = q e^{iKz}$). Because $\mathrm{supp}(\delta B^E(0), \delta D^E(0))$ lies inside a fixed compact subset of $\mathbb{R}^3$ independent of $K$ where $X_m(0) \ge c_0 > 0$, the initial weighted Eulerian norm $H^s_1(\mathbb{R}^3_x)$ is uniformly equivalent to $H^s_{m,y,z}$ for every $s \in \{0,1,2,3,4\}$:
   $$\|(\delta B^E, \delta D^E)(0)\|_{H^s_1(\mathbb{R}^3_x)} \le C_s K^{s - 1/4}, \qquad \|\partial_z^s \delta\beta_1(2 - 1/K)\|_{L^2_{m,y,z}} \ge c_s K^s,$$
   giving $\ge (c_s/C_s) K^{1/4}$ amplification from the initial $H^s_1(\mathbb{R}^3_x)$ datum into $\delta\beta_1 = \delta B_1^E$ measured in $H^s_{m,y,z}$ — and **equivalently in Eulerian $L^\infty(\mathbb{R}^3_x)$** for the single-mode interior plateau ($|\delta B_1^E(2-1/K)| = |u(1/K)| \ge c$ vs. $O(K^{-1/4})$ initial amplitude). **Crucial Jacobian distinction:** in Eulerian $L^2(\mathbb{R}^3_x)$, the change of variable $dx_1 = X_m\,dm = \sin(1/K)\cos m\,dm \asymp K^{-1} dm$ multiplies $\|\partial_z^s \delta B_1^E(2-1/K)\|_{L^2_x}$ by $\sqrt{X_m} \asymp K^{-1/2}$, lowering it from $K^s$ to $K^{s - 1/2}$ (i.e., $K^{-1/4}$ *below* the initial $K^{s-1/4}$ norm!). Thus for pure $\partial_z^s\delta B_1^E$, the $K^{1/4}$ loss appears in $L^2_{m,y,z}$ and pointwise $L^\infty_x$, **not** in Eulerian $L^2(\mathbb{R}^3_x)$ for the flat-interval mode. Note that this is a *linearized* estimate strictly before $t^*=2$; it does not decide the nonlinear stability conjecture.

3. **(Exact-sine Liouville–Green asymptotic law).** For the exact-coefficient ODE $u''(s) + K^2\sin^2(s)\,u(s) = 0$ with $u(0)=1, u'(0)=0$, introducing the exact Langer/Liouville–Green phase variable $\zeta(s) = \int_0^s \sin\sigma\,d\sigma = 1 - \cos s$ gives the uniform asymptotic envelope (without replacing $\sin s$ by $s$):
   $$\frac{u(s)}{u_{\mathrm{env}}} \sim \frac{\sqrt{2}\,\Gamma(3/4)}{\sqrt{\pi\sin s}}\,K^{-1/4}\cos\!\big(K(1-\cos s) - \pi/8\big), \qquad C_{\mathrm{LG}}(s_0) := \frac{\sqrt{2}\,\Gamma(3/4)}{\sqrt{\pi\sin s_0}},$$
   with phase-peak sequence $K_n = (2\pi n + \pi/8)/(1 - \cos s_0)$ and matching upper bound $|u(s_0)| + K^{-1}|u'(s_0)| \le C K^{-1/4}$. Compared with the quadratic model $u'' + K^2 s^2 u = 0$ (whose prefactor is $1/(\sqrt{s_0}\,C_0)$ with $C_0 = \sqrt{\pi}/(\sqrt{2}\,\Gamma(3/4)) \approx 1.022766$, `#7788` eq. (7.5)), the exact-sine coefficient replaces $\sqrt{s_0}$ by $\sqrt{\sin s_0}$ (a $+0.1304\%$ shift at $s_0 = 1/8$) and $s_0^2/2$ by $1-\cos s_0$.

### Proof outline
Part (1) follows from $\tilde\tau^2 + \tilde d_3^2 = \cos^2\Phi$ and the divergence identity $\partial_t\big[(q_t^2 + q_m^2)/K^2 + \cos^2\Phi\,q^2\big] - \partial_m\big[2 q_t q_m/K^2\big] = \partial_t(\cos^2\Phi)\,q^2$, verified identically in SymPy (`scripts/prove_theorem_1.py`), together with $dx_1 = X_m\,dm \le dm$. Part (2) combines compact support and $X_m(0) \ge c_0 > 0$ at $t=0$ with the Eulerian identity $\delta B_1^E = \delta\beta_1 = q e^{iKz}$ (`#7788` `linearized_bound.md` Sec. 2 & 5), explicitly tracking the Jacobian $dx_1 = X_m\,dm = \sin(1/K)\cos m\,dm$ at $t_K = 2 - 1/K$ so that no spurious Eulerian $L^2_x$ growth is claimed for pure $\partial_z^s\delta B_1^E$. Note the sharp contrast at $s=1/K$: $\delta\tilde B_1 = \sin(1/K)\cos m\,q \sim K^{-1}$ and $\delta\tilde D_2 = -u'(1/K)/(iK) \sim K^{-2}$ remain uniformly controlled by $K^{-2}E_q(t)$. Part (3) matches the exact inner Bessel profile $u(s) \approx \Gamma(3/4)(K/4)^{1/4}\sqrt{s}\,J_{-1/4}(Ks^2/2)$ (Ruan–Witt–Yin `arXiv:1608.01826v1`, eq. (2.5), $m=2$) to the outer WKB solution $(\sin s)^{-1/2}\cos(K\zeta(s)-\pi/8)$ via Hankel's expansion (DLMF Sec. 10.17); certified 80-dps Arb constants and DOP853/C++17 convergence are stored in `data/results_t1.json` and `data/cpp_crosscheck.json`. $\square$

---

## Theorem 2 — Universal isolated non-degenerate contact $K^{1/4}$ theorem in $H^s_{m,y,z}$ (from initial $H^s_1(\mathbb{R}^3_x)$ data, $s \in \{0,1,2,3,4\}$)

### Context and gap closed
`#7788` Section 7.1 applies only to a special affine-angle background whose first contact at $t^*=2$ occupies an interval of mass labels ($|m|\le 1/2$). It explicitly leaves open whether the $K^{1/4}$ lower bound persists for **isolated point contacts** (such as smooth counterparts of `sym_pol` and `asym_pol`, including nonzero contact speed $v_1^* \ne 0$).

### Statement
Let $\theta_\pm \in C_c^\infty(\mathbb{R})$ (or $C^6_c(\mathbb{R})$) define a linearly polarized colliding-wave background (`#7788` eq. (3.10)) with a first contact at $(t^*, m^*)$ that is **isolated and non-degenerate**: $\Phi(t^*, m^*) = \pi/2$, $|\Psi(t^*, m^*)| < \pi/2$, $a := \Phi_t(t^*, m^*) > 0$, $\Phi_m(t^*, m^*) = 0$, and $b := -\Phi_{mm}(t^*, m^*) > 0$ (no assumption on $v_1^* = -\sin\Psi^*$). Then there exist constants $c_s, C_s > 0$ independent of $K$ and a family of nonzero smooth, compactly supported, divergence-free constrained perturbations on $\mathbb{R}^3$ (for all sufficiently large integers $K$) such that for every $s \in \{0,1,2,3,4\}$,
$$\|V(0)\|_{H^s_{m,y,z}(\mathbb{R}^3)} \le C_s K^{s - 3/8}, \qquad \|(\delta B^E, \delta D^E)(0)\|_{H^s_1(\mathbb{R}^3_x)} \le C_s K^{s - 3/8},$$
while strictly before contact at $t_K := t^* - 1/K$,
$$\|\partial_z^s \delta\beta_1(t_K)\|_{L^2_{m,y,z}(\mathbb{R}^3)} \ge c_s K^{s - 1/8}.$$
Consequently,
$$\frac{\|V(t_K)\|_{H^s_{m,y,z}(\mathbb{R}^3)}}{\|V(0)\|_{H^s_{m,y,z}(\mathbb{R}^3)}} \ge \frac{c_s}{C_s}\,K^{1/4}, \qquad \frac{\|\partial_z^s \delta\beta_1(t_K)\|_{L^2_{m,y,z}(\mathbb{R}^3)}}{\|(\delta B^E, \delta D^E)(0)\|_{H^s_1(\mathbb{R}^3_x)}} \ge \frac{c_s}{C_s}\,K^{1/4}.$$
**Eulerian $X_m$ Jacobian remark:** on the packet support $|m - m^*| \le K^{-1/4}$ at $t_K = t^* - 1/K$, $X_m(t_K, m) \asymp a/K + \frac{b}{2}(m-m^*)^2 \asymp K^{-1/2}$, so converting $\|\partial_z^s \delta B_1^E(t_K)\|_{L^2_x}$ via $dx_1 = X_m\,dm$ introduces a $\sqrt{X_m} \asymp K^{-1/4}$ factor, yielding $\|\partial_z^s \delta B_1^E(t_K)\|_{L^2_x} \asymp K^{s - 3/8}$ (no $K^{1/4}$ loss in pure $\partial_z^s\delta B_1^E$ measured in Eulerian $L^2_x$; conversely, $\partial_{x_1} = X_m^{-1}\partial_m$ picks up the background compression factor $w = X_m^{-1}$).

### Proof
Write $s := t^* - t \ge 0$ and $c(s, m) := \cos\Phi(t^* - s, m)$. Because $t^*$ is the first contact time, $c(s, m) \ge 0$ globally on $[0, t^*]\times\mathbb{R}$, with uniform bound $\|c_{mm}\|_{L^\infty} \le M$. By **Glaeser's inequality** (from $0 \le c(s, m+h) \le c(s,m) + h c_m(s,m) + \frac{M}{2}h^2$ minimized at $h = -c_m/M$),
$$c_m(s, m)^2 \le 2 M c(s, m) \qquad \forall (s, m) \in [0, t^*]\times\mathbb{R}.$$
Fix a nonzero bump $\lambda \in C_c^\infty((-1,1))$ and prescribe Polarization II scalar data at contact $s=0$:
$$q(0, m) = \lambda\!\big(K^{1/4}(m - m^*)\big), \qquad q_s(0, m) = 0.$$
Then $\|q(0)\|_{L^2_m} \asymp K^{-1/8}$ and $\|\partial_m^j q(0)\|_{L^2_m} \asymp K^{j/4 - 1/8}$. Define scaled derivatives $p_j := K^{-j}\partial_m^j q$ for $0 \le j \le 5$ (the fifth derivative accommodates $\delta\tilde B_3 = -q_m/(iK)$ in $H^4$). They solve
$$p_{j,ss} - p_{j,mm} + K^2 c^2 p_j = f_j := -\sum_{\ell=1}^j \binom{j}{\ell} K^{2-\ell}(\partial_m^\ell c^2)\,p_{j-\ell}.$$

Choose $s_0 > 0$ small enough (independent of $K$) that on the backward cone $\Omega := \{(s, m) : 0 \le s \le s_0,\, |m - m^*| \le K^{-1/4} + s\}$ we have $c_s(s, m) \ge a/2$ and $|c_s(s, m)| \le C_1$. By the fundamental theorem of calculus and $c(0, m) \ge 0$, we obtain $c(s, m) \ge \frac{a}{2} s$ everywhere on $\Omega$. Set $M_0 := \sqrt{8 C_1}/a$ and $s_1 := M_0 K^{-1/2} < s_0$.

**Step 1 (Inner zone $s \in [0, s_1]$).** On $\Omega \cap \{s \le s_1\}$, $c(s, m) = O(s + (m-m^*)^2) = O(K^{-1/2})$ and $|c_m| = O(K^{-1/4})$, so $K^2 c^2 \le C K$. For $E_{\mathrm{in}}(s) := \sum_{j=0}^5 (\|p_{j,s}\|_2^2 + \|p_{j,m}\|_2^2 + K\|p_j\|_2^2)$, every commutator term satisfies $\|f_j\|_2 \le C K^{-1/4} E_{\mathrm{in}}^{1/2}$ (largest at $\ell=1$: $K|2 c c_m|\|p_{j-1}\|_2 \le C K^{1/4} K^{-1/2} E_{\mathrm{in}}^{1/2}$), and $|K - K^2 c^2|\|p_j\|_2 \le C\sqrt{K}\,E_{\mathrm{in}}^{1/2}$. Hence $E_{\mathrm{in}}'(s) \le C\sqrt{K}\,E_{\mathrm{in}}(s)$. Integrating over $[0, s_1]$ of length $M_0 K^{-1/2}$ yields $E_{\mathrm{in}}(s_1) \le C E_{\mathrm{in}}(0) \le C K \cdot K^{-1/4} = C K^{3/4}$. The same inner estimate over $[0, 1/K]$ gives $\|q(1/K) - q(0)\|_2 \le C K^{-1/2}\|q(0)\|_2$, proving $\|q(1/K)\|_2 \ge c K^{-1/8}$ for large $K$.

**Step 2 (Exact 2D PDE weighted energy on $[s_1, s_0]$).** Let $\omega := K c(s, m) > 0$ on $\mathrm{supp}(q(s,\cdot)) \subset \Omega$ and define
$$E_0[p] := \int_{\mathbb{R}} \left(\frac{p_s^2 + p_m^2}{\omega} + \omega p^2\right)dm, \qquad F[p] := E_0[p] + \int_{\mathbb{R}} \frac{\omega_s}{\omega^2} p p_s\,dm.$$
On $\Omega \cap \{s \ge s_1\}$, $|\omega_s|/\omega^2 = c_s/(K c^2) \le 4 C_1/(a^2 M_0^2) = 1/2$, so $\frac{1}{2} E_0[p] \le F[p] \le \frac{3}{2} E_0[p]$. Direct differentiation and integration by parts in $m$ (verified identically with zero residual in SymPy, `scripts/prove_theorem_2.py`) gives
$$\frac{d}{ds}F[p] = \int_{\mathbb{R}} \left[-\frac{2\omega_s}{\omega^2} p_m^2 + \frac{2\omega_m}{\omega^2} p_s p_m + \left(\frac{\omega_s}{\omega^2}\right)_s p p_s - \left(\frac{\omega_s}{\omega^2}\right)_m p p_m + \left(\frac{2p_s}{\omega} + \frac{\omega_s}{\omega^2} p\right)f\right]dm.$$
Crucially, the first term is **strictly dissipative** ($\omega_s \ge K a/2 > 0$). By AM–GM, $\frac{2\omega_m}{\omega^2} p_s p_m \le \frac{\omega_s}{\omega^2} p_m^2 + \frac{\omega_m^2}{\omega_s\omega^2} p_s^2$, absorbing the $p_m^2$ part completely; by Glaeser's inequality, the remaining $p_s^2/\omega$ coefficient satisfies
$$\frac{\omega_m^2}{\omega_s\omega} = \frac{c_m^2}{c_s c} \le \frac{2 M c}{(a/2)c} = \frac{4 M}{a} = O(1).$$
For the remaining coefficient derivatives, using $c \ge a s/2$ and $|c_m| \le \sqrt{2Mc}$ gives:
- $\left|(\omega_s/\omega^2)_s\right| \le C/(K s^2) + C/(K s^3)$, whose integral over $[s_1, s_0]$ is $\le C/(M_0 K^{1/2}) + C/(2 M_0^2) = O(1)$;
- $\left|(\omega_s/\omega^2)_m\right| \le C/(K s^2) + C/(K s^{5/2})$, whose integral over $[s_1, s_0]$ is $\le C/(M_0 K^{1/2}) + 2C/(3 M_0^{3/2} K^{1/4}) = O(K^{-1/4})$.

For every commutator term $\ell \in \{1,\dots,5\}$ in $f_j$, the forcing contribution is bounded by $C\sqrt{F[p_j]}\,\|f_j/\sqrt{Kc}\|_2$, where:
- $\ell = 1$: $K|2 c c_m|/\sqrt{Kc} = 2|c_m|\sqrt{Kc} \le 2\|c_m\|_\infty\sqrt{Kc}$ ($O(1)$!);
- $\ell = 2$: $(2 c_m^2 + 2 c|c_{mm}|)/(Kc) \le 6M/K$ by Glaeser ($O(K^{-1})$!);
- $\ell = 3,4,5$: $O(K^{-7/4}), O(K^{-5/2}), O(K^{-7/2})$ respectively.

Setting $\mathcal{F}(s) := \sum_{j=0}^5 F[p_j](s)$, Grönwall's inequality over $[s_1, s_0]$ yields $\mathcal{F}(s_0) \le C \mathcal{F}(s_1) \le C K^{-1/2} E_{\mathrm{in}}(s_1) \le C K^{1/4}$.

**Step 3 (Regular zone $t \in [0, t^* - s_0]$ and 3D curl localization).** On $[0, t^* - s_0]$, $\cos^2\Phi(t,m) \ge c_{\min}^2 > 0$ globally by compactness and first-contact definition. At $s = s_0$, $\omega \asymp K$, so $\mathcal{E}(t^* - s_0) = \sum_{j=0}^5 K^{-2j-2} E_q[q_j](t^* - s_0) \asymp K^{-1} \sum_{j=0}^5 E_0[p_j](s_0) \le C K^{-3/4}$. Standard backwards energy estimates give $\mathcal{E}(0) \le C K^{-3/4}$. Applying the exact curl localization `#7788` eq. (G) preserves divergence-free constraints and compact support at $t=0$ (hence equivalence of $H^s_1(\mathbb{R}^3_x)$ and $H^s_{m,y,z}$) while keeping the central cylinder $|(y,z)| < 4 - t$ exact up to $t_K = t^* - 1/K$, yielding $\|V(0)\|_{H^s_{m,y,z}} \le C_s K^{s-3/8}$, $\|(\delta B^E,\delta D^E)(0)\|_{H^s_1(\mathbb{R}^3_x)} \le C_s K^{s-3/8}$, and $\|\partial_z^s \delta\beta_1(t_K)\|_{L^2_{m,y,z}} \ge c_s K^{s-1/8}$, ratio $\ge (c_s/C_s) K^{1/4}$. $\square$

*(Remark: No approximation of $\cos\Phi$ is used anywhere. Our $K^{1/4}$ backward wavepacket PDE tests in `data/results_t2.json` confirm the exact slope `1/4` across $C_c^\infty$ symmetric, $C_c^\infty$ asymmetric ($v_1^* \ne 0$), `sym_pol`, and `asym_pol` profiles, cross-checked against 4th-order finite-difference C++17.)*

---

## Theorem 3 — Exact orthogonal diagonalization of Polarization I on the interval-contact background, rigorous two-sided $\delta\rho$ $K^{1/4}$ law via $(P,M)$ modified energy, and high-$\mu$ null mode

### Context and gap closed
`#7788` proved a $K^{1/4}$ lower bound only in Polarization II ($\delta\beta_1$) and treated Polarization I (`#7788` eq. (7.2), containing $\delta X, \delta\bar\psi, \delta\rho$) strictly via finite-$K$ numerical runs (`dd1` Table 8.4), leaving its analytic structure and the cause of `dd1`'s large post-contact `U(2.40)` growth unexplained.

### Statement
On the interval-contact region $|m| + s \le 1/2$ ($s = 2 - t$, $\Phi = \pi/2 - s$, $\Psi = m$, $\tilde\tau = \sin s\cos m$, $\tilde d_3 = \sin s\sin m$) of `#7788` Sec. 7.1, apply the exact orthogonal rotation and scaling
$$A := \cos m\,\delta X - \sin m\,\delta\bar\psi, \qquad C := \sin m\,\delta X + \cos m\,\delta\bar\psi, \qquad R := \delta\rho / K.$$

1. **(Exact $m$-translation invariance).** The coupled 3-scalar Polarization I system (`#7788` eq. (7.2)) transforms identically into the **$m$-constant-coefficient** symmetric system
   $$\begin{aligned}
   A_{ss} - A_{mm} + A - 2 C_m + K\sin(s)\,R_m &= 0, \\
   C_{ss} - C_{mm} + (1 + K^2\sin^2 s)\,C + 2 A_m - 2 K\sin(s)\,R &= 0, \\
   R_{ss} + K^2\sin^2(s)\,R - K\sin(s)\,(A_m + 2 C) &= 0.
   \end{aligned}$$
   In Fourier space ($\partial_m = i\mu$), the potential matrix $V(s;\mu)$ is identically Hermitian, and the full $3\times 3$ principal-symbol characteristic determinant is $\det(-\sigma^2 I + V_{\mathrm{prin}}) = -\sigma^2(\sigma^2 - \mu^2 - K^2\sin^2 s)^2$ (both verified with zero residual in SymPy, `scripts/prove_theorem_3.py`), so propagation speed in $m$ is at most $1$.

2. **(Exact $\mu=0$ decoupling, $(P,M)$ diagonalization, resonant $\sin^2 s_0$ transfer, and rigorous two-sided $\delta\rho$ $K^{1/4}$ law on $[t_0, 2-1/K]$).** At $\mu = 0$, $A$ decouples as the free oscillator $A_{ss} + A = 0$, while $(C, R)$ forms a symmetric $2\times 2$ pair:
   $$C'' + (1 + K^2\sin^2 s) C - 2 K\sin(s)\,R = 0, \qquad R'' + K^2\sin^2(s)\,R - 2 K\sin(s)\,C = 0,$$
   with $\det V_0 = K^2\sin^2 s\,(K^2\sin^2 s - 3)$ (tachyonic window $0 < K\sin s < \sqrt{3}$). Setting $P = C+R$, $M = C-R$ **completely diagonalizes** both the principal term and the resonant $2K\sin s$ coupling:
   $$P'' + \omega_-^2(s)\,P = -\tfrac{1}{2}M, \qquad M'' + \omega_+^2(s)\,M = -\tfrac{1}{2}P, \qquad \omega_\pm^2(s) := K^2\sin^2 s \pm 2 K\sin s + \tfrac{1}{2}.$$
   For $A=0, \mu=0$, the exact normalized field norm satisfies
   $$\|\delta U_{\mathrm{I}}(s)\|^2 = (C')^2 + (R')^2 + (1 + K^2\sin^2 s) C^2 + K^2\sin^2(s)\,R^2 - 2 K\sin(s)\,CR,$$
   which rewrites identically as $\frac{1}{2}((P')^2+(M')^2) + \frac{1}{2}(u^2 - u + \frac{1}{2})P^2 + \frac{1}{2}(u^2 + u + \frac{1}{2})M^2 + \frac{1}{2}PM$ ($u := K\sin s$). Fix any $s_0 \in (0, 1/4]$ and let $t_0 := 2 - s_0$. Then there exist constants $0 < c \le C < \infty$ independent of $K$ such that for all $K \ge 256$,
   - **(Lower bound, starting with $R(0)=1, R'(0)=C(0)=C'(0)=0$):** $|r(1/K)|/\|\delta U_{\mathrm{I}}(s_0)\| \ge c K^{1/4}$ (where $r = \delta\rho = KR$), and asymptotically the resonant frequency splitting $\omega_+ - \omega_- = 2 + O(u^{-1})$ shifts the phases by $\phi_\pm(s_0) = K(1-\cos s_0) \pm s_0 - \pi/8 + O(K^{-1/2})$, transferring a fraction $\sin^2 s_0 + o(1)$ of the envelope energy into $C$ at $s_0$ (and $\cos^2 s_0 + o(1)$ into $R$).
   - **(Matching upper bound, all $\mu=0, A=0$ solutions):** $|r(1/K)| \le C K^{1/4}\|\delta U_{\mathrm{I}}(s_0)\|$.
   - **(Flat-interval PDE scope):** By finite speed $\le 1$ in $m$ from $\det(-\sigma^2 I + V_{\mathrm{prin}}) = -\sigma^2(\sigma^2 - \mu^2 - K^2\sin^2 s)^2$, multiplying by a fixed bump $\lambda(m)$ supported in $|m| < 1/2 - s_0$ gives compactly supported data at $t_0 = 2 - s_0$ agreeing identically with the $\mu=0, A=0$ solution on $|m|\le 1/8$ through $t_K = 2 - 1/K$, yielding $\|\delta\rho(2-1/K)\|_{L^2([-1/8,1/8])} \ge c' K^{1/4}\|\delta U_{\mathrm{I}}(t_0)\|_{L^2_m}$. *Scope boundary:* propagating this bound from $t_0 = 2 - s_0$ back to $t = 0$ (outside the flat interval, while enforcing the fixed-label-map condition $\delta X(0)=0$) is not claimed here.

   *Proof of (2).* Set $s_1 := 4/\sqrt{K} \le s_0$ (for $K\ge 256$).
   - **Step 1 (Inner zone $s \in [0, s_1]$).** Rescaling $x = \sqrt{K}\,s \in [0, 4]$ with $\tilde P(x) = P(x/\sqrt{K})$, $\tilde M(x) = M(x/\sqrt{K})$ gives (verified identically in SymPy)
     $$\tilde P'' + \alpha_-(x)\tilde P = -\tfrac{1}{2K}\tilde M, \qquad \tilde M'' + \alpha_+(x)\tilde M = -\tfrac{1}{2K}\tilde P, \qquad \alpha_\pm(x) := K\sin^2\!\left(\tfrac{x}{\sqrt{K}}\right) \pm 2\sin\!\left(\tfrac{x}{\sqrt{K}}\right) + \tfrac{1}{2K}.$$
     Using $0 \le x^2 - K\sin^2(x/\sqrt{K}) \le x^4/(3K) \le 1/3$ for $x\in[0,4], K\ge 256$, we have $|1 + x^2 - \alpha_\pm(x)| \le 4$. Thus the positive energy $H(x) := (\tilde P')^2 + (\tilde M')^2 + (1+x^2)(\tilde P^2+\tilde M^2)$ satisfies $H'(x) \le (5 + K^{-1})H(x) \le 6H(x)$ (since $2x\le 1+x^2$). For initial data $P(0)=1, M(0)=-1, P'(0)=M'(0)=0$ ($H(0)=2$), Grönwall gives $H(x) \le 2e^{6x}$ on $[0, 4]$: at $x = K^{-1/2}$ ($s=1/K$), $H(x)\le 3$ yields $|R(1/K) - 1| = \frac{1}{2}|(P(1/K)-P(0))-(M(1/K)-M(0))| \le \sqrt{3}K^{-1/2}$, so $R(1/K) \ge 1/2$ ($r(1/K)\ge K/2$); at $x=4$ ($s=s_1$), $\tilde\omega_\pm(4) := \omega_\pm(s_1)/\sqrt{K} \in [2, 5]$, so the adiabatic energy $E_0(s) := (P')^2/\omega_- + \omega_- P^2 + (M')^2/\omega_+ + \omega_+ M^2$ obeys $E_0(s_1) \le 5\sqrt{K}\,H(4) \le C_1\sqrt{K}$.
   - **Step 2 (Outer zone $s \in [s_1, s_0]$).** On $[s_1, s_0]$ with $s_0\le 1/4$ and $K\ge 256$, $\sin s \ge 0.98 s$, so $u := K\sin s \ge 3.92\sqrt{K} \ge 62$, ensuring $\omega_\pm(s) > 0$ with $0.97 u \le \omega_\pm \le 1.03 u$ and $|u\pm 1|\le 1.02 u$. Define $b_\pm := \omega_\pm'/\omega_\pm^2 = (u\pm 1)K\cos s/\omega_\pm^3$ and the modified energy $F := E_0 + b_- PP' + b_+ MM'$. SymPy verifies identically:
     $$F' = b_-'PP' + b_+'MM' - \tfrac{1}{2}\!\left(\tfrac{2P'}{\omega_-} + b_- P\right)M - \tfrac{1}{2}\!\left(\tfrac{2M'}{\omega_+} + b_+ M\right)P,$$
     $$b_\pm' = \frac{K^2\cos^2 s - (u\pm 1)u}{\omega_\pm^3} - \frac{3(u\pm 1)^2 K^2\cos^2 s}{\omega_\pm^5}.$$
     Since $|b_\pm| \le \frac{1.12 K}{u^2} \le \frac{1.12}{0.98^2\cdot 16} < 0.073 < \frac{1}{2}$, AM–GM gives $\frac{3}{4} E_0 \le F \le \frac{5}{4} E_0$. Bounding $|PP'| \le \frac{1}{2}(\omega_- P^2 + (P')^2/\omega_-)$ (likewise $MM'$) and the off-diagonal terms by $\frac{3}{4\sqrt{\omega_-\omega_+}} E_0$ yields
     $$|F'(s)| \le \frac{4}{3}\!\left(\tfrac{1}{2}\big(|b_-'(s)| + |b_+'(s)|\big) + \frac{3}{4\sqrt{\omega_-(s)\omega_+(s)}}\right)F(s).$$
     Moreover, $|b_\pm'| \le \frac{5K^2}{u^3} + \frac{2}{u} \le \frac{5.4}{Ks^3} + \frac{2.1}{Ks}$ gives $\int_{s_1}^{s_0}|b_\pm'(s)|\,ds \le \frac{2.7}{16} + \frac{2.1}{K}\ln(s_0\sqrt{K}/4) = O(1)$ uniformly in $K$, while the off-diagonal coupling integral satisfies $\int_{s_1}^{s_0}\frac{3\,ds}{4\sqrt{\omega_-\omega_+}} \le \frac{0.80}{K}\ln(s_0\sqrt{K}/4) = O((\ln K)/K) \to 0$. Thus Grönwall gives two-sided equivalence $C_F^{-1} F(s_1) \le F(s_0) \le C_F F(s_1)$ (in fact $F(s_0)/F(s_1) \to 1$ as $K\to\infty$).
   - **Step 3 (Combining inner & outer bounds, plus phase-shift energy share).** At $s_0$, the $(P,M)$ rewriting of $\|\delta U_{\mathrm{I}}(s_0)\|^2$ gives $\frac{1}{4} u_0 E_0(s_0) \le \|\delta U_{\mathrm{I}}(s_0)\|^2 \le u_0 E_0(s_0)$ ($u_0 = K\sin s_0 \ge 62$). Forward: $E_0(s_0) \le C_2\sqrt{K} \implies \|\delta U_{\mathrm{I}}(s_0)\| \le C_3 K^{3/4}$, so $|r(1/K)|/\|\delta U_{\mathrm{I}}(s_0)\| \ge (K/2)/(C_3 K^{3/4}) = c K^{1/4}$. Backward (for any $\mu=0, A=0$ solution with $\|\delta U_{\mathrm{I}}(s_0)\|=1$): $E_0(s_0) \le 4/u_0 \le C_4 K^{-1} \implies E_0(s_1) \le C_5 K^{-1} \implies H(4) \le \frac{17}{2\sqrt{K}}E_0(s_1) \le C_6 K^{-3/2} \implies H(x)\le e^{24} H(4)$ on $[0,4]$, giving $|r(1/K)| = K|R(1/K)| \le C_7 K^{1/4}$. Finally, since the off-diagonal coupling integral is $O((\ln K)/K)$ and $\int_0^{s_0}(\omega_+ - \omega_-)\,ds = 2s_0 + O(K^{-1/2})$, the two modes $P\approx A_0\cos\phi_-$ and $M\approx -A_0\cos\phi_+$ interfere in $C = (P+M)/2 \approx A_0\sin(\bar\phi)\sin s_0$ and $R = (P-M)/2 \approx A_0\cos(\bar\phi)\cos s_0$, placing a fraction $\sin^2 s_0 + o(1)$ of the envelope energy in $C$ at $s_0$. Quantitative verification up to $K=5120$ (including `PM_modified_energy_proof` for $K=512..4096$ and C++17 cross-check at $K=640, 1024$) is stored in `data/results_t3.json`.

3. **(High-$\mu$ null eigenvalue and optical degeneracy).** For $\mu = \alpha K$ ($\alpha \ne 0$), the leading $O(K^2)$ $(A,R)$ potential block $\begin{pmatrix}\alpha^2 & i\alpha\sin s \\ -i\alpha\sin s & \sin^2 s\end{pmatrix}$ has trace $\alpha^2 + \sin^2 s$ and **determinant identically zero**, with null eigenvector $(\sin s,\, i\alpha)^T$.

4. **(Post-contact diagnostic of `#7788` Table 8.4 `dd1` `U(2.40)`).** For `sym_pol` ($A_+ = A_- = 0.6\pi$, $s_0 = 1.8$, $R = 1.5$), $\Phi(t, 0)$ crosses $\pi/2$ **twice**: first at $t_1^* = 1.51615697$, reaching a maximum $\Phi(1.80, 0) = 0.6\pi$, and crossing back down at $t_2^* = 3.6 - t_1^* = 2.08384303$. Our independent 3-scalar eq. (7.2) solver reproduces `#7788`'s 14-variable `dd1` values at $t^*$ and $t=2.40$ (see `data/audit_report.json` `AUD-04`, `AUD-05`); as `#7788` notes, $t > t_1^*$ is a non-Eulerian mass-coordinate evolution and does not represent a classical Eulerian continuation. $\square$

---

## Theorem 4 — Full 3D $(k_y, K)$ cross-sector coupling and scalar Weber model-ODE analysis ($1/\mathcal{G}_o(\kappa)$ worst-case supremum vs. $u'(0)=0$-slice gain $\mathcal{G}_e(\kappa)$)

### Context and gap closed
`#7788` analyzed $k_y = 0$ analytically and treated $k_y \ne 0$ only via finite-$K$ `full3d` runs at fixed ratio $k_y = K/2$. Part (1) establishes the exact cross-sector coupling of the full 14-variable linearized MBI system when $k_y \ne 0$. Parts (2)–(4) analyze the **scalar transverse-momentum model ODE** $u'' + (k_y^2 + K^2 s^2) u = 0$ (and its exact-sine counterpart $u'' + (k_y^2 + K^2\sin^2 s)u = 0$) **only**, **without** deriving this scalar ODE from the coupled $k_y \ne 0$ MBI system and **without** drawing any conclusion about $K^{1/4}$ growth or uniform boundedness for the full coupled $k_y \ne 0$ linearized MBI PDE.

### Statement
1. **(Exact 3D cross-sector coupling of the linearized MBI system).** In the partial-Lagrangian $10\times 10$ symmetric block (`#7788` eqs. (5.5)–(5.6)) on any linearly polarized plane-wave background, partition the components into Polarization I $(\tilde\tau, v_1, v_3, \tilde B_2, \tilde D_1, \tilde D_3)$ and Polarization II $(v_2, \tilde B_1, \tilde B_3, \tilde D_2)$. SymPy verifies that both $\mathcal{A}^m$ and $\mathcal{A}^z$ are **strictly block-diagonal** between sectors I and II, whereas every nonzero cross-block entry of $\mathcal{A}^y$ is linear in $(\tilde\tau, \tilde b_2) = (\cos\Phi, \sin\Phi)\cos\Psi$ and hence factors out $\cos\Psi$ exactly. Thus the two polarizations **couple** whenever $k_y \ne 0$ and $\cos\Psi \ne 0$. The transverse optical speed satisfies $\sigma_\perp(k_y, K)^2 = k_y^2\cos^2\Psi + K^2\cos^2\Phi$.

2. **(Scalar model ODE only: exact Kummer–Weber parabolic-cylinder representation).** For the uncoupled **scalar model ODE** $u''(s) + (k_y^2 + K^2 s^2) u(s) = 0$ (not derived from the coupled $k_y\ne 0$ MBI system), setting $x := \sqrt{K}\,s$, $\kappa := k_y / \sqrt{K}$, and $\mu := \kappa^2/4$ yields $Y''(x) + (\kappa^2 + x^2) Y(x) = 0$. Its canonical even ($Y_e(0)=1, Y_e'(0)=0$) and odd ($Y_o(0)=0, Y_o'(0)=1$) solutions are identically
   $$Y_e(x) = e^{-ix^2/2}\,{}_1F_1\!\left(\tfrac{1}{4} + i\mu;\,\tfrac{1}{2};\,ix^2\right), \qquad Y_o(x) = x\,e^{-ix^2/2}\,{}_1F_1\!\left(\tfrac{3}{4} + i\mu;\,\tfrac{3}{2};\,ix^2\right)$$
   (verified with zero residual in SymPy against Kummer's differential equation; at $\mu = 0$, $Y_e$ recovers Ruan–Witt–Yin `arXiv:1608.01826v1` eq. (2.5) at $m=2$).

3. **(Scalar model ODE only: worst-case supremum $1/\mathcal{G}_o(\kappa)$ strictly decreases; $\mathcal{G}_e(\kappa)$ applies only to the $u'(0)=0$ slice).** Measuring the asymptotic adiabatic energy $E_{\mathrm{ad}}[Y] = \lim_{x\to\infty}\big[(Y')^2/\omega + \omega Y^2\big]$ ($\omega = \sqrt{\kappa^2 + x^2}$), Kummer's connection formula (DLMF Sec. 13.7) yields the exact closed-form gains of the basis solutions
   $$\mathcal{G}_e(\kappa) := \frac{1}{\sqrt{E_{\mathrm{ad}}[Y_e]}} = \frac{e^{\pi\kappa^2/8}\left|\Gamma\!\left(\frac{1}{4} + i\frac{\kappa^2}{4}\right)\right|}{2\sqrt{\pi}}, \qquad \mathcal{G}_o(\kappa) := \frac{1}{\sqrt{E_{\mathrm{ad}}[Y_o]}} = \frac{e^{\pi\kappa^2/8}\left|\Gamma\!\left(\frac{3}{4} + i\frac{\kappa^2}{4}\right)\right|}{\sqrt{\pi}},$$
   satisfying the exact Euler reflection identity (for all $\kappa \in \mathbb{R}$)
   $$\mathcal{G}_e(\kappa)\,\mathcal{G}_o(\kappa) = \frac{1}{\sqrt{1 + e^{-\pi\kappa^2}}}.$$
   - **Worst-case supremum over all solutions:** Since the Wronskian $W[Y, Y_o](x) = Y(x)Y_o'(x) - Y'(x)Y_o(x) \equiv Y(0)$ for every real solution $Y = a Y_e + b Y_o$, Cauchy–Schwarz in the asymptotic energy inner product gives
     $$\sup_{Y\not\equiv 0}\frac{|Y(0)|}{\sqrt{E_{\mathrm{ad}}[Y]}} = \sqrt{E_{\mathrm{ad}}[Y_o]} = \frac{1}{\mathcal{G}_o(\kappa)} = \mathcal{G}_e(\kappa)\sqrt{1 + e^{-\pi\kappa^2}} = \frac{\sqrt{\pi}\,e^{-\pi\kappa^2/8}}{\left|\Gamma\!\left(\frac{3}{4}+i\frac{\kappa^2}{4}\right)\right|}$$
     (attained by the solution phase-shifted by $\pi/2$ from $Y_o$ as $x\to\infty$, which has $Y'(0)\ne 0$). By the digamma series (DLMF 5.7.6) and reflection formula $\operatorname{Im}\psi(\frac{1}{2}+i\mu) = \frac{\pi}{2}\tanh(\pi\mu)$ (DLMF 5.5.4), for every $\mu > 0$,
     $$\operatorname{Im}\psi\!\left(\tfrac{3}{4}+i\mu\right) = \sum_{n=0}^{\infty}\frac{\mu}{(n+\frac{3}{4})^2+\mu^2} < \sum_{n=0}^{\infty}\frac{\mu}{(n+\frac{1}{2})^2+\mu^2} = \frac{\pi}{2}\tanh(\pi\mu) < \frac{\pi}{2},$$
     so $\frac{d}{d\mu}\ln(1/\mathcal{G}_o) = \operatorname{Im}\psi(\frac{3}{4}+i\mu) - \frac{\pi}{2} < -\frac{\pi}{e^{2\pi\mu}+1} < 0$. Hence **$1/\mathcal{G}_o(\kappa)$ decreases strictly monotonically** from $1/\mathcal{G}_o(0) = \sqrt{\pi}/\Gamma(3/4) = \sqrt{2}\,\mathcal{G}_e(0) \approx 1.446409$ toward $0$, so **$k_y \ne 0$ does not raise the worst-case peak of the Weber model above $k_y = 0$**.
   - **Restricted $u'(0)=0$ slice:** Only when restricted to data with $Y'(0) = 0$ at contact is the gain given by $\mathcal{G}_e(\kappa) = (1/\mathcal{G}_o(\kappa))(1 + e^{-\pi\kappa^2})^{-1/2}$. Because $\frac{d}{d\mu}\ln\mathcal{G}_e = \frac{\pi}{2} - \operatorname{Im}\psi(\frac{1}{4}+i\mu)$ vanishes at a unique critical point $\mu_*$ (with $\frac{d^2}{d\mu^2}\ln\mathcal{G}_e = -\operatorname{Re}\psi_1(\frac{1}{4}+i\mu_*) < 0$), the **restricted-slice** gain $\mathcal{G}_e(\kappa)$ peaks at $\kappa_* = 0.6531433086$ (`+8.0185%` above $\mathcal{G}_e(0) = \sqrt{\pi}/(\sqrt{2}\,\Gamma(3/4))$), solely because the slice-projection factor $(1 + e^{-\pi\kappa^2})^{-1/2}$ grows strictly from $1/\sqrt{2}$ to $1$.

4. **(Scalar model ODE only: large-$\kappa$ decay).** By Stirling's formula, as $\kappa \to \infty$, $\mathcal{G}_e(\kappa) \sim \kappa^{-1/2}$ and $\mathcal{G}_o(\kappa) \sim \kappa^{+1/2}$, so **both** the worst-case supremum $1/\mathcal{G}_o(\kappa)$ and the restricted-slice gain $\mathcal{G}_e(\kappa)$ decay like $\kappa^{-1/2}$ (in the scalar exact-sine model ODE $u''+(k_y^2+K^2\sin^2 s)u=0$, both cross over to $O_\alpha(1)$ for $|k_y| \ge \alpha K > 0$, matching $\sqrt{\omega_1/K}\,K^{1/4}/\mathcal{G}_o(\kappa)$ and $\sqrt{\omega_1/K}\,K^{1/4}\,\mathcal{G}_e(\kappa)$ respectively). These asymptotics are properties of the **scalar model ODE only**; no conclusion is drawn about $K^{1/4}$ growth, angular cone width, or uniform boundedness of the full coupled $k_y \ne 0$ linearized MBI PDE. $\square$

*(All numerical constants, 80-dps reflection and monotonicity checks, Gram-matrix Wronskian ODE comparisons, and C++17 checks are stored in `data/results_t4.json` and `data/cpp_crosscheck.json`.)*

---

## Theorem 5 — Generalized longitudinal-field plane blow-up ($B_1 = b_1, D_1 = d_1$), $b > 0$ homogeneity, and exact $H^4_1(\mathbb{R}^3)$ cutoff-radius scaling

### Statement
1. **(Exact $b > 0$ scaling and Brenier 6×6 + 2×2 decoupling with $(b_1, d_1) \ne (0,0)$).** For any $b > 0$, $\mathcal{H}_b(bB, bD) = b^2\mathcal{H}_1(B, D)$ and $(E_b, H_b)(bB, bD) = b(E_1, H_1)(B, D)$, scaling the $H^4_1$ norm linearly in $b$ with identical $T_{\max}$. For plane-symmetric fields with arbitrary constant longitudinal components $(B_1, D_1) \equiv (b_1, d_1)$ and $Z := \sqrt{1 + b_1^2 + d_1^2} \ge 1$ (Brenier 2004, eqs. (15)–(23)), SymPy verifies:
   - The exact sum-of-squares speed bound $w^2 - (\pm P_1 + Z)^2 = |u' \pm J v'|^2 \ge 0$, proving $|v_1| + Z/w \le 1$ globally in Eulerian coordinates even though the mass-coordinate speed is $Z > 1$.
   - Exact symmetry and characteristic polynomial $\lambda^2(\lambda^2 - Z^2)^2$ of the decoupled $6\times 6$ transverse block.
   - Exact Riemann-invariant family $f'(u) = \cos\theta_+(u)/(2Z)$, $u_+(u) = \sin\theta_+(u)/2$, $v_+ = 0$ (likewise $g', u_-, v_-$), obeying $X_m = \cos\Phi\cos\Psi/Z$, $v_1 = -\sin\Phi\sin\Psi$, $|v_1| + Z X_m \le 1$, and contact time $t^*(Z) = t^*(1)/Z$.
   - Exact rank-$\le 2$ transverse optical degeneracy via Lagrange's identity $\det Q_\perp = (B_2 D_3 - B_3 D_2)^2 = \tilde\tau^2 v_1^2 w^2 \to 0$ as $w \to \infty$.

2. **(Exact $H^4_1(\mathbb{R}^3)$ cutoff-radius scaling).** Let $(B_0, D_0) = (\nabla\times(\chi_R A_B), \nabla\times(\chi_R A_D))$ localize a compactly-in-$x_1$ supported plane-wave initial datum onto $|x| \le R$ (as in `#7788` eq. (3.10) / Kiessling 2019 Sec. III.B.2).
   - **Interior slab ($|x_\perp| \le R$):** For every derivative order $k \in \{0,1,2,3,4\}$, $\int_0^R (1 + r^2)^{1+k} 2\pi r\,dr = \frac{\pi}{k+2} R^{2k+4} + \text{l.o.t.}$, so the $k=4$ term dominates at $\frac{\pi}{6} R^{12}$ in $\|(B_0, D_0)\|_{H^4_1}^2$, i.e., **$\|(B_0, D_0)\|_{H^4_1} \sim c\,R^6$** for *any* nonzero plane wave.
   - **Far-field flux shell ($R \le |x| \le 2R$):** If the net transverse flux $Q_B = -\int_{\mathbb{R}} B_2\,dx_1$ (or $Q_D$) is nonzero, $A_B$ approaches a nonzero constant outside the slab and a smooth cutoff $\chi_R$ transitioning over width $R$ produces $\int_R^{2R} r^{2(1+k)} |\partial^{k+1}\chi_R|^2 4\pi r^2\,dr \propto R^3$ for **every** $k=0,\dots,4$ (so a subleading $O(R^{3/2})$ far-field shell contribution in norm). Taking zero-flux plane waves ($Q_B = Q_D = 0$, e.g., $B_2(x_1) = F'(x_1)$) eliminates this far-field constant-potential shell completely while leaving the interior $O(R^6)$ growth unchanged. $\square$

---

## What remains open for PC-1618

All five theorems leave the **core nonlinear question of PC-1618 strictly open**: whether any smooth finite-energy localized plane-wave blow-up datum admits an open neighborhood in constrained $H^4_1(\mathbb{R}^3)$ in which every datum has a finite maximal classical lifetime. In particular:
1. All $K^{1/4}$ lower bounds (Theorems 1–3) are **linearized** estimates before first contact (Theorem 3(2) specifically on $[t_0, 2-1/K]$ with $t_0 = 2 - s_0$ for the flat-interval $\mu=0$ mode, without lifting to $t=0$ under $\delta X(0)=0$); they do not rule out nonlinear blow-up (indeed, strong growth of physical fields $\delta B_1^E, \delta\rho$ is consistent with sensitivity near blow-up, while uniform boundedness of normalized $\delta U_{\mathrm{II}}$ highlights the geometric distinction between variables).
2. Theorem 4(2)–(4) analyzes only the uncoupled scalar model ODE $u'' + (k_y^2 + K^2 s^2)u = 0$ (and its exact-sine counterpart); behavior of the full coupled $k_y \ne 0$ linearized Maxwell–Born–Infeld PDE (where Part (1) proves $\mathcal{A}^y$ couples Polarizations I and II with $O(k_y\cos\Psi)$ cross-entries) remains open.
3. We do not derive the nonlinear hypotheses of `#7788` Theorem 4 (velocity, tangential-gradient, and graph/slope bounds) from a small $H^4_1(\mathbb{R}^3)$ ball around a reference datum.
4. Nonlinear constraint propagation in the 14-variable partial-Lagrangian system and behavior past first contact (in Eulerian coordinates) remain open.
