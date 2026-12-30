// Independent zero-dependency ISO C++17 cross-check for PC-1618 Theorems 1-5.
// Compiled strictly with: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o crosscheck crosscheck.cpp
// Verifies:
//   T1: exact-sine ODE u'' + K^2 sin^2(s) u = 0 via classical RK4 + Liouville-Green envelope
//       and monotonicity of E_U(s) = sin^2(s) u^2 + (u'/K)^2.
//   T2: 2D second-order finite-difference + RK4 backward wavepacket PDE on C^infty isolated contact.
//   T3: Polarization I (mu = 0) symmetric (C, R) coupled ODE + exact high-K amplification.
//   T4: Parabolic-cylinder ODE Y'' + (kappa^2 + x^2) Y = 0 verifying G(0), G(kappa_*), and G(2.0).
//   T5: Generalized (b1, d1) speed bound |P1| + Z <= w over 50,000 deterministic states + R^6 cutoff quad.

#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;

struct Vec2 {
    double u, v;
};

Vec2 rk4_sine_ode(double s0, double s1, Vec2 y, double K, int steps) {
    const double h = (s1 - s0) / static_cast<double>(steps);
    double s = s0;
    for (int i = 0; i < steps; ++i) {
        auto rhs = [K](double ss, Vec2 yy) -> Vec2 {
            const double sn = std::sin(ss);
            return {yy.v, -(K * sn) * (K * sn) * yy.u};
        };
        const Vec2 k1 = rhs(s, y);
        const Vec2 k2 = rhs(s + 0.5 * h, {y.u + 0.5 * h * k1.u, y.v + 0.5 * h * k1.v});
        const Vec2 k3 = rhs(s + 0.5 * h, {y.u + 0.5 * h * k2.u, y.v + 0.5 * h * k2.v});
        const Vec2 k4 = rhs(s + h, {y.u + h * k3.u, y.v + h * k3.v});
        y.u += (h / 6.0) * (k1.u + 2.0 * k2.u + 2.0 * k3.u + k4.u);
        y.v += (h / 6.0) * (k1.v + 2.0 * k2.v + 2.0 * k3.v + k4.v);
        s += h;
    }
    return y;
}

struct Vec4 {
    double c, cp, r, rp;
};

Vec4 rk4_polar1_mu0(double s0, double s1, Vec4 y, double K, int steps) {
    const double h = (s1 - s0) / static_cast<double>(steps);
    double s = s0;
    auto rhs = [K](double ss, Vec4 yy) -> Vec4 {
        const double sn = std::sin(ss);
        const double w2 = (K * sn) * (K * sn);
        const double ksn = 2.0 * K * sn;
        return {
            yy.cp,
            -(1.0 + w2) * yy.c + ksn * yy.r,
            yy.rp,
            -w2 * yy.r + ksn * yy.c,
        };
    };
    auto axpy = [](Vec4 a, double c, Vec4 b) -> Vec4 {
        return {a.c + c * b.c, a.cp + c * b.cp, a.r + c * b.r, a.rp + c * b.rp};
    };
    for (int i = 0; i < steps; ++i) {
        const Vec4 k1 = rhs(s, y);
        const Vec4 k2 = rhs(s + 0.5 * h, axpy(y, 0.5 * h, k1));
        const Vec4 k3 = rhs(s + 0.5 * h, axpy(y, 0.5 * h, k2));
        const Vec4 k4 = rhs(s + h, axpy(y, h, k3));
        y.c += (h / 6.0) * (k1.c + 2.0 * k2.c + 2.0 * k3.c + k4.c);
        y.cp += (h / 6.0) * (k1.cp + 2.0 * k2.cp + 2.0 * k3.cp + k4.cp);
        y.r += (h / 6.0) * (k1.r + 2.0 * k2.r + 2.0 * k3.r + k4.r);
        y.rp += (h / 6.0) * (k1.rp + 2.0 * k2.rp + 2.0 * k3.rp + k4.rp);
        s += h;
    }
    return y;
}

double parabolic_cyl_G(double kap, double x_max, int steps) {
    const double h = x_max / static_cast<double>(steps);
    double x = 0.0;
    Vec2 y{1.0, 0.0};
    auto rhs = [kap](double xx, Vec2 yy) -> Vec2 {
        return {yy.v, -(kap * kap + xx * xx) * yy.u};
    };
    for (int i = 0; i < steps; ++i) {
        const Vec2 k1 = rhs(x, y);
        const Vec2 k2 = rhs(x + 0.5 * h, {y.u + 0.5 * h * k1.u, y.v + 0.5 * h * k1.v});
        const Vec2 k3 = rhs(x + 0.5 * h, {y.u + 0.5 * h * k2.u, y.v + 0.5 * h * k2.v});
        const Vec2 k4 = rhs(x + h, {y.u + h * k3.u, y.v + h * k3.v});
        y.u += (h / 6.0) * (k1.u + 2.0 * k2.u + 2.0 * k3.u + k4.u);
        y.v += (h / 6.0) * (k1.v + 2.0 * k2.v + 2.0 * k3.v + k4.v);
        x += h;
    }
    const double w = std::sqrt(kap * kap + x_max * x_max);
    return 1.0 / std::sqrt(y.v * y.v / w + w * y.u * y.u);
}

double parabolic_cyl_inv_G_odd(double kap, double x_max, int steps) {
    const double h = x_max / static_cast<double>(steps);
    double x = 0.0;
    Vec2 y{0.0, 1.0};
    auto rhs = [kap](double xx, Vec2 yy) -> Vec2 {
        return {yy.v, -(kap * kap + xx * xx) * yy.u};
    };
    for (int i = 0; i < steps; ++i) {
        const Vec2 k1 = rhs(x, y);
        const Vec2 k2 = rhs(x + 0.5 * h, {y.u + 0.5 * h * k1.u, y.v + 0.5 * h * k1.v});
        const Vec2 k3 = rhs(x + 0.5 * h, {y.u + 0.5 * h * k2.u, y.v + 0.5 * h * k2.v});
        const Vec2 k4 = rhs(x + h, {y.u + h * k3.u, y.v + h * k3.v});
        y.u += (h / 6.0) * (k1.u + 2.0 * k2.u + 2.0 * k3.u + k4.u);
        y.v += (h / 6.0) * (k1.v + 2.0 * k2.v + 2.0 * k3.v + k4.v);
        x += h;
    }
    const double w = std::sqrt(kap * kap + x_max * x_max);
    return std::sqrt(y.v * y.v / w + w * y.u * y.u);
}

double cinf_bump(double r) {
    const double u = r / 1.5;
    if (std::abs(u) >= 1.0) return 0.0;
    return std::exp(1.0 - 1.0 / (1.0 - u * u));
}

double cos2_cinf_sym(double t, double m) {
    const double A = 0.6 * kPi;
    const double tp = A * cinf_bump(m + t - 1.8);
    const double tm = A * cinf_bump(m - t + 1.8);
    const double c = std::cos(0.5 * (tp + tm));
    return c * c;
}

double t2_fd_backward_gain(double K, double t_star, int N) {
    const double L = 8.0;
    const double dm = L / static_cast<double>(N);
    const double w_pkt = 0.25 * std::pow(K, -0.25);
    std::vector<double> q(static_cast<std::size_t>(N), 0.0);
    std::vector<double> qt(static_cast<std::size_t>(N), 0.0);
    for (int j = 0; j < N; ++j) {
        const double m = -0.5 * L + dm * static_cast<double>(j);
        const double z = m / w_pkt;
        q[static_cast<std::size_t>(j)] = std::exp(-z * z);
    }
    auto integrate = [&](double ta, double tb) {
        const double dt_t = std::min(0.25 * dm, 0.14 / K);
        const int ns = std::max(4, static_cast<int>(std::ceil(std::abs(tb - ta) / dt_t)));
        const double dt = (tb - ta) / static_cast<double>(ns);
        std::vector<double> k1q(static_cast<std::size_t>(N)), k1v(static_cast<std::size_t>(N));
        std::vector<double> k2q(static_cast<std::size_t>(N)), k2v(static_cast<std::size_t>(N));
        std::vector<double> k3q(static_cast<std::size_t>(N)), k3v(static_cast<std::size_t>(N));
        std::vector<double> k4q(static_cast<std::size_t>(N)), k4v(static_cast<std::size_t>(N));
        std::vector<double> tq(static_cast<std::size_t>(N)), tv(static_cast<std::size_t>(N));
        std::vector<double> c2(static_cast<std::size_t>(N));
        const double inv_dm2 = 1.0 / (dm * dm);
        auto rhs = [&](const std::vector<double>& qa, const std::vector<double>& va, double tt,
                       std::vector<double>& dq, std::vector<double>& dv) {
            for (int j = 0; j < N; ++j) {
                const double m = -0.5 * L + dm * static_cast<double>(j);
                c2[static_cast<std::size_t>(j)] = cos2_cinf_sym(tt, m);
            }
            for (int j = 0; j < N; ++j) {
                const int jp1 = (j + 1) % N;
                const int jm1 = (j + N - 1) % N;
                const int jp2 = (j + 2) % N;
                const int jm2 = (j + N - 2) % N;
                const double qmm = (-qa[static_cast<std::size_t>(jp2)] + 16.0 * qa[static_cast<std::size_t>(jp1)]
                                    - 30.0 * qa[static_cast<std::size_t>(j)] + 16.0 * qa[static_cast<std::size_t>(jm1)]
                                    - qa[static_cast<std::size_t>(jm2)]) * (inv_dm2 / 12.0);
                dq[static_cast<std::size_t>(j)] = va[static_cast<std::size_t>(j)];
                dv[static_cast<std::size_t>(j)] = qmm - (K * K) * c2[static_cast<std::size_t>(j)] * qa[static_cast<std::size_t>(j)];
            }
        };
        double tt = ta;
        for (int s = 0; s < ns; ++s) {
            rhs(q, qt, tt, k1q, k1v);
            for (int j = 0; j < N; ++j) {
                tq[static_cast<std::size_t>(j)] = q[static_cast<std::size_t>(j)] + 0.5 * dt * k1q[static_cast<std::size_t>(j)];
                tv[static_cast<std::size_t>(j)] = qt[static_cast<std::size_t>(j)] + 0.5 * dt * k1v[static_cast<std::size_t>(j)];
            }
            rhs(tq, tv, tt + 0.5 * dt, k2q, k2v);
            for (int j = 0; j < N; ++j) {
                tq[static_cast<std::size_t>(j)] = q[static_cast<std::size_t>(j)] + 0.5 * dt * k2q[static_cast<std::size_t>(j)];
                tv[static_cast<std::size_t>(j)] = qt[static_cast<std::size_t>(j)] + 0.5 * dt * k2v[static_cast<std::size_t>(j)];
            }
            rhs(tq, tv, tt + 0.5 * dt, k3q, k3v);
            for (int j = 0; j < N; ++j) {
                tq[static_cast<std::size_t>(j)] = q[static_cast<std::size_t>(j)] + dt * k3q[static_cast<std::size_t>(j)];
                tv[static_cast<std::size_t>(j)] = qt[static_cast<std::size_t>(j)] + dt * k3v[static_cast<std::size_t>(j)];
            }
            rhs(tq, tv, tt + dt, k4q, k4v);
            for (int j = 0; j < N; ++j) {
                const auto idx = static_cast<std::size_t>(j);
                q[idx] += (dt / 6.0) * (k1q[idx] + 2.0 * k2q[idx] + 2.0 * k3q[idx] + k4q[idx]);
                qt[idx] += (dt / 6.0) * (k1v[idx] + 2.0 * k2v[idx] + 2.0 * k3v[idx] + k4v[idx]);
            }
            tt += dt;
        }
    };
    const double t_K = t_star - 1.0 / K;
    integrate(t_star, t_K);
    double qK2 = 0.0;
    for (int j = 0; j < N; ++j) {
        const double v = q[static_cast<std::size_t>(j)];
        qK2 += v * v;
    }
    const double qK_L2 = std::sqrt(dm * qK2);
    integrate(t_K, 0.0);
    double U02 = 0.0;
    for (int j = 0; j < N; ++j) {
        const int jp = (j + 1) % N;
        const int jm = (j + N - 1) % N;
        const double qm = (q[static_cast<std::size_t>(jp)] - q[static_cast<std::size_t>(jm)]) / (2.0 * dm);
        const double m = -0.5 * L + dm * static_cast<double>(j);
        const double c2 = cos2_cinf_sym(0.0, m);
        const double qv = q[static_cast<std::size_t>(j)];
        const double vv = qt[static_cast<std::size_t>(j)];
        U02 += c2 * qv * qv + (qm * qm + vv * vv) / (K * K);
    }
    const double U0 = std::sqrt(dm * U02);
    return qK_L2 / U0;
}

}  // namespace

int main() {
    std::cout << std::setprecision(15);

    // T1: exact-sine LG asymptotic at s0=0.25, n=32
    const double s0 = 0.25;
    const double phi0 = 1.0 - std::cos(s0);
    const double K_lg = (2.0 * kPi * 32.0 + kPi / 8.0) / phi0;
    const Vec2 y_lg = rk4_sine_ode(0.0, s0, {1.0, 0.0}, K_lg, 60000);
    const double env_lg = std::pow(K_lg, 0.25) * std::hypot(y_lg.u, y_lg.v / (K_lg * std::sin(s0)));
    const double pred_lg = std::sqrt(2.0) * std::tgamma(0.75) / std::sqrt(kPi * std::sin(s0));

    // T1: monotonicity check E_U(t) at K=80
    Vec2 ym{1.0 / (80.0 * std::sin(0.5)), 0.0};
    double prev_EU = (std::sin(0.5) * ym.u) * (std::sin(0.5) * ym.u) + (ym.v / 80.0) * (ym.v / 80.0);
    double max_inc = -1.0;
    for (int i = 0; i < 200; ++i) {
        const double sa = 0.5 - 0.5 * static_cast<double>(i) / 200.0;
        const double sb = 0.5 - 0.5 * static_cast<double>(i + 1) / 200.0;
        ym = rk4_sine_ode(sa, sb, ym, 80.0, 200);
        const double cur_EU = (std::sin(sb) * ym.u) * (std::sin(sb) * ym.u) + (ym.v / 80.0) * (ym.v / 80.0);
        const double d = cur_EU - prev_EU;
        if (d > max_inc) max_inc = d;
        prev_EU = cur_EU;
    }

    // T2: exact-contact C^infty sym t* and FD backward wavepacket gain at K=40 (N=512)
    const double ratio_cinf = 5.0 / 6.0;
    const double u_cinf = std::sqrt(1.0 - 1.0 / (1.0 - std::log(ratio_cinf)));
    const double t_star_cinf = 1.8 - 1.5 * u_cinf;
    const double t2_gain_40 = t2_fd_backward_gain(40.0, t_star_cinf, 1024);

    // T3: Polarization I (mu = 0) at s0=0.25, K=640 (exact norm incl. -2 w0 C R) and K=1024 (P,M) frac_C
    const double K3 = 640.0;
    const Vec4 y3 = rk4_polar1_mu0(0.0, s0, {0.0, 0.0, 1.0, 0.0}, K3, 40000);
    const double w3 = K3 * std::sin(s0);
    const double eu3 = std::sqrt(y3.cp * y3.cp + y3.rp * y3.rp +
                                 (1.0 + w3 * w3) * y3.c * y3.c +
                                 w3 * w3 * y3.r * y3.r - 2.0 * w3 * y3.c * y3.r);
    const double t3_val = (K3 / eu3) / std::pow(K3, 0.25);

    const double K3_pm = 1024.0;
    const Vec4 y3_pm = rk4_polar1_mu0(0.0, s0, {0.0, 0.0, 1.0, 0.0}, K3_pm, 60000);
    const double w3_pm = K3_pm * std::sin(s0);
    const double ec_pm = y3_pm.cp * y3_pm.cp / w3_pm + w3_pm * y3_pm.c * y3_pm.c;
    const double er_pm = y3_pm.rp * y3_pm.rp / w3_pm + w3_pm * y3_pm.r * y3_pm.r;
    const double t3_fracC_1024 = ec_pm / (ec_pm + er_pm);

    // T4: Scalar Weber model ODE even slice G_e(kappa) and worst-case sup 1/G_o(kappa)
    const double g0_cpp = parabolic_cyl_G(0.0, 30.0, 120000);
    const double gstar_cpp = parabolic_cyl_G(0.653143308632941875, 30.0, 120000);
    const double g2_cpp = parabolic_cyl_G(2.0, 30.0, 120000);
    const double inv_go0_cpp = parabolic_cyl_inv_G_odd(0.0, 30.0, 120000);
    const double inv_gostar_cpp = parabolic_cyl_inv_G_odd(0.653143308632941875, 30.0, 120000);
    const double inv_go2_cpp = parabolic_cyl_inv_G_odd(2.0, 30.0, 120000);

    // T5: Generalized (b1, d1) speed bound MC (50,000 states, fixed seed)
    std::mt19937_64 rng(161805ULL);
    std::uniform_real_distribution<double> db1(-10.0, 10.0);
    std::uniform_real_distribution<double> dbp(-50.0, 50.0);
    double max_spd = 0.0;
    for (int i = 0; i < 50000; ++i) {
        const double b1 = db1(rng), d1 = db1(rng);
        const double B2 = dbp(rng), B3 = dbp(rng), D2 = dbp(rng), D3 = dbp(rng);
        const double Z = std::sqrt(1.0 + b1 * b1 + d1 * d1);
        const double P1 = D2 * B3 - D3 * B2;
        const double P2 = D3 * b1 - d1 * B3;
        const double P3 = d1 * B2 - D2 * b1;
        const double w = std::sqrt(Z * Z + B2 * B2 + B3 * B3 + D2 * D2 + D3 * D3 + P1 * P1 + P2 * P2 + P3 * P3);
        const double sp = (std::abs(P1) + Z) / w;
        if (sp > max_spd) max_spd = sp;
    }

    // T5: exact R^6 interior factor check at R=32 via composite midpoint rule
    const int nq = 2000;
    const double xmax = 6.0;
    const double dx = 2.0 * xmax / static_cast<double>(nq);
    double sum_I4 = 0.0;
    for (int i = 0; i < nq; ++i) {
        const double x = -xmax + (static_cast<double>(i) + 0.5) * dx;
        const double d4 = (16.0 * x * x * x * x - 48.0 * x * x + 12.0) * std::exp(-x * x);
        const double a = 1.0 + x * x;
        const double rad = (kPi / 6.0) * (std::pow(a + 1024.0, 6) - std::pow(a, 6));
        sum_I4 += dx * d4 * d4 * rad;
    }

    std::cout << "{\n"
              << "  \"T1_env_n32_s025\": " << env_lg << ",\n"
              << "  \"T1_pred_LG_s025\": " << pred_lg << ",\n"
              << "  \"T1_mono_max_inc_K80\": " << max_inc << ",\n"
              << "  \"T2_t_star_cinf_sym\": " << t_star_cinf << ",\n"
              << "  \"T2_fd_gain_K40\": " << t2_gain_40 << ",\n"
              << "  \"T3_polar1_mu0_K640\": " << t3_val << ",\n"
              << "  \"T3_fracC_K1024\": " << t3_fracC_1024 << ",\n"
              << "  \"T4_G_0\": " << g0_cpp << ",\n"
              << "  \"T4_G_star\": " << gstar_cpp << ",\n"
              << "  \"T4_G_2\": " << g2_cpp << ",\n"
              << "  \"T4_inv_Go_0\": " << inv_go0_cpp << ",\n"
              << "  \"T4_inv_Go_star\": " << inv_gostar_cpp << ",\n"
              << "  \"T4_inv_Go_2\": " << inv_go2_cpp << ",\n"
              << "  \"T5_max_speed_mc50k\": " << max_spd << ",\n"
              << "  \"T5_I4_norm_R32\": " << std::sqrt(sum_I4) << "\n"
              << "}\n";
    return 0;
}
