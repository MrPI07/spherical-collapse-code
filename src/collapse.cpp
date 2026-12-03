#include "collapse.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace scm {

namespace {
// Criterio de turnaround: d ln R / d ln a = 1 - δ'/(3(1+δ)) cambia de signo
// (R ∝ a (1+δ)^(-1/3) alcanza su máximo).
inline double turnaround_fn(const double* y) { return 1.0 - y[1] / (3.0 * (1.0 + y[0])); }

constexpr double kDeltaCEdS = 1.686470199841;  // δ_c en EdS, solo para la estimación inicial
}  // namespace

SphericalCollapse::SphericalCollapse(const cosmo::CosmologyModel& model, Config cfg)
    : model_(model), cfg_(cfg), lna_ini_(std::log(cfg.a_ini)) {}

double SphericalCollapse::initial_velocity(double delta_i) const {
    // Modo creciente en dominio de materia: δ ∝ a  =>  δ' = δ.
    // La versión anterior usaba δ'_i = δ_min/ln(a_ini), constante y negativa.
    return cfg_.legacy_ic ? 1e-7 / std::log(1e-7) : delta_i;
}

void SphericalCollapse::nonlinear_initial_state(double delta_i, double y[2]) const {
    if (cfg_.legacy_ic) {
        y[0] = delta_i;
        y[1] = initial_velocity(delta_i);
        return;
    }
    // Segundo orden (dominio de materia): δ = D + (17/21) D^2, con D ∝ a.
    constexpr double c2 = 17.0 / 21.0;
    y[0] = delta_i + c2 * delta_i * delta_i;
    y[1] = delta_i + 2.0 * c2 * delta_i * delta_i;
}

void SphericalCollapse::rhs_nonlinear(double lna, const double* y, double* dy) const {
    const cosmo::Background b = model_.at(lna);
    const double opd = 1.0 + y[0];
    dy[0] = y[1];
    dy[1] = -0.5 * (1.0 - 3.0 * b.w * b.Omega_de) * y[1] + (4.0 / 3.0) * y[1] * y[1] / opd +
            1.5 * opd * y[0] * b.Omega_m;
}

void SphericalCollapse::rhs_linear(double lna, const double* y, double* dy) const {
    const cosmo::Background b = model_.at(lna);
    dy[0] = y[1];
    dy[1] = -0.5 * (1.0 - 3.0 * b.w * b.Omega_de) * y[1] + 1.5 * y[0] * b.Omega_m;
}

double SphericalCollapse::linear_delta(double delta_i, double lna) const {
    if (lna < lna_ini_) throw std::domain_error("linear_delta: ln(a) anterior al inicio");
    num::OdeSolver s(
        2, [this](double t, const double* y, double* dy) { rhs_linear(t, y, dy); }, cfg_.rtol,
        cfg_.atol, 1e-3);
    double t = lna_ini_, y[2] = {delta_i, initial_velocity(delta_i)};
    s.integrate(t, lna, y);
    return y[0];
}

void SphericalCollapse::advance_nonlinear(double t0, const double y0[2], double t1,
                                          double y1[2]) const {
    num::OdeSolver s(
        2, [this](double t, const double* y, double* dy) { rhs_nonlinear(t, y, dy); },
        cfg_.rtol, cfg_.atol, std::max(1e-12, (t1 - t0) / 4));
    y1[0] = y0[0];
    y1[1] = y0[1];
    double t = t0;
    s.integrate(t, t1, y1);
}

SphericalCollapse::Track SphericalCollapse::evolve_nonlinear(double delta_i, double lna_cap,
                                                             bool want_turnaround) const {
    num::OdeSolver s(
        2, [this](double t, const double* y, double* dy) { rhs_nonlinear(t, y, dy); },
        cfg_.rtol, cfg_.atol, 1e-3);
    const double log_thr = std::log(cfg_.threshold);

    double t = lna_ini_, y[2];
    nonlinear_initial_state(delta_i, y);
    double turn_prev = turnaround_fn(y);
    Track tr;

    while (t < lna_cap) {
        const double t_prev = t;
        const double y_prev[2] = {y[0], y[1]};
        s.step(t, lna_cap, y);

        // Turnaround: se refina con Brent re-integrando dentro del último paso.
        if (want_turnaround && !tr.turnaround) {
            const double turn = turnaround_fn(y);
            if (turn_prev > 0.0 && turn <= 0.0) {
                double ym[2];
                auto f = [&](double tm) {
                    advance_nonlinear(t_prev, y_prev, tm, ym);
                    return turnaround_fn(ym);
                };
                tr.lna_ta = num::brent(f, t_prev, t, turn_prev, turn, 1e-13, 0.0);
                advance_nonlinear(t_prev, y_prev, tr.lna_ta, ym);
                tr.one_plus_delta_ta = 1.0 + ym[0];
                tr.turnaround = true;
            }
            turn_prev = turn;
        }

        // Colapso: instante exacto en que δ cruza el umbral.
        const double excess = std::log1p(y[0]) - log_thr;
        if (excess >= 0.0) {
            double ym[2];
            auto f = [&](double tm) {
                advance_nonlinear(t_prev, y_prev, tm, ym);
                return std::log1p(ym[0]) - log_thr;
            };
            const double t_thr = num::brent(f, t_prev, t, std::log1p(y_prev[0]) - log_thr, excess,
                                            1e-14, 0.0);
            tr.collapsed = true;
            tr.lna_c = t_thr;
            if (cfg_.singular_collapse) {
                // Cerca de la singularidad 1+δ ∝ (ln a_c - ln a)^-2, de modo que
                // ln a_c ≈ ln a + 2(1+δ)/δ'.
                advance_nonlinear(t_prev, y_prev, t_thr, ym);
                tr.lna_c = t_thr + 2.0 * (1.0 + ym[0]) / ym[1];
            }
            return tr;
        }
    }
    tr.log_growth_end = std::log1p(y[0]);
    return tr;
}

double SphericalCollapse::find_delta_i(double lna_c) const {
    const double lna_cap = std::min(lna_c + 0.7, model_.lna_max());
    if (!(lna_cap > lna_c))
        throw std::domain_error("find_delta_i: a_c fuera del dominio del modelo");
    const double log_thr = std::log(cfg_.threshold);

    // F(δ_i) = ln a_c(δ_i) - ln a_c, decreciente en δ_i. Si no colapsa antes de
    // lna_cap se devuelve un valor positivo que decrece suavemente con δ_i.
    auto F = [&](double di) {
        const Track tr = evolve_nonlinear(di, lna_cap, false);
        if (tr.collapsed) return tr.lna_c - lna_c;
        return (lna_cap - lna_c) + 0.1 * (log_thr - tr.log_growth_end) / log_thr;
    };

    // Estimación inicial con teoría lineal (δ_c ≈ valor de EdS).
    constexpr double ref = 1e-6;
    const double guess = kDeltaCEdS * ref / linear_delta(ref, lna_c);

    // Encerrar la raíz: a (F > 0) < b (F < 0).
    double a = guess, fa = F(a), b, fb;
    double factor = 1.01;
    if (fa > 0.0) {
        b = a * factor;
        fb = F(b);
        for (int k = 0; fb > 0.0; ++k) {
            if (k > 60) throw num::NumericError("find_delta_i: no se pudo encerrar la raíz");
            a = b;
            fa = fb;
            factor *= factor;
            b = a * factor;
            fb = F(b);
        }
    } else {
        b = a;
        fb = fa;
        a = b / factor;
        fa = F(a);
        for (int k = 0; fa < 0.0; ++k) {
            if (k > 60) throw num::NumericError("find_delta_i: no se pudo encerrar la raíz");
            b = a;
            fb = fa;
            factor *= factor;
            a = b / factor;
            fa = F(a);
        }
    }
    return num::brent(F, a, b, fa, fb, 0.0, 1e-13);
}

CollapseResult SphericalCollapse::collapse_at(double lna_c) const {
    CollapseResult r{};
    r.lna_c = lna_c;
    r.delta_i = find_delta_i(lna_c);

    const Track tr = evolve_nonlinear(r.delta_i, std::min(lna_c + 0.7, model_.lna_max()), true);
    if (!tr.collapsed || !tr.turnaround)
        throw num::NumericError("collapse_at: no se encontró colapso/turnaround");
    r.lna_ta = tr.lna_ta;
    r.one_plus_delta_ta = tr.one_plus_delta_ta;
    r.delta_c = linear_delta(r.delta_i, lna_c);

    // Virialización con energía oscura homogénea:
    //   n = -(1+3w) ρ_de / ρ_cluster(ta),  y_vir = (1 - n_c/2) / (2 + n_ta - 3 n_c/2)
    const cosmo::PresentData& p = model_.today();
    const cosmo::Background bc = model_.at(lna_c);
    const cosmo::Background bta = model_.at(r.lna_ta);
    const double rho_cluster_ta = r.one_plus_delta_ta * p.Om_m * std::exp(-3.0 * r.lna_ta);
    const double n_c = -(1.0 + 3.0 * bc.w) * p.Om_de * bc.g / rho_cluster_ta;
    const double n_ta = -(1.0 + 3.0 * bta.w) * p.Om_de * bta.g / rho_cluster_ta;
    r.y_vir = (1.0 - n_c / 2.0) / (2.0 + n_ta - 1.5 * n_c);
    r.Delta_vir = r.one_plus_delta_ta * std::exp(3.0 * (lna_c - r.lna_ta)) / std::pow(r.y_vir, 3);
    return r;
}

std::vector<SphericalCollapse::DeltaRow> SphericalCollapse::delta_history(
    double delta_i, const std::vector<double>& lna_grid) const {
    std::vector<DeltaRow> rows;
    rows.reserve(lna_grid.size());

    num::OdeSolver lin(
        2, [this](double t, const double* y, double* dy) { rhs_linear(t, y, dy); }, cfg_.rtol,
        cfg_.atol, 1e-3);
    num::OdeSolver nl(
        2, [this](double t, const double* y, double* dy) { rhs_nonlinear(t, y, dy); },
        cfg_.rtol, cfg_.atol, 1e-3);

    double tl = lna_ini_, yl[2] = {delta_i, initial_velocity(delta_i)};
    double tn = lna_ini_, yn[2];
    nonlinear_initial_state(delta_i, yn);
    const double stop = 1e4 * cfg_.threshold;  // más allá del colapso no se escribe

    for (double x : lna_grid) {
        if (x < lna_ini_) continue;
        try {
            while (tn < x) {
                nl.step(tn, x, yn);
                if (!(yn[0] < stop)) break;
            }
        } catch (const num::NumericError&) {
            break;  // singularidad alcanzada
        }
        if (!(yn[0] < stop)) break;
        lin.integrate(tl, x, yl);
        rows.push_back({x, yn[0], yl[0]});
    }
    return rows;
}

}  // namespace scm
