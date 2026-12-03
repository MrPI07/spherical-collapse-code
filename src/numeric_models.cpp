// Modelos con ecuación de estado numérica: el sistema dinámico de cada modelo
// se integra una sola vez y w(lna), ∫w se interpolan con splines.
#include <array>
#include <cmath>

#include "cosmology.hpp"

namespace cosmo {

namespace {
inline double sq(double x) { return x * x; }
}  // namespace

// ============================================================================
// NumericDEModel
// ============================================================================
void NumericDEModel::build(double lna_max_target, double h_target) {
    // Malla uniforme con nodos exactos en lna_ini (i = 0) y en lna = 0 (i = k0).
    const long k0 = static_cast<long>(std::ceil(-lna_ini_ / h_target));
    const double h = -lna_ini_ / static_cast<double>(k0);
    const long n_max = k0 + static_cast<long>(std::floor(lna_max_target / h));

    // Estado extendido: las 5 variables del modelo + W(lna) = ∫_{lna_ini}^{lna} w.
    constexpr std::size_t dim = kDim + 1;
    num::OdeSolver solver(
        dim,
        [this](double, const double* y, double* dy) {
            rhs(y, dy);
            dy[kDim] = observables(y).w;
        },
        1e-11, 1e-30, 1e-4);

    std::array<double, dim> y{};
    initial_state(y.data());
    y[kDim] = 0.0;

    std::vector<double> w_tab{observables(y.data()).w}, W_tab{0.0};
    double t = lna_ini_;
    for (long i = 1; i <= n_max; ++i) {
        const double t_next = lna_ini_ + static_cast<double>(i) * h;
        try {
            solver.integrate(t, i == k0 ? 0.0 : t_next, y.data());
        } catch (const num::NumericError&) {
            if (i <= k0) throw;  // el modelo debe llegar al menos hasta hoy
            break;               // hacia el futuro: se recorta el dominio
        }
        const Observables o = observables(y.data());
        if (!std::isfinite(o.w) || !std::isfinite(y[kDim])) {
            if (i <= k0) throw num::NumericError(name() + ": w no finita antes de a = 1");
            break;
        }
        if (i == k0) p0_ = {o.m, o.r, o.de, 0.0, baryons_today(o), o.w};
        w_tab.push_back(o.w);
        W_tab.push_back(y[kDim]);
    }

    lna_max_ = lna_ini_ + static_cast<double>(w_tab.size() - 1) * h;
    const double W_today = W_tab[static_cast<std::size_t>(k0)];
    for (double& v : W_tab) v = W_today - v;  // ∫_{lna}^{0} w

    w_ = num::UniformSpline(lna_ini_, h, std::move(w_tab));
    w_int_ = num::UniformSpline(lna_ini_, h, std::move(W_tab));
}

// ============================================================================
// devgf: Dark Energy from Vector Gauge Fields
// y = (x, y, z, Ω_b, Ω_r)
// ============================================================================
DEVGFModel::DEVGFModel() : NumericDEModel(std::exp(18.84) - 1.0) { build(); }

void DEVGFModel::initial_state(double y[kDim]) const {
    y[0] = 1.0e-19;   // x
    y[1] = 6.14e-15;  // y
    y[2] = 1.52e-10;  // z
    y[3] = 0.7e-5;    // Ω_b
    y[4] = 0.99994;   // Ω_r
}

void DEVGFModel::rhs(const double z[kDim], double dz[kDim]) const {
    const double x2 = sq(z[0]), y2 = sq(z[1]), z2 = sq(z[2]);
    const double Om_m = (1.0 - z[4] - z[3] - x2 - y2) / (1.0 + 2.0 * n_);
    const double q = (1.0 + x2 - 3.0 * y2 * (1.0 + (4.0 / 3.0) * lambda_ * z2) +
                      4.0 * mu_ * Om_m * z2 - 2.0 * n_ * Om_m + z[4]) / 2.0;

    dz[0] = z[0] *
            (-n_ * (2.0 + q - 4.0 * mu_ * z2) * Om_m +
             2.0 * z[0] * z[2] * (-lambda_ * y2 + (1.0 + 2.0 * n_) * mu_ * Om_m) +
             x2 * (1.0 - q + 8.0 * n_ * (1.0 + q) * Om_m)) /
            (-n_ * Om_m + x2 * (-1.0 + 8.0 * n_ * Om_m));
    dz[1] = z[1] * (q + 1.0) - 2.0 * lambda_ * z[1] * z[2] * (z[0] - z[2]);
    dz[2] = z[0] - z[2];
    dz[3] = 2.0 * z[3] * (q - 0.5);   // bariones
    dz[4] = 2.0 * (q - 1.0) * z[4];  // radiación
}

NumericDEModel::Observables DEVGFModel::observables(const double z[kDim]) const {
    const double x2 = sq(z[0]), y2 = sq(z[1]), z2 = sq(z[2]);
    Observables o;
    o.m = (1.0 - z[4] - z[3] - x2 - y2) / (1.0 + 2.0 * n_) + z[3];
    o.r = z[4];
    o.de = x2 + y2;
    o.b = z[3];
    o.w = (1.0 / 3.0) * (x2 - 4.0 * lambda_ * y2 * z2 - 3.0 * y2) / (x2 + y2);
    return o;
}

// ============================================================================
// Non-Abelian (arXiv:2007.12964v2)
// y = (x, y, w, z, Ω_r)
// ============================================================================
NonAbelianModel::NonAbelianModel() : NumericDEModel(2.18e8) { build(); }

void NonAbelianModel::initial_state(double y[kDim]) const {
    y[0] = 3.0e-30;  // x
    y[1] = 0.001;    // y
    y[2] = 0.0;      // w
    y[3] = 1.1e5;    // z
    y[4] = 0.99998;  // Ω_r
}

void NonAbelianModel::rhs(const double z[kDim], double dz[kDim]) const {
    const double x2 = sq(z[0]), y2 = sq(z[1]), w2 = sq(z[2]);
    const double z3 = z[3] * z[3] * z[3], z4 = z3 * z[3];
    const double q = 0.5 * (1.0 + x2 * (1.0 - 12.0 * alpha_ * z4) + y2 - w2 + z[4]);

    dz[0] = z[0] * q -
            (2.0 * (y2 / z[3]) + 8.0 * alpha_ * x2 * z3 + z[0] * (1.0 - 12.0 * alpha_ * z4) +
             (w2 / z[3])) /
                (1.0 + 4.0 * alpha_ * z4);
    dz[1] = z[1] * (2.0 * (z[0] / z[3]) + q - 1.0);
    dz[2] = z[2] * ((z[0] / z[3]) + q);
    dz[3] = z[0] - z[3];
    dz[4] = 2.0 * z[4] * (q - 1.0);
}

NumericDEModel::Observables NonAbelianModel::observables(const double z[kDim]) const {
    const double x2 = sq(z[0]), y2 = sq(z[1]), w2 = sq(z[2]);
    const double z4 = sq(sq(z[3]));
    Observables o;
    o.de = x2 * (1.0 + 4.0 * alpha_ * z4) + y2 + w2;
    o.r = z[4];
    o.m = 1.0 - o.de - o.r;
    o.b = kBaryonFraction * o.m;
    o.w = (1.0 / 3.0) * (x2 * (1.0 - 12.0 * alpha_ * z4) + y2 - w2) / o.de;
    return o;
}

// ============================================================================
// 2-form (arXiv:1902.05846v1)
// y = (x1, x2, σ, Ω_A, Ω_r)
// ============================================================================
TwoFormModel::TwoFormModel() : NumericDEModel(8.3e7) { build(); }

void TwoFormModel::initial_state(double y[kDim]) const {
    y[0] = 1.0e-13;   // x1
    y[1] = 1.0e-14;   // x2
    y[2] = 0.0;       // σ
    y[3] = 1.0e-10;   // Ω_A (forma parte de la energía oscura)
    y[4] = 0.999961;  // Ω_r
}

void TwoFormModel::rhs(const double z[kDim], double dz[kDim]) const {
    const double s6 = std::sqrt(6.0);
    const double x1 = sq(z[0]), x2 = sq(z[1]), s2 = sq(z[2]);
    const double common = 3.0 * x1 - 3.0 * x2 + 3.0 * s2 - z[3] + z[4];

    dz[0] = 1.5 * z[0] * (x1 - x2 + s2 - 1.0 - z[3] / 3.0 + z[4] / 3.0) +
            (s6 / 2.0) * (lambda_ * x2 - mu_ * z[3]);
    dz[1] = 0.5 * z[1] * (common + 3.0 - s6 * lambda_ * z[0]);
    dz[2] = 0.5 * z[2] * (common - 3.0) - 2.0 * z[3];
    dz[3] = z[3] * (common + 4.0 * z[2] + 1.0 + s6 * mu_ * z[0]);
    dz[4] = z[4] * (common - 1.0);
}

NumericDEModel::Observables TwoFormModel::observables(const double z[kDim]) const {
    const double x1 = sq(z[0]), x2 = sq(z[1]), s2 = sq(z[2]);
    Observables o;
    o.m = 1.0 - x1 - x2 - s2 - z[3] - z[4];
    o.r = z[4];
    o.de = 1.0 - o.m - o.r;
    o.b = kBaryonFraction * o.m;
    o.w = (3.0 * (x1 - x2 + s2) - z[3]) / (3.0 * (x1 + x2 + s2 + z[3]));
    return o;
}

}  // namespace cosmo
