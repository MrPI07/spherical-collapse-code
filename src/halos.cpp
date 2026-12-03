#include "halos.hpp"

#include <cmath>

namespace halos {

namespace {
constexpr double kPi = 3.14159265358979323846;
}  // namespace

HaloStats::HaloStats(const cosmo::CosmologyModel& model, double delta_c0, Config cfg)
    : model_(model), cfg_(cfg) {
    const cosmo::PresentData& p = model_.today();
    rho_m0_ = p.Om_m * cfg_.rho_crit_h2;                              // ρ_m0 [h^2 M_sol Mpc^-3]
    Gamma_ = p.Om_m * cfg_.h * std::exp(-p.Om_b - p.Om_b / p.Om_m);  // parámetro de forma
    M8_ = 6e14 * p.Om_m;                                             // masa en 8 h^-1 Mpc
    sigma8_ = (delta_c0 / cfg_.delta_c_ref) * cfg_.sigma8_ref;
}

double HaloStats::gamma(double M) const {
    return (0.3 * Gamma_ + 0.2) * (2.92 + std::log10(M / M8_) / 3.0);
}

double HaloStats::dlnsigma_dlnM(double M) const {
    // ln σ = ln σ8 - (γ/3) ln(M/M8),  dγ/dlnM = (0.3Γ+0.2)/(3 ln 10)
    //  =>  |dlnσ/dlnM| = (1/3)[γ + (0.3Γ+0.2) log10(M/M8)/3]
    return (gamma(M) + (0.3 * Gamma_ + 0.2) * std::log10(M / M8_) / 3.0) / 3.0;
}

double HaloStats::sigma(double M, double D) const {
    return sigma8_ * std::pow(M / M8_, -gamma(M) / 3.0) * D;
}

double HaloStats::dndM(double M, double delta_c, double D) const {
    const double nu = delta_c / sigma(M, D);
    return std::sqrt(2.0 / kPi) * (rho_m0_ / (M * M)) * nu * dlnsigma_dlnM(M) *
           std::exp(-0.5 * nu * nu);
}

double HaloStats::count(double M1, double M2, double delta_c, double D) const {
    // Integración en ln M: ∫ dn/dM dM = ∫ M dn/dM d ln M.
    return num::quad(
        [&](double lnM) {
            const double M = std::exp(lnM);
            return M * dndM(M, delta_c, D);
        },
        std::log(M1), std::log(M2), 1e-10);
}

double HaloStats::comoving_volume(double lna) const {
    // dV/(dz dΩ) = (c/H0)^3 r^2 / E,  r = ∫_{ln a}^{0} dlna' / (a' E).
    if (lna >= 0.0) return 0.0;
    const double r =
        num::quad([&](double x) { return 1.0 / (std::exp(x) * model_.E(x)); }, lna, 0.0, 1e-12);
    const double cH = cfg_.c_over_H0;
    return cH * cH * cH * r * r / model_.E(lna);
}

Row HaloStats::compute(double lna, double delta_c, double D) const {
    Row row{};
    row.z = std::expm1(-lna);
    row.dndM = dndM(cfg_.M_dndM, delta_c, D);
    row.dVdz = comoving_volume(lna);
    const double all_sky = 4.0 * kPi * row.dVdz;
    for (int k = 0; k < 3; ++k) {
        row.dNdz_bin[k] = all_sky * count(cfg_.bin_edges[k], cfg_.bin_edges[k + 1], delta_c, D);
        row.dNdz_inf[k] = all_sky * count(cfg_.M_min[k], cfg_.M_inf, delta_c, D);
    }
    return row;
}

void HaloStats::accumulate(std::vector<Row>& rows, double dlna) {
    const std::size_t n = rows.size();
    if (n == 0) return;
    // N(<z) = ∫_0^z dN/dz dz = ∫_{ln a}^{0} (dN/dz)(1+z) dlna'.
    // Con al menos 5 nodos se integra el spline cúbico del integrando (4.º
    // orden); con menos, regla del trapecio.
    auto integrate = [&](auto get) {
        std::vector<double> f(n);  // integrando en malla creciente de lna
        for (std::size_t j = 0; j < n; ++j) {
            const Row& r = rows[n - 1 - j];
            f[j] = get(r) * (1.0 + r.z);
        }
        std::vector<double> cum(n, 0.0);  // ∫ desde el lna mínimo
        if (n >= 5) {
            const num::UniformSpline s(0.0, dlna, f);
            cum = s.cumulative_integral();
        } else {
            for (std::size_t j = 1; j < n; ++j) cum[j] = cum[j - 1] + 0.5 * dlna * (f[j] + f[j - 1]);
        }
        std::vector<double> N(n);
        for (std::size_t k = 0; k < n; ++k) N[k] = cum[n - 1] - cum[n - 1 - k];
        return N;
    };
    for (int b = 0; b < 3; ++b) {
        const auto Nb = integrate([b](const Row& r) { return r.dNdz_bin[b]; });
        const auto Ni = integrate([b](const Row& r) { return r.dNdz_inf[b]; });
        for (std::size_t k = 0; k < n; ++k) {
            rows[k].N_bin[b] = Nb[k];
            rows[k].N_inf[b] = Ni[k];
        }
    }
}

}  // namespace halos
