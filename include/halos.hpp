// Función de masa de Press-Schechter y número de halos (cúmulos) en todo el cielo.
//
// Unidades: masas en h^-1 M_sol, longitudes en h^-1 Mpc, densidades numéricas
// en (h^-1 Mpc)^-3. Los conteos N son adimensionales (no dependen de h).
//
//   dn/dM = sqrt(2/π) (ρ_m0/M^2) ν |dlnσ/dlnM| exp(-ν^2/2),  ν = δ_c(z)/(σ(M) D(z))
//   σ(M)  = σ8 (M/M8)^(-γ(M)/3),  γ(M) = (0.3Γ + 0.2)[2.92 + (1/3) log10(M/M8)]
//           (ajuste de Viana & Liddle 1996 al espectro BBKS),
//   Γ     = Ω_m h exp(-Ω_b - Ω_b/Ω_m),  M8 = 6e14 Ω_m h^-1 M_sol,
//   σ8    = σ8,ΛCDM δ_c(0)/δ_c,ΛCDM(0)  (misma abundancia de cúmulos hoy).
//
//   dN/dz   = 4π dV/(dz dΩ) ∫ dn/dM dM               (todo el cielo, por unidad de z)
//   N(<z)   = ∫_0^z dN/dz' dz'
#pragma once

#include <array>
#include <vector>

#include "cosmology.hpp"

namespace halos {

struct Config {
    double h = 0.6766;                      // H0/(100 km/s/Mpc), solo entra en Γ
    double sigma8_ref = 0.8083;             // σ8 de ΛCDM
    double delta_c_ref = 1.67575244128603;  // δ_c(z=0) de ΛCDM (main lo recalcula)
    double rho_crit_h2 = 2.77536627e11;     // ρ_crit,0 [h^2 M_sol Mpc^-3]
    double c_over_H0 = 2997.92458;          // c/H0 [h^-1 Mpc]
    double M_dndM = 1e14;                   // masa a la que se escribe dn/dM
    std::array<double, 4> bin_edges{1e13, 1e14, 1e15, 1e16};  // 3 bins de masa
    std::array<double, 3> M_min{1e13, 1e14, 1e15};            // umbrales N(> M_min)
    double M_inf = 1e16;                                      // límite superior en masa
};

struct Row {
    double z;
    double dndM;                     // dn/dM en M_dndM [(h^-1 Mpc)^-3 (h^-1 M_sol)^-1]
    double dVdz;                     // dV/(dz dΩ) [(h^-1 Mpc)^3]
    std::array<double, 3> dNdz_bin;  // dN/dz en cada bin de masa
    std::array<double, 3> dNdz_inf;  // dN/dz para M > M_min
    std::array<double, 3> N_bin;     // N(<z) en cada bin de masa
    std::array<double, 3> N_inf;     // N(<z) para M > M_min
};

class HaloStats {
public:
    // delta_c0: δ_c(z=0) del modelo (reescala σ8 respecto a ΛCDM).
    HaloStats(const cosmo::CosmologyModel& model, double delta_c0, Config cfg = {});

    // Cantidades diferenciales en lna. D: D(a)/D(1); delta_c: δ_c(lna).
    // Los campos N_bin/N_inf quedan en cero (ver accumulate).
    Row compute(double lna, double delta_c, double D) const;

    // Rellena N_bin/N_inf integrando dN/dz en z. `rows` debe estar ordenado
    // por z creciente sobre una malla uniforme en ln(a) de paso dlna, con
    // rows[0] en z = 0.
    static void accumulate(std::vector<Row>& rows, double dlna);

    double dndM(double M, double delta_c, double D) const;
    double sigma(double M, double D) const;
    double comoving_volume(double lna) const;  // dV/(dz dΩ)
    double sigma8() const { return sigma8_; }

private:
    double gamma(double M) const;
    double dlnsigma_dlnM(double M) const;  // valor absoluto
    double count(double M1, double M2, double delta_c, double D) const;  // ∫ dn/dM dM

    const cosmo::CosmologyModel& model_;
    Config cfg_;
    double rho_m0_, Gamma_, M8_, sigma8_;
};

}  // namespace halos
