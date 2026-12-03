// Modelo de colapso esférico (SCM) sobre un fondo cosmológico arbitrario.
//
// Ecuación no lineal para el contraste de densidad δ(ln a) (EO homogénea):
//   δ'' + ½(1 - 3 w Ω_de) δ' - (4/3) δ'^2/(1+δ) - (3/2) Ω_m δ (1+δ) = 0
// y su versión lineal
//   δ'' + ½(1 - 3 w Ω_de) δ' - (3/2) Ω_m δ = 0.
#pragma once

#include <vector>

#include "cosmology.hpp"

namespace scm {

struct Config {
    double a_ini = 1e-7;               // factor de escala inicial
    double threshold = 1e8;            // colapso cuando δ_nl alcanza este valor
    bool singular_collapse = false;    // extrapolar al instante de la singularidad
    bool legacy_ic = false;            // δ'_i = 1e-7/ln(1e-7) (versión anterior) en vez de δ'_i = δ_i
    double rtol = 1e-11;               // tolerancia relativa del integrador
    double atol = 1e-20;               // tolerancia absoluta del integrador
};

// Resultado del colapso para un instante de colapso dado.
struct CollapseResult {
    double lna_c;             // ln(a) de colapso
    double delta_i;           // contraste inicial que colapsa en a_c
    double delta_c;           // contraste lineal crítico δ_c(a_c)
    double lna_ta;            // ln(a) de turnaround (radio máximo)
    double one_plus_delta_ta; // 1 + δ_nl en el turnaround
    double y_vir;             // radio virial / radio de turnaround
    double Delta_vir;         // sobredensidad virial respecto al fondo
};

class SphericalCollapse {
public:
    SphericalCollapse(const cosmo::CosmologyModel& model, Config cfg = {});

    const Config& config() const { return cfg_; }
    double lna_ini() const { return lna_ini_; }

    // Derivada inicial δ'_i (lineal) según la condición inicial elegida.
    double initial_velocity(double delta_i) const;
    // Estado inicial (δ, δ') de la ecuación no lineal: modo creciente a segundo
    // orden en teoría de perturbaciones, δ = δ_i + (17/21) δ_i^2.
    void nonlinear_initial_state(double delta_i, double y[2]) const;

    // δ lineal en lna para el contraste inicial delta_i.
    double linear_delta(double delta_i, double lna) const;

    // Contraste inicial que colapsa exactamente en lna_c.
    double find_delta_i(double lna_c) const;

    // Cálculo completo (δ_i, δ_c, turnaround, y_vir, Δ_vir) para colapso en lna_c.
    CollapseResult collapse_at(double lna_c) const;

    // Evolución de δ_nl y δ_lin para delta_i en una malla creciente de ln(a).
    // Devuelve filas (lna, δ_nl, δ_lin) hasta el colapso.
    struct DeltaRow {
        double lna, delta_nl, delta_lin;
    };
    std::vector<DeltaRow> delta_history(double delta_i, const std::vector<double>& lna_grid) const;

private:
    struct Track {
        bool collapsed = false;
        double lna_c = 0.0;            // colapso (umbral o singularidad)
        double log_growth_end = 0.0;   // ln(1+δ) al final si no colapsó
        bool turnaround = false;
        double lna_ta = 0.0, one_plus_delta_ta = 0.0;
    };

    void rhs_nonlinear(double lna, const double* y, double* dy) const;
    void rhs_linear(double lna, const double* y, double* dy) const;

    // Integra la ecuación no lineal hasta el colapso o hasta lna_cap.
    Track evolve_nonlinear(double delta_i, double lna_cap, bool want_turnaround) const;
    // Integra la no lineal desde (t0, y0) hasta t1 con un integrador nuevo.
    void advance_nonlinear(double t0, const double y0[2], double t1, double y1[2]) const;

    const cosmo::CosmologyModel& model_;
    Config cfg_;
    double lna_ini_;
};

}  // namespace scm
