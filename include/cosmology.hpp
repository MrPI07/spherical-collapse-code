// Modelos cosmológicos de fondo (universo plano, materia + energía oscura).
//
// Convención: todas las funciones reciben lna = ln(a), con a = 1 hoy.
//   E(a)^2   = Om_m a^-3 + Om_de g(a)
//   g(a)     = rho_de(a) / rho_de0 = a^-3 exp(3 ∫_{ln a}^{0} w dlna')
#pragma once

#include <cmath>
#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

#include "numerics.hpp"

namespace cosmo {

// Cantidades de fondo evaluadas en un ln(a).
struct Background {
    double E;         // H/H0
    double w;         // ecuación de estado de la energía oscura
    double Omega_m;   // parámetro de densidad de materia
    double Omega_de;  // parámetro de densidad de energía oscura
    double g;         // rho_de(a)/rho_de0
};

// Densidades hoy (a = 1).
struct PresentData {
    double Om_m = 0, Om_r = 0, Om_de = 0, Om_k = 0, Om_b = 0, w0 = -1;
};

// Fracción bariónica usada por todos los modelos (Planck 2018: Ω_b h² / Ω_m h²).
inline constexpr double kBaryonFraction = 0.02234 / 0.14205;

// Interfaz común de todos los modelos.
class CosmologyModel {
public:
    virtual ~CosmologyModel() = default;

    virtual std::string name() const = 0;         // identificador corto (p. ej. "LCDM")
    virtual std::string description() const = 0;  // una línea descriptiva

    virtual double w(double lna) const = 0;  // ecuación de estado
    virtual double g(double lna) const = 0;  // rho_de(a)/rho_de0

    // ln(a) donde empieza la tabla cosmology.dat (a = 1/(1+z_ini)).
    virtual double lna_ini() const { return -std::log1p(1e7); }
    // Mayor ln(a) en el que el modelo es válido.
    virtual double lna_max() const { return 5.0; }

    const PresentData& today() const { return p0_; }

    Background at(double lna) const {
        const double gg = g(lna);
        const double m = p0_.Om_m * std::exp(-3.0 * lna);
        const double de = p0_.Om_de * gg;
        const double E2 = m + de;
        return {std::sqrt(E2), w(lna), m / E2, de / E2, gg};
    }

    double E(double lna) const { return std::sqrt(p0_.Om_m * std::exp(-3.0 * lna) + p0_.Om_de * g(lna)); }

    void print_summary(std::ostream& os) const;

protected:
    PresentData p0_{};
};

using ModelPtr = std::unique_ptr<const CosmologyModel>;

// ---------------------------------------------------------------------------
// Modelos analíticos
// ---------------------------------------------------------------------------

// w(a) = w0 + wa (1 - a)  (Chevallier-Polarski-Linder). Incluye EdS, ΛCDM,
// CPL y CPL fantasma como casos particulares.
class CPLModel final : public CosmologyModel {
public:
    CPLModel(std::string name, std::string description, double Om_m, double Om_de, double w0,
             double wa);
    std::string name() const override { return name_; }
    std::string description() const override { return description_; }
    double w(double lna) const override { return w0_ + wa_ * (1.0 - std::exp(lna)); }
    double g(double lna) const override {
        return std::exp(-3.0 * (1.0 + w0_ + wa_) * lna - 3.0 * wa_ * (1.0 - std::exp(lna)));
    }

private:
    std::string name_, description_;
    double w0_, wa_;
};

// Energía oscura temprana (neDE): w = (4/3)/((a/a_de)^s + 1) - 1.
class NeDEModel final : public CosmologyModel {
public:
    explicit NeDEModel(double a_de = 5.91331086e-4, double s = 3.20);
    std::string name() const override { return "neDE"; }
    std::string description() const override { return "Energía oscura temprana (neDE)"; }
    double w(double lna) const override;
    double g(double lna) const override;

private:
    double a_de_, s_;
};

// Modelo con w(a) analítica pero costosa de evaluar y g(a) sin forma cerrada.
// En el constructor se tabulan w(a) y g(a) una sola vez; después cada
// evaluación es solo un spline cúbico O(1), sin exponenciales ni integrales.
class TabulatedWModel : public CosmologyModel {
public:
    double w(double lna) const final { return w_(lna); }
    double g(double lna) const final { return g_(lna); }

    // Expresión analítica de w; solo se usa para construir las tablas.
    virtual double w_exact(double lna) const = 0;

protected:
    // Debe llamarse en el constructor de la clase derivada, antes de usar w o g.
    void tabulate(double lna_min, double lna_max, double h);

private:
    num::UniformSpline w_, g_;
};

// Doble exponencial (2EXP).
class Exp2Model final : public TabulatedWModel {
public:
    Exp2Model();
    std::string name() const override { return "2EXP"; }
    std::string description() const override { return "Energía oscura doble exponencial (2EXP)"; }
    double w_exact(double lna) const override;
    double lna_ini() const override { return -std::log1p(1e3); }

private:
    static constexpr double w0_ = -1.0, wm_ = 0.01, am_ = 0.19, dm_ = 0.043;
};

// ---------------------------------------------------------------------------
// Modelos con ecuación de estado numérica (sistema dinámico)
// ---------------------------------------------------------------------------

// Base común: integra el sistema dinámico UNA vez desde z_ini hasta lna_max,
// tabula w(lna) y ∫w en una malla uniforme y los interpola con splines.
class NumericDEModel : public CosmologyModel {
public:
    double w(double lna) const override { return w_(lna); }
    double g(double lna) const override { return std::exp(-3.0 * lna + 3.0 * w_int_(lna)); }
    double lna_ini() const override { return lna_ini_; }
    double lna_max() const override { return lna_max_; }

protected:
    static constexpr std::size_t kDim = 5;

    // Observables derivados del estado del sistema dinámico.
    struct Observables {
        double m, r, de, b, w;  // densidades (materia, radiación, EO, bariones) y w
    };

    explicit NumericDEModel(double z_ini) : lna_ini_(-std::log1p(z_ini)) {}

    virtual void initial_state(double y[kDim]) const = 0;
    virtual void rhs(const double y[kDim], double dy[kDim]) const = 0;
    virtual Observables observables(const double y[kDim]) const = 0;
    // Ω_b hoy; por defecto la fracción bariónica estándar de Ω_m.
    virtual double baryons_today(const Observables& o) const { return kBaryonFraction * o.m; }

    // Debe llamarse al final del constructor de la clase derivada.
    void build(double lna_max_target = 5.0, double h = 2e-3);

private:
    double lna_ini_, lna_max_ = 0.0;
    num::UniformSpline w_, w_int_;
};

// Energía oscura de campos gauge vectoriales ("modelo Melissa", ESCVG).
class DEVGFModel final : public NumericDEModel {
public:
    DEVGFModel();
    std::string name() const override { return "devgf"; }
    std::string description() const override {
        return "Energía oscura de campos gauge vectoriales (devgf / ESCVG)";
    }

protected:
    void initial_state(double y[kDim]) const override;
    void rhs(const double y[kDim], double dy[kDim]) const override;
    Observables observables(const double y[kDim]) const override;
    double baryons_today(const Observables& o) const override { return o.b; }

private:
    static constexpr double lambda_ = 1.0, mu_ = 2.7, n_ = 0.001;
};

// Energía oscura no abeliana (arXiv:2007.12964v2).
class NonAbelianModel final : public NumericDEModel {
public:
    NonAbelianModel();
    std::string name() const override { return "nonabelian"; }
    std::string description() const override {
        return "Energía oscura no abeliana (arXiv:2007.12964)";
    }

protected:
    void initial_state(double y[kDim]) const override;
    void rhs(const double y[kDim], double dy[kDim]) const override;
    Observables observables(const double y[kDim]) const override;

private:
    static constexpr double alpha_ = 1.0e9;
};

// Energía oscura de 2-formas (arXiv:1902.05846v1).
class TwoFormModel final : public NumericDEModel {
public:
    TwoFormModel();
    std::string name() const override { return "twoform"; }
    std::string description() const override {
        return "Energía oscura de 2-formas (arXiv:1902.05846)";
    }

protected:
    void initial_state(double y[kDim]) const override;
    void rhs(const double y[kDim], double dy[kDim]) const override;
    Observables observables(const double y[kDim]) const override;

private:
    static constexpr double lambda_ = 2.0, mu_ = 50.0;
};

// ---------------------------------------------------------------------------
// Fábrica
// ---------------------------------------------------------------------------
struct ModelInfo {
    std::string name;                  // nombre canónico
    std::vector<std::string> aliases;  // otros nombres aceptados
    std::string data_folder;           // carpeta usada en datos/
    std::string description;
};

const std::vector<ModelInfo>& available_models();
// Construye un modelo por nombre (sin distinguir mayúsculas). Lanza
// std::invalid_argument si no existe.
ModelPtr make_model(const std::string& name);

}  // namespace cosmo
