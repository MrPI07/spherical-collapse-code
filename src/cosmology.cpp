// Modelos analíticos, utilidades comunes y fábrica de modelos.
#include "cosmology.hpp"

#include <algorithm>
#include <cctype>
#include <iomanip>
#include <ostream>
#include <stdexcept>

namespace cosmo {

void CosmologyModel::print_summary(std::ostream& os) const {
    const auto& p = p0_;
    const auto flags = os.flags();
    const auto prec = os.precision();
    os << "\n\t\tModelo " << name() << ": " << description() << "\n\n"
       << std::setprecision(15) << "Densidades hoy (a = 1):\n"
       << "  Materia:          " << p.Om_m << "\n"
       << "  Bariones:         " << p.Om_b << "\n"
       << "  Radiación:        " << p.Om_r << "\n"
       << "  Energía oscura:   " << p.Om_de << "\n"
       << "  Ec. de estado w0: " << p.w0 << "\n"
       << "  Total:            " << p.Om_m + p.Om_r + p.Om_de << "\n\n";
    os.flags(flags);
    os.precision(prec);
}

// ---------------------------------------------------------------------------
// CPL (y casos particulares)
// ---------------------------------------------------------------------------
CPLModel::CPLModel(std::string name, std::string description, double Om_m, double Om_de,
                   double w0, double wa)
    : name_(std::move(name)), description_(std::move(description)), w0_(w0), wa_(wa) {
    p0_ = {Om_m, 0.0, Om_de, 0.0, kBaryonFraction * Om_m, w(0.0)};
}

// ---------------------------------------------------------------------------
// neDE
// ---------------------------------------------------------------------------
NeDEModel::NeDEModel(double a_de, double s) : a_de_(a_de), s_(s) {
    p0_ = {0.3103, 0.0, 0.6897, 0.0, kBaryonFraction * 0.3103, w(0.0)};
}

double NeDEModel::w(double lna) const {
    return (4.0 / 3.0) / (std::exp(s_ * (lna - std::log(a_de_))) + 1.0) - 1.0;
}

double NeDEModel::g(double lna) const {
    // g = a^-4 [ (1 + (a/a_de)^s) / (1 + a_de^-s) ]^(4/s), en forma logarítmica.
    const double num = std::log1p(std::exp(s_ * (lna - std::log(a_de_))));
    const double den = std::log1p(std::exp(-s_ * std::log(a_de_)));
    return std::exp(-4.0 * lna + (4.0 / s_) * (num - den));
}

// ---------------------------------------------------------------------------
// Modelos con ∫w tabulada
// ---------------------------------------------------------------------------
void TabulatedWModel::tabulate(double lna_min, double lna_max, double h) {
    // Malla uniforme que contiene exactamente a lna = 0.
    const long k0 = static_cast<long>(std::ceil(-lna_min / h));
    const long k1 = static_cast<long>(std::ceil(lna_max / h));
    const double x0 = -static_cast<double>(k0) * h;

    // W(lna) = ∫_{x0}^{lna} w, integrada como EDO de una componente.
    num::OdeSolver solver(
        1, [this](double t, const double*, double* dy) { dy[0] = w_exact(t); }, 1e-13, 1e-15, h);
    const std::size_t n = static_cast<std::size_t>(k0 + k1 + 1);
    std::vector<double> w_tab(n), g_tab(n), W(n);
    double t = x0, y = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double x = x0 + static_cast<double>(i) * h;
        if (i > 0) solver.integrate(t, x, &y);
        W[i] = y;
        w_tab[i] = w_exact(x);
    }
    // g = a^-3 exp(3 ∫_{lna}^{0} w). Se tabula g directamente: el spline en
    // ln(a) tiene error relativo ~ (3h)^4/384, despreciable para h = 1e-3.
    const double W_today = W[static_cast<std::size_t>(k0)];
    for (std::size_t i = 0; i < n; ++i) {
        const double x = x0 + static_cast<double>(i) * h;
        g_tab[i] = std::exp(-3.0 * x + 3.0 * (W_today - W[i]));
    }
    w_ = num::UniformSpline(x0, h, std::move(w_tab));
    g_ = num::UniformSpline(x0, h, std::move(g_tab));
}

Exp2Model::Exp2Model() {
    tabulate(-17.0, lna_max(), 1e-3);
    p0_ = {0.3103, 0.0, 0.6897, 0.0, kBaryonFraction * 0.3103, w(0.0)};
}

double Exp2Model::w_exact(double lna) const {
    const double a = std::exp(lna);
    const double p1 = 1.0 + std::exp(am_ / dm_);
    const double p2 = 1.0 - std::exp(-(a - 1.0) / dm_);
    const double p3 = 1.0 + std::exp(-(a - am_) / dm_);
    const double p4 = 1.0 - std::exp(1.0 / dm_);
    return w0_ + (wm_ - w0_) * (p1 * p2) / (p3 * p4);
}

// ---------------------------------------------------------------------------
// Fábrica
// ---------------------------------------------------------------------------
const std::vector<ModelInfo>& available_models() {
    static const std::vector<ModelInfo> models = {
        {"EdS", {}, "EdS", "Einstein-de Sitter (Ω_m = 1)"},
        {"LCDM", {"ΛCDM"}, "LCDM", "ΛCDM (Ω_m = 0.3103)"},
        {"CPL", {}, "CPL", "CPL: w = w0 + wa(1-a), w0 = -0.75, wa = 0.40"},
        {"CPLF", {}, "CPLF", "CPL fantasma: w0 = -1.1, wa = -1.0"},
        {"neDE", {}, "neDE", "Energía oscura temprana"},
        {"2EXP", {"EXP2"}, "2EXP", "Energía oscura doble exponencial"},
        {"devgf", {"ESCVG"}, "ESCVG", "Campos gauge vectoriales (\"modelo Melissa\")"},
        {"nonabelian", {"NonAbelian"}, "NonAbelian", "Energía oscura no abeliana"},
        {"twoform", {"2FORM"}, "2FORM", "Energía oscura de 2-formas"},
    };
    return models;
}

static std::string lower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

ModelPtr make_model(const std::string& requested) {
    std::string name;
    for (const auto& info : available_models()) {
        bool match = lower(info.name) == lower(requested);
        for (const auto& alias : info.aliases) match = match || lower(alias) == lower(requested);
        if (match) {
            name = info.name;
            break;
        }
    }

    if (name == "EdS") return std::make_unique<CPLModel>("EdS", "Einstein-de Sitter", 1.0, 0.0, -1.0, 0.0);
    if (name == "LCDM") return std::make_unique<CPLModel>("LCDM", "ΛCDM", 0.3103, 0.6897, -1.0, 0.0);
    if (name == "CPL")
        return std::make_unique<CPLModel>("CPL", "w(a) = w0 + wa(1-a), w0 = -0.75, wa = 0.40",
                                          0.3103, 0.6897, -0.75, 0.40);
    if (name == "CPLF")
        return std::make_unique<CPLModel>("CPLF", "CPL fantasma, w0 = -1.1, wa = -1.0", 0.3103,
                                          0.6897, -1.1, -1.0);
    if (name == "neDE") return std::make_unique<NeDEModel>();
    if (name == "2EXP") return std::make_unique<Exp2Model>();
    if (name == "devgf") return std::make_unique<DEVGFModel>();
    if (name == "nonabelian") return std::make_unique<NonAbelianModel>();
    if (name == "twoform") return std::make_unique<TwoFormModel>();

    throw std::invalid_argument("Modelo desconocido: '" + requested + "' (use --list)");
}

}  // namespace cosmo
