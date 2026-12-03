// SCM: evolución de perturbaciones esféricas de densidad con el modelo de
// colapso esférico para distintos modelos de energía oscura.
//
// Uso: ./main [MODELO] [opciones]      (./main --help para la lista completa)
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "collapse.hpp"
#include "cosmology.hpp"
#include "halos.hpp"

namespace fs = std::filesystem;

namespace {

struct Options {
    std::string model = "LCDM";
    fs::path out_dir = "datos";
    bool cosmology = false;
    bool delta = false;
    bool halos = false;
    bool quiet = false;
    double z_max = 10.4;
    double dlna = 0.01;
    long delta_points = 100000;
    scm::Config scm;
};

void print_help(const char* prog) {
    std::cout <<
R"(Uso: )" << prog << R"( [MODELO] [opciones]

Calcula δ_c(z), D(a)/a, 1+δ_ta, y_vir y Δ_vir con el modelo de colapso esférico.

Modelo:
  -m, --model NOMBRE     modelo cosmológico (por defecto LCDM; ver --list)
  -l, --list             lista los modelos disponibles

Salida (carpeta por defecto: datos/):
  -o, --output DIR       carpeta de salida
      --cosmology        escribe cosmology.dat (1+z, E, Ω_m, Ω_de, w, g)
      --delta            escribe datos-delta.dat (evolución de δ para colapso hoy)
      --halos            escribe datos-halos.dat (Press-Schechter, dN/dz y N(<z))
      --all              equivale a --cosmology --delta --halos
  -q, --quiet            no imprime la tabla por pantalla

Parámetros numéricos:
      --zmax Z           redshift de colapso máximo (por defecto 10.4)
      --dlna H           paso en ln(a) de la tabla SCM (por defecto 0.01)
      --delta-points N   puntos de datos-delta.dat (por defecto 100000)
      --threshold X      δ_nl que define el colapso (por defecto 1e8)
      --singular-collapse  extrapola el colapso al instante de la singularidad
                         (umbral por defecto 1e12 en este modo)
      --legacy-ic        condición inicial de la versión anterior: δ'_i = 1e-7/ln(1e-7)
                         (por defecto δ'_i = δ_i, modo creciente)
      --rtol X           tolerancia relativa del integrador (por defecto 1e-11)

El número de hilos se controla con la variable OMP_NUM_THREADS.
)";
}

void print_models() {
    std::cout << "Modelos disponibles:\n";
    for (const auto& m : cosmo::available_models()) {
        std::cout << "  " << std::left << std::setw(11) << m.name << std::right;
        std::string aliases;
        for (const auto& a : m.aliases) aliases += (aliases.empty() ? "" : ", ") + a;
        std::cout << m.description;
        if (!aliases.empty()) std::cout << "  [alias: " << aliases << "]";
        std::cout << "  -> datos/" << m.data_folder << "\n";
    }
}

Options parse_args(int argc, char** argv) {
    Options o;
    bool threshold_set = false;
    auto need = [&](int& i) -> std::string {
        if (i + 1 >= argc) throw std::invalid_argument(std::string("Falta el valor de ") + argv[i]);
        return argv[++i];
    };
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "-h" || a == "--help") { print_help(argv[0]); std::exit(0); }
        else if (a == "-l" || a == "--list") { print_models(); std::exit(0); }
        else if (a == "-m" || a == "--model") o.model = need(i);
        else if (a == "-o" || a == "--output") o.out_dir = need(i);
        else if (a == "--cosmology") o.cosmology = true;
        else if (a == "--delta") o.delta = true;
        else if (a == "--halos") o.halos = true;
        else if (a == "--all") o.cosmology = o.delta = o.halos = true;
        else if (a == "-q" || a == "--quiet") o.quiet = true;
        else if (a == "--zmax") o.z_max = std::stod(need(i));
        else if (a == "--dlna") o.dlna = std::stod(need(i));
        else if (a == "--delta-points") o.delta_points = std::stol(need(i));
        else if (a == "--threshold") { o.scm.threshold = std::stod(need(i)); threshold_set = true; }
        else if (a == "--singular-collapse") o.scm.singular_collapse = true;
        else if (a == "--legacy-ic") o.scm.legacy_ic = true;
        else if (a == "--rtol") o.scm.rtol = std::stod(need(i));
        else if (!a.empty() && a[0] != '-') o.model = a;
        else throw std::invalid_argument("Opción desconocida: " + a + " (use --help)");
    }
    // La extrapolación a la singularidad es más precisa con un umbral alto.
    if (o.scm.singular_collapse && !threshold_set) o.scm.threshold = 1e12;
    if (!(o.dlna > 0) || !(o.z_max >= 0) || o.delta_points < 2 || !(o.scm.threshold > 1))
        throw std::invalid_argument("Parámetros numéricos inválidos");
    return o;
}

std::ofstream open_output(const fs::path& path) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("No se pudo crear " + path.string());
    f << std::scientific << std::setprecision(17);
    return f;
}

double elapsed(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// cosmology.dat: 1+z  E  Ω_m  Ω_de  w  g   (1+z = 1/a, como en la versión anterior)
void write_cosmology(const cosmo::CosmologyModel& model, const fs::path& path) {
    auto f = open_output(path);
    const double h = 0.005, lna_end = std::min(5.0, model.lna_max());
    for (long i = 0;; ++i) {
        const double lna = model.lna_ini() + static_cast<double>(i) * h;
        if (lna >= lna_end) break;
        const cosmo::Background b = model.at(lna);
        f << std::exp(-lna) << ' ' << b.E << ' ' << b.Omega_m << ' ' << b.Omega_de << ' ' << b.w
          << ' ' << b.g << '\n';
    }
}

// datos-delta.dat: a  δ_i  δ_nl  δ_lin  (a decreciente desde a = 1)
void write_delta(const scm::SphericalCollapse& collapse, double delta_i0, long n,
                 const fs::path& path) {
    const double dt = -collapse.lna_ini() / static_cast<double>(n);
    std::vector<double> grid(static_cast<std::size_t>(n));
    for (long j = 0; j < n; ++j) grid[static_cast<std::size_t>(j)] = -static_cast<double>(n - 1 - j) * dt;
    const auto rows = collapse.delta_history(delta_i0, grid);

    auto f = open_output(path);
    for (auto it = rows.rbegin(); it != rows.rend(); ++it)
        f << std::exp(it->lna) << "   " << delta_i0 << "   " << it->delta_nl << "   "
          << it->delta_lin << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    const auto t_start = std::chrono::steady_clock::now();
    num::init_gsl();

    Options opt;
    try {
        opt = parse_args(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 2;
    }

    try {
        // ------------------------------------------------------------------
        // Modelo cosmológico
        // ------------------------------------------------------------------
        const cosmo::ModelPtr model = cosmo::make_model(opt.model);
        model->print_summary(std::cout);
        fs::create_directories(opt.out_dir);

        const scm::SphericalCollapse collapse(*model, opt.scm);
        std::cout << "Condición inicial: "
                  << (opt.scm.legacy_ic ? "δ'_i = 1e-7/ln(1e-7) (legacy)" : "δ'_i = δ_i (modo creciente)")
                  << ", a_i = " << opt.scm.a_ini << "\n"
                  << "Colapso: δ_nl = " << opt.scm.threshold
                  << (opt.scm.singular_collapse ? " + extrapolación a la singularidad" : "") << "\n";
#ifdef _OPENMP
        std::cout << "Hilos OpenMP: " << omp_get_max_threads() << "\n";
#endif
        std::cout << "\n";

        if (opt.cosmology) {
            write_cosmology(*model, opt.out_dir / "cosmology.dat");
            std::cout << "Se escribió " << (opt.out_dir / "cosmology.dat").string() << "\n";
        }

        // ------------------------------------------------------------------
        // Colapso esférico en cada redshift (independientes => en paralelo)
        // ------------------------------------------------------------------
        const long n_z = static_cast<long>(std::floor(std::log1p(opt.z_max) / opt.dlna + 1e-9)) + 1;
        std::vector<scm::CollapseResult> res(static_cast<std::size_t>(n_z));
        std::vector<double> growth(static_cast<std::size_t>(n_z));
        std::string first_error;

        std::cout << "Calculando el colapso en " << n_z << " redshifts ...\n";
#pragma omp parallel for schedule(dynamic)
        for (long k = 0; k < n_z; ++k) {
            try {
                res[static_cast<std::size_t>(k)] = collapse.collapse_at(-static_cast<double>(k) * opt.dlna);
            } catch (const std::exception& e) {
#pragma omp critical
                if (first_error.empty())
                    first_error = "z = " + std::to_string(std::expm1(k * opt.dlna)) + ": " + e.what();
            }
        }
        if (!first_error.empty()) throw std::runtime_error(first_error);

        // Factor de crecimiento D(a)/D(1) con la perturbación que colapsa hoy.
        const double delta_i0 = res[0].delta_i;
        const double dlin0 = collapse.linear_delta(delta_i0, 0.0);
#pragma omp parallel for schedule(static)
        for (long k = 0; k < n_z; ++k)
            growth[static_cast<std::size_t>(k)] = collapse.linear_delta(delta_i0, res[static_cast<std::size_t>(k)].lna_c) / dlin0;

        std::cout << "Hoy: δ_i = " << std::setprecision(10) << delta_i0 << ", δ_c = " << res[0].delta_c
                  << ", Δ_vir = " << res[0].Delta_vir << "  (" << std::fixed << std::setprecision(2)
                  << elapsed(t_start) << " s)\n\n";
        std::cout.unsetf(std::ios::floatfield);

        // ------------------------------------------------------------------
        // datos-scm-parameters.dat: z  δ_i  δ_c  D/a  1+δ_ta  y_vir  Δ_vir
        // ------------------------------------------------------------------
        {
            auto f = open_output(opt.out_dir / "datos-scm-parameters.dat");
            if (!opt.quiet)
                std::cout << std::setw(17) << "z" << std::setw(19) << "dc" << std::setw(19) << "D/a"
                          << std::setw(19) << "1+dnl_ta" << std::setw(19) << "y_vir" << std::setw(19)
                          << "Delta_vir" << "\n"
                          << std::scientific << std::setprecision(10);
            for (long k = 0; k < n_z; ++k) {
                const auto& r = res[static_cast<std::size_t>(k)];
                const double z = std::expm1(-r.lna_c);
                const double D_over_a = growth[static_cast<std::size_t>(k)] * std::exp(-r.lna_c);
                f << z << "   " << r.delta_i << "   " << r.delta_c << "   " << D_over_a << "   "
                  << r.one_plus_delta_ta << "   " << r.y_vir << "   " << r.Delta_vir << '\n';
                if (!opt.quiet)
                    std::cout << std::setw(19) << z << std::setw(19) << r.delta_c << std::setw(19)
                              << D_over_a << std::setw(19) << r.one_plus_delta_ta << std::setw(19)
                              << r.y_vir << std::setw(19) << r.Delta_vir << "\n";
            }
            std::cout << "\nSe escribió " << (opt.out_dir / "datos-scm-parameters.dat").string() << "\n";
        }

        if (opt.delta) {
            write_delta(collapse, delta_i0, opt.delta_points, opt.out_dir / "datos-delta.dat");
            std::cout << "Se escribió " << (opt.out_dir / "datos-delta.dat").string() << "\n";
        }

        // ------------------------------------------------------------------
        // datos-halos.dat: z  dn/dM  dV/dz  dN/dz[bin1..3]  dN/dz[>M1..3]
        //                  N(<z)[bin1..3]  N(<z)[>M1..3]
        // ------------------------------------------------------------------
        if (opt.halos) {
            // σ8 se normaliza con δ_c(0) de ΛCDM calculado con la misma configuración.
            halos::Config hcfg;
            if (model->name() == "LCDM") {
                hcfg.delta_c_ref = res[0].delta_c;
            } else {
                const cosmo::ModelPtr lcdm = cosmo::make_model("LCDM");
                hcfg.delta_c_ref = scm::SphericalCollapse(*lcdm, opt.scm).collapse_at(0.0).delta_c;
            }
            const halos::HaloStats stats(*model, res[0].delta_c, hcfg);
            std::cout << "Halos: σ8 = " << std::setprecision(6) << stats.sigma8()
                      << " (δ_c,ΛCDM(0) = " << std::setprecision(10) << hcfg.delta_c_ref << ")\n";
            std::vector<halos::Row> rows(static_cast<std::size_t>(n_z));
#pragma omp parallel for schedule(dynamic)
            for (long k = 0; k < n_z; ++k) {
                const auto& r = res[static_cast<std::size_t>(k)];
                try {
                    rows[static_cast<std::size_t>(k)] =
                        stats.compute(r.lna_c, r.delta_c, growth[static_cast<std::size_t>(k)]);
                } catch (const std::exception& e) {
#pragma omp critical
                    if (first_error.empty()) first_error = std::string("halos: ") + e.what();
                }
            }
            if (!first_error.empty()) throw std::runtime_error(first_error);
            halos::HaloStats::accumulate(rows, opt.dlna);  // integral en redshift

            auto f = open_output(opt.out_dir / "datos-halos.dat");
            for (const auto& h : rows) {
                f << h.z << "   " << h.dndM << "   " << h.dVdz;
                for (double v : h.dNdz_bin) f << "   " << v;
                for (double v : h.dNdz_inf) f << "   " << v;
                for (double v : h.N_bin) f << "   " << v;
                for (double v : h.N_inf) f << "   " << v;
                f << '\n';
            }
            const auto& last = rows.back();
            std::cout << "Halos en todo el cielo hasta z = " << std::setprecision(4) << last.z
                      << ": N(>1e13) = " << std::setprecision(6) << last.N_inf[0]
                      << ", N(>1e14) = " << last.N_inf[1] << ", N(>1e15) = " << last.N_inf[2]
                      << "  [M en h^-1 M_sol]\n";
            std::cout << "Se escribió " << (opt.out_dir / "datos-halos.dat").string() << "\n";
        }

        std::cout << "\nTiempo total: " << std::fixed << std::setprecision(2) << elapsed(t_start)
                  << " s\n";
    } catch (const std::exception& e) {
        std::cerr << "\nError: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
