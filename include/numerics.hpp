// Herramientas numéricas: integrador de EDOs (GSL odeiv2), spline cúbico en
// malla uniforme, búsqueda de raíces (Brent) y cuadratura (GSL QAG).
#pragma once

#include <cstddef>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include <gsl/gsl_odeiv2.h>

namespace num {

// Error numérico recuperable (fallo del integrador, raíz sin cambio de signo, ...).
class NumericError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Desactiva el manejador de errores de GSL (que aborta el programa); los
// errores se reportan como excepciones NumericError.
void init_gsl();

// Lado derecho de un sistema de EDOs: dydt = f(t, y).
using OdeRhs = std::function<void(double t, const double* y, double* dydt)>;

// Integrador adaptativo Runge-Kutta Prince-Dormand 8(9) de GSL.
// Integra solo hacia adelante (t creciente). No es copiable: GSL guarda un
// puntero a este objeto.
class OdeSolver {
public:
    OdeSolver(std::size_t dim, OdeRhs rhs, double rtol, double atol, double h0 = 1e-3);
    ~OdeSolver();
    OdeSolver(const OdeSolver&) = delete;
    OdeSolver& operator=(const OdeSolver&) = delete;

    // Un paso adaptativo hacia t1 (t y y se actualizan; nunca sobrepasa t1).
    void step(double& t, double t1, double* y);
    // Integra hasta t1 exactamente.
    void integrate(double& t, double t1, double* y);
    // Reinicia el estado interno (necesario si se cambia t o y a mano).
    void reset();

    std::size_t dim() const { return dim_; }

private:
    static int gsl_rhs(double t, const double y[], double dydt[], void* params);

    std::size_t dim_;
    OdeRhs rhs_;
    gsl_odeiv2_system sys_;
    gsl_odeiv2_step* step_;
    gsl_odeiv2_control* control_;
    gsl_odeiv2_evolve* evolve_;
    double h_, h0_;
    long max_steps_ = 10'000'000;
};

// Spline cúbico "clamped" sobre una malla uniforme x_i = x0 + i*h.
// Las derivadas en los extremos se estiman con diferencias finitas de 4.º orden.
// La evaluación es O(1) y segura para hilos (solo lectura).
class UniformSpline {
public:
    UniformSpline() = default;
    UniformSpline(double x0, double h, std::vector<double> y);

    double operator()(double x) const;  // x se recorta al dominio [xmin, xmax]
    // Integral exacta del spline desde xmin hasta cada nodo.
    std::vector<double> cumulative_integral() const;
    double xmin() const { return x0_; }
    double xmax() const { return x0_ + h_ * static_cast<double>(y_.size() - 1); }
    bool empty() const { return y_.empty(); }

private:
    double x0_ = 0.0, h_ = 1.0;
    std::vector<double> y_, m_;  // valores y segundas derivadas
};

// Raíz de f en [a, b] por el método de Brent, con fa = f(a), fb = f(b) ya
// conocidos (deben tener signos opuestos). Termina cuando el intervalo es
// menor que xtol_abs + xtol_rel*|x|.
double brent(const std::function<double(double)>& f, double a, double b, double fa, double fb,
             double xtol_abs, double xtol_rel, int max_iter = 200);

// Integral de f en [a, b] con GSL QAG (Gauss-Kronrod 21 puntos).
double quad(const std::function<double(double)>& f, double a, double b, double rel_tol = 1e-10,
            double abs_tol = 0.0);

}  // namespace num
