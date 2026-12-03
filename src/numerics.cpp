#include "numerics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_integration.h>

namespace num {

void init_gsl() { gsl_set_error_handler_off(); }

// ============================================================================
// OdeSolver
// ============================================================================
OdeSolver::OdeSolver(std::size_t dim, OdeRhs rhs, double rtol, double atol, double h0)
    : dim_(dim), rhs_(std::move(rhs)), h_(h0), h0_(h0) {
    sys_ = gsl_odeiv2_system{&OdeSolver::gsl_rhs, nullptr, dim_, this};
    step_ = gsl_odeiv2_step_alloc(gsl_odeiv2_step_rk8pd, dim_);
    control_ = gsl_odeiv2_control_y_new(atol, rtol);
    evolve_ = gsl_odeiv2_evolve_alloc(dim_);
    if (!step_ || !control_ || !evolve_) throw NumericError("OdeSolver: sin memoria");
}

OdeSolver::~OdeSolver() {
    gsl_odeiv2_evolve_free(evolve_);
    gsl_odeiv2_control_free(control_);
    gsl_odeiv2_step_free(step_);
}

int OdeSolver::gsl_rhs(double t, const double y[], double dydt[], void* params) {
    auto* self = static_cast<OdeSolver*>(params);
    self->rhs_(t, y, dydt);
    for (std::size_t i = 0; i < self->dim_; ++i)
        if (!std::isfinite(dydt[i])) return GSL_FAILURE;
    return GSL_SUCCESS;
}

void OdeSolver::reset() {
    gsl_odeiv2_step_reset(step_);
    gsl_odeiv2_evolve_reset(evolve_);
    h_ = h0_;
}

void OdeSolver::step(double& t, double t1, double* y) {
    if (t >= t1) return;
    // Si el paso se recorta para caer justo en t1, se recuerda el tamaño previo
    // para no frenar la integración en llamadas sucesivas.
    const bool truncated = h_ > t1 - t;
    const double h_saved = h_;
    int status = gsl_odeiv2_evolve_apply(evolve_, control_, step_, &sys_, &t, t1, &h_, y);
    // Si el lado derecho no fue finito, GSL restaura (t, y): se reintenta con
    // pasos más pequeños antes de declarar el fallo.
    for (int retry = 0; status == GSL_FAILURE && retry < 20; ++retry) {
        h_ *= 0.1;
        status = gsl_odeiv2_evolve_apply(evolve_, control_, step_, &sys_, &t, t1, &h_, y);
    }
    if (status != GSL_SUCCESS)
        throw NumericError("OdeSolver: fallo del integrador en t = " + std::to_string(t) + " (" +
                           gsl_strerror(status) + ")");
    if (truncated && t == t1) h_ = std::max(h_, h_saved);
}

void OdeSolver::integrate(double& t, double t1, double* y) {
    long n = 0;
    while (t < t1) {
        step(t, t1, y);
        if (++n > max_steps_) throw NumericError("OdeSolver: demasiados pasos");
    }
}

// ============================================================================
// UniformSpline
// ============================================================================
UniformSpline::UniformSpline(double x0, double h, std::vector<double> y)
    : x0_(x0), h_(h), y_(std::move(y)) {
    const std::size_t n = y_.size();
    if (n < 5) throw NumericError("UniformSpline: se necesitan al menos 5 puntos");
    if (!(h > 0)) throw NumericError("UniformSpline: paso no positivo");

    // Derivadas en los extremos (diferencias finitas de 4.º orden).
    const double d0 = (-25 * y_[0] + 48 * y_[1] - 36 * y_[2] + 16 * y_[3] - 3 * y_[4]) / (12 * h);
    const double dn = (25 * y_[n - 1] - 48 * y_[n - 2] + 36 * y_[n - 3] - 16 * y_[n - 4] +
                       3 * y_[n - 5]) / (12 * h);

    // Sistema tridiagonal para las segundas derivadas M_i (algoritmo de Thomas).
    std::vector<double> diag(n, 4.0), rhs(n), upper(n, 1.0), lower(n, 1.0);
    diag[0] = 2.0;
    diag[n - 1] = 2.0;
    rhs[0] = 6.0 / h * ((y_[1] - y_[0]) / h - d0);
    rhs[n - 1] = 6.0 / h * (dn - (y_[n - 1] - y_[n - 2]) / h);
    for (std::size_t i = 1; i + 1 < n; ++i)
        rhs[i] = 6.0 * (y_[i + 1] - 2.0 * y_[i] + y_[i - 1]) / (h * h);

    for (std::size_t i = 1; i < n; ++i) {
        const double f = lower[i] / diag[i - 1];
        diag[i] -= f * upper[i - 1];
        rhs[i] -= f * rhs[i - 1];
    }
    m_.assign(n, 0.0);
    m_[n - 1] = rhs[n - 1] / diag[n - 1];
    for (std::size_t i = n - 1; i-- > 0;) m_[i] = (rhs[i] - upper[i] * m_[i + 1]) / diag[i];
}

double UniformSpline::operator()(double x) const {
    const std::size_t n = y_.size();
    double s = (x - x0_) / h_;
    s = std::clamp(s, 0.0, static_cast<double>(n - 1));
    std::size_t i = static_cast<std::size_t>(s);
    if (i > n - 2) i = n - 2;
    const double t = s - static_cast<double>(i), u = 1.0 - t;
    return u * y_[i] + t * y_[i + 1] +
           (h_ * h_ / 6.0) * ((u * u * u - u) * m_[i] + (t * t * t - t) * m_[i + 1]);
}

std::vector<double> UniformSpline::cumulative_integral() const {
    // ∫_{x_i}^{x_{i+1}} S = h (y_i + y_{i+1})/2 - h^3 (M_i + M_{i+1})/24
    std::vector<double> c(y_.size(), 0.0);
    for (std::size_t i = 0; i + 1 < y_.size(); ++i)
        c[i + 1] = c[i] + 0.5 * h_ * (y_[i] + y_[i + 1]) -
                   h_ * h_ * h_ * (m_[i] + m_[i + 1]) / 24.0;
    return c;
}

// ============================================================================
// Brent
// ============================================================================
double brent(const std::function<double(double)>& f, double a, double b, double fa, double fb,
             double xtol_abs, double xtol_rel, int max_iter) {
    if (fa == 0.0) return a;
    if (fb == 0.0) return b;
    if ((fa > 0) == (fb > 0)) throw NumericError("brent: la raíz no está encerrada");

    const double eps = std::numeric_limits<double>::epsilon();
    double c = b, fc = fb, d = b - a, e = d;
    for (int it = 0; it < max_iter; ++it) {
        if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) {
            c = a;
            fc = fa;
            e = d = b - a;
        }
        if (std::fabs(fc) < std::fabs(fb)) {
            a = b; b = c; c = a;
            fa = fb; fb = fc; fc = fa;
        }
        const double tol1 = 2.0 * eps * std::fabs(b) + 0.5 * (xtol_abs + xtol_rel * std::fabs(b));
        const double xm = 0.5 * (c - b);
        if (std::fabs(xm) <= tol1 || fb == 0.0) return b;

        if (std::fabs(e) >= tol1 && std::fabs(fa) > std::fabs(fb)) {
            // Interpolación inversa (secante o cuadrática).
            const double s = fb / fa;
            double p, q;
            if (a == c) {
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {
                const double qq = fa / fc, r = fb / fc;
                p = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0) q = -q;
            p = std::fabs(p);
            const double min1 = 3.0 * xm * q - std::fabs(tol1 * q), min2 = std::fabs(e * q);
            if (2.0 * p < std::min(min1, min2)) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;  // bisección
            e = d;
        }
        a = b;
        fa = fb;
        b += (std::fabs(d) > tol1) ? d : (xm > 0 ? tol1 : -tol1);
        fb = f(b);
    }
    throw NumericError("brent: demasiadas iteraciones");
}

// ============================================================================
// Cuadratura
// ============================================================================
double quad(const std::function<double(double)>& f, double a, double b, double rel_tol,
            double abs_tol) {
    constexpr std::size_t limit = 1000;
    gsl_integration_workspace* ws = gsl_integration_workspace_alloc(limit);
    gsl_function F;
    F.function = [](double x, void* p) { return (*static_cast<const std::function<double(double)>*>(p))(x); };
    F.params = const_cast<std::function<double(double)>*>(&f);
    double result = 0.0, err = 0.0;
    int status = gsl_integration_qag(&F, a, b, abs_tol, rel_tol, limit, GSL_INTEG_GAUSS21, ws,
                                     &result, &err);
    gsl_integration_workspace_free(ws);
    if (status != GSL_SUCCESS)
        throw NumericError(std::string("quad: ") + gsl_strerror(status));
    return result;
}

}  // namespace num
