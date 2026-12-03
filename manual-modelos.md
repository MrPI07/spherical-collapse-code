# Cómo agregar un modelo de energía oscura

Guía corta para agregar un modelo nuevo al código, con tres ejemplos completos
que compilan y corren tal como están escritos aquí:

| Caso | Cuándo usarlo | Clase base | Ejemplo |
|---|---|---|---|
| [A](#caso-a-w-y-g-analíticas) | w(a) y g(a) tienen forma cerrada | `CosmologyModel` | JBP |
| [B](#caso-b-w-analítica-g-sin-forma-cerrada) | w(a) es una fórmula, pero ∫w no tiene forma cerrada (o w es costosa) | `TabulatedWModel` | transición suave |
| [C](#caso-c-modelo-numérico-sistema-dinámico) | w sale de resolver un sistema de EDOs | `NumericDEModel` | quintaesencia exponencial |

Después de escribir la clase, en los tres casos hay que
[registrar el modelo](#registrar-el-modelo) y [verificarlo](#verificar-el-modelo).

---

## Lo que el código necesita de un modelo

Todas las funciones reciben **lna = ln a** (con a = 1 hoy), no z ni a. El fondo
es plano, con materia y energía oscura:

```
E²(a) = Ω_m a⁻³ + Ω_de g(a)
g(a)  = ρ_de(a)/ρ_de0 = a⁻³ exp(3 ∫_{ln a}^{0} w dlna')      (g = 1 hoy)
```

Un modelo es una clase derivada de `CosmologyModel` (en `include/cosmology.hpp`)
que da:

| Miembro | Qué es |
|---|---|
| `name()` | nombre corto; debe coincidir con el de `available_models()` |
| `description()` | una línea; se imprime al correr |
| `w(lna)` | ecuación de estado |
| `g(lna)` | ρ_de/ρ_de0 |
| `p0_` | densidades hoy: `{Om_m, Om_r, Om_de, Om_k, Om_b, w0}` |
| `lna_ini()` | opcional: dónde empieza `cosmology.dat` (por defecto z = 10⁷) |
| `lna_max()` | opcional: hasta dónde es válido el modelo (por defecto ln a = 5) |

Requisitos:

- **Dominio.** El colapso empieza en a_ini = 10⁻⁷ (ln a ≈ −16.1), así que w y g
  deben ser válidas desde ahí, y hacia el futuro al menos hasta ln a ≈ 0.7
  (el colapso de z = 0 se integra un poco más allá de a = 1). En los casos B y
  C, fuera de la tabla el spline mantiene w y g constantes **sin avisar**: si
  la tabla empieza tarde, el resultado es incorrecto aunque el programa corra
  normalmente. El error es despreciable si la energía oscura no importa a alto
  z, pero no en modelos de energía oscura temprana.
- **Velocidad.** `w` y `g` se llaman millones de veces dentro del integrador.
  Si son costosas (integrales, sumas, muchas exponenciales), use el caso B.
- **Sin estado mutable.** Los redshifts se calculan en paralelo (OpenMP) con el
  mismo objeto. `w` y `g` son `const`: no guarde cachés ni contadores en el
  modelo.
- **Radiación.** E(a) solo usa Ω_m y Ω_de. `Om_r` se guarda e imprime pero no
  entra en el fondo. En los modelos analíticos use `Om_de = 1 − Om_m`.

---

## Caso A: w y g analíticas

Ejemplo: Jassal-Bagla-Padmanabhan (JBP), w(a) = w0 + wa·a(1 − a). Integrando,

```
∫_{ln a}^{0} w dlna' = −w0 ln a + wa(1 − a) − (wa/2)(1 − a²)
⇒  g(a) = a^{−3(1+w0)} exp[(3/2) wa (1 − a)²]
```

**Atajo.** Si el modelo es un CPL (w = w0 + wa(1 − a)) con otros parámetros,
no hace falta una clase: basta con una línea en la fábrica (ver
[Registrar el modelo](#registrar-el-modelo)), como `CPL` y `CPLF`.

### 1. Declaración (`include/cosmology.hpp`, sección "Modelos analíticos")

```cpp
// Jassal-Bagla-Padmanabhan: w(a) = w0 + wa a (1 - a).
class JBPModel final : public CosmologyModel {
public:
    JBPModel(double Om_m, double w0, double wa);
    std::string name() const override { return "JBP"; }
    std::string description() const override {
        return "Jassal-Bagla-Padmanabhan: w = w0 + wa a(1-a)";
    }
    double w(double lna) const override {
        const double a = std::exp(lna);
        return w0_ + wa_ * a * (1.0 - a);
    }
    double g(double lna) const override {
        // g = a^{-3(1+w0)} exp[(3/2) wa (1-a)^2]
        const double a = std::exp(lna);
        return std::exp(-3.0 * (1.0 + w0_) * lna + 1.5 * wa_ * (1.0 - a) * (1.0 - a));
    }

private:
    double w0_, wa_;
};
```

Escriba g en forma logarítmica, `exp(... * lna ...)`, en vez de
`pow(a, ...)`: es más estable para a muy pequeño.

### 2. Constructor (`src/cosmology.cpp`)

```cpp
JBPModel::JBPModel(double Om_m, double w0, double wa) : w0_(w0), wa_(wa) {
    p0_ = {Om_m, 0.0, 1.0 - Om_m, 0.0, kBaryonFraction * Om_m, w(0.0)};
}
```

`kBaryonFraction` da Ω_b = 0.157·Ω_m (Planck 2018), el mismo valor que usan los
demás modelos para los halos.

---

## Caso B: w analítica, g sin forma cerrada

Ejemplo: una transición suave de w = w_p en el pasado a w = w_f hoy, alrededor
de a = a_t:

```
w(a) = w_f + (w_p − w_f) / (1 + exp[(a − a_t)/Δ])
```

∫w dlna no tiene forma cerrada. `TabulatedWModel` resuelve eso: en el
constructor integra w una sola vez, tabula w y g en una malla uniforme en ln a,
y después cada llamada a `w` o `g` es un spline cúbico O(1). Usted solo escribe
`w_exact`.

### 1. Declaración (`include/cosmology.hpp`, después de `Exp2Model`)

```cpp
// Transición suave: w pasa de w_p (pasado) a w_f (futuro) alrededor de a = a_t.
class TransitionModel final : public TabulatedWModel {
public:
    TransitionModel(double w_p, double w_f, double a_t, double width);
    std::string name() const override { return "TRANS"; }
    std::string description() const override { return "Transición suave de w (TRANS)"; }
    double w_exact(double lna) const override {
        const double a = std::exp(lna);
        return w_f_ + (w_p_ - w_f_) / (1.0 + std::exp((a - a_t_) / width_));
    }

private:
    double w_p_, w_f_, a_t_, width_;
};
```

### 2. Constructor (`src/cosmology.cpp`)

```cpp
TransitionModel::TransitionModel(double w_p, double w_f, double a_t, double width)
    : w_p_(w_p), w_f_(w_f), a_t_(a_t), width_(width) {
    tabulate(-17.0, lna_max(), 1e-3);  // cubre a_ini = 1e-7 (ln a ≈ -16.1)
    p0_ = {0.3103, 0.0, 0.6897, 0.0, kBaryonFraction * 0.3103, w(0.0)};
}
```

Reglas:

- Los parámetros van en la **lista de inicialización** (`: w_p_(w_p), ...`),
  porque `tabulate` ya llama a `w_exact` y los necesita.
- `tabulate(lna_min, lna_max, h)` va en el cuerpo del constructor, **antes** de
  usar `w` o `g` (aquí, antes de `w(0.0)` en `p0_`).
- `lna_min ≤ −16.2` para cubrir a_ini = 10⁻⁷. Con `h = 1e-3` el error del
  spline es despreciable; un `h` más pequeño solo hace más lenta la
  construcción.
- `w_exact` debe dar un número finito en todo el rango, incluso en el futuro
  lejano (aquí `exp(...)` → ∞ da 1/∞ = 0, que está bien; un `∞/∞` daría NaN).

---

## Caso C: modelo numérico (sistema dinámico)

Ejemplo: quintaesencia con potencial exponencial V ∝ e^{−λκφ}, en las variables
de Copeland-Liddle-Wands, con materia y radiación (′ = d/dlna):

```
x = κφ′/√6,   y = κ√V/(√3 H),   ε = −H′/H = (3/2)(1 + x² − y² + Ω_r/3)

x′   = −3x + (√6/2) λ y² + x ε
y′   = −(√6/2) λ x y + y ε
Ω_r′ = Ω_r (2ε − 4)

Ω_de = x² + y²,   Ω_m = 1 − Ω_de − Ω_r,   w = (x² − y²)/(x² + y²)
```

`NumericDEModel` integra el sistema **una sola vez** en el constructor, desde
z_ini hasta el futuro, y guarda w y ∫w como splines. Toma Ω_m, Ω_r, Ω_de y w0
de hoy del propio sistema. Usted escribe tres funciones:

| Función | Qué hace |
|---|---|
| `initial_state(y)` | condiciones iniciales en z_ini |
| `rhs(y, dy)` | derivadas respecto a ln a |
| `observables(y)` | Ω_m, Ω_r, Ω_de, Ω_b y w a partir del estado |

### 1. Declaración (`include/cosmology.hpp`, después de `TwoFormModel`)

```cpp
// Quintaesencia con potencial exponencial V ∝ exp(-λκφ).
// y = (x, y, Ω_r, -, -), con x = κφ'/√6 (' = d/dlna) e y = κ√V/(√3 H).
class ExpQuintessenceModel final : public NumericDEModel {
public:
    ExpQuintessenceModel();
    std::string name() const override { return "quintexp"; }
    std::string description() const override {
        return "Quintaesencia con potencial exponencial (λ = 1)";
    }

protected:
    void initial_state(double y[kDim]) const override;
    void rhs(const double y[kDim], double dy[kDim]) const override;
    Observables observables(const double y[kDim]) const override;

private:
    static constexpr double lambda_ = 1.0;
};
```

### 2. Implementación (`src/numeric_models.cpp`, antes del cierre del namespace)

```cpp
ExpQuintessenceModel::ExpQuintessenceModel() : NumericDEModel(1e8) { build(); }

void ExpQuintessenceModel::initial_state(double y[kDim]) const {
    y[0] = 0.0;          // x: campo congelado al inicio
    y[1] = 9.805e-15;    // y: ajustado para que Ω_de hoy ≈ 0.6897
    y[2] = 0.999965912;  // Ω_r: ajustado para que Ω_r hoy ≈ 9.1e-5
    y[3] = 0.0;          // sin usar
    y[4] = 0.0;          // sin usar
}

void ExpQuintessenceModel::rhs(const double s[kDim], double ds[kDim]) const {
    const double x = s[0], y = s[1], r = s[2];
    const double eps = 1.5 * (1.0 + x * x - y * y + r / 3.0);  // -dlnH/dlna
    const double c = std::sqrt(6.0) / 2.0 * lambda_;
    ds[0] = -3.0 * x + c * y * y + x * eps;
    ds[1] = -c * x * y + y * eps;
    ds[2] = r * (2.0 * eps - 4.0);
    ds[3] = 0.0;
    ds[4] = 0.0;
}

NumericDEModel::Observables ExpQuintessenceModel::observables(const double s[kDim]) const {
    const double x2 = sq(s[0]), y2 = sq(s[1]);
    Observables o;
    o.de = x2 + y2;
    o.r = s[2];
    o.m = 1.0 - o.de - o.r;
    o.b = kBaryonFraction * o.m;
    o.w = (x2 - y2) / o.de;
    return o;
}
```

Resultado hoy: Ω_m = 0.3102, Ω_de = 0.6897, Ω_r = 9.1×10⁻⁵ y w0 = −0.847.

Reglas:

- **`NumericDEModel(z_ini)` con z_ini > 10⁷**, para que el sistema empiece
  antes de a_ini = 10⁻⁷. Los modelos existentes usan entre 8×10⁷ y 2×10⁸.
- **`build()` al final del constructor.** Acepta
  `build(lna_max_objetivo = 5.0, h = 2e-3)`. Si el sistema falla hacia el
  futuro (después de a = 1), el dominio se recorta solo; si falla antes de
  a = 1, el programa se detiene con un error.
- **El estado tiene exactamente `kDim = 5` componentes.** Si su sistema tiene
  menos, rellene con ceros y derivada cero (como aquí). Si tiene más, hay que
  aumentar `kDim` en `NumericDEModel`, lo que afecta a todos los modelos
  numéricos (sus componentes extra quedan sin usar).
- **`o.b` (bariones).** Por defecto basta con `kBaryonFraction * o.m`. Si el
  sistema evoluciona los bariones por separado (como devgf), sobrescriba
  `baryons_today`.
- **Evite divisiones por cero en `observables`:** aquí Ω_de = x² + y² > 0
  porque y ≠ 0 desde el inicio.
- **Use `sq(x)`** (definida al principio de `numeric_models.cpp`) para los
  cuadrados.

### Ajustar las condiciones iniciales

Lo difícil de un modelo numérico suele ser encontrar las condiciones iniciales
que dan el universo de hoy (Ω_de ≈ 0.69, Ω_r ≈ 9×10⁻⁵). Un disparo con scipy
lo resuelve en segundos. Este es el script con el que se obtuvieron los valores
del ejemplo:

```python
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

lam, lna_i = 1.0, -np.log1p(1e8)          # mismo λ y z_ini que en el C++

def rhs(t, s):                            # el mismo sistema que en rhs()
    x, y, r = s
    eps = 1.5 * (1 + x*x - y*y + r/3)
    c = np.sqrt(6) / 2 * lam
    return [-3*x + c*y*y + x*eps, -c*x*y + y*eps, r*(2*eps - 4)]

def hoy(p):                               # p = (log10 y_i, Ω_r,i)
    s = solve_ivp(rhs, (lna_i, 0), [0.0, 10**p[0], p[1]], method="DOP853",
                  rtol=1e-12, atol=1e-40).y[:, -1]
    return s[0]**2 + s[1]**2, s[2]        # Ω_de y Ω_r hoy

p = fsolve(lambda p: [hoy(p)[0]/0.6897 - 1, hoy(p)[1]/9.1e-5 - 1], [-14.0, 0.99996])
print("y_i =", 10**p[0], " Ω_r,i =", p[1])
```

Copie al C++ suficientes cifras: Ω_m,i = 1 − Ω_r,i es del orden de 10⁻⁵, así
que un error de 10⁻⁹ en Ω_r,i ya cambia Ω_m de hoy en ~10⁻⁴ relativo.

---

## Registrar el modelo

Todo en `src/cosmology.cpp`.

**1.** Una entrada en `available_models()`: nombre canónico, alias, carpeta en
`datos/` y descripción (aparece en `./main --list`):

```cpp
        {"JBP", {}, "JBP", "Jassal-Bagla-Padmanabhan, w0 = -0.9, wa = 0.5"},
        {"TRANS", {}, "TRANS", "Transición de w = -0.5 a w = -1 en a = 0.5"},
        {"quintexp", {"QUINTEXP"}, "QUINTEXP", "Quintaesencia exponencial, λ = 1"},
```

**2.** Una línea en `make_model()`, con los parámetros concretos:

```cpp
    if (name == "JBP") return std::make_unique<JBPModel>(0.3103, -0.9, 0.5);
    if (name == "TRANS") return std::make_unique<TransitionModel>(-0.5, -1.0, 0.5, 0.1);
    if (name == "quintexp") return std::make_unique<ExpQuintessenceModel>();
```

El atajo del caso A (un CPL con otros parámetros) es solo esto, sin clase
nueva:

```cpp
    if (name == "MiCPL") return std::make_unique<CPLModel>("MiCPL", "CPL con w0 = -0.9, wa = 0.2",
                                                           0.3103, 0.6897, -0.9, 0.2);
```

El nombre que se compara en `make_model` es el canónico de
`available_models()`; los alias y las mayúsculas se resuelven solos.

**3.** Opcional, para incluirlo en el resto del proyecto:

- **`Makefile`:** agregue `nombre:carpeta` a `MODELOS` para que
  `make modelos` también lo corra (p. ej. `JBP:JBP quintexp:QUINTEXP`).
- **Notebooks:** agregue la carpeta y su etiqueta a `modelosTodos` en la primera
  celda de `graficas-SCM.nb` y de `graficas-SCM.ipynb`. La paleta tiene 9
  colores; a partir del décimo modelo se repiten.
- **`readme.md`:** una fila en la tabla de modelos.

---

## Verificar el modelo

**1.** Compilar sin advertencias:

```bash
make
```

**2.** Confirmar que aparece en la lista:

```bash
./main --list
```

**3.** Correrlo y revisar el resumen (densidades de hoy, w0 y total = 1):

```bash
./main JBP --all -o datos/JBP
```

**4. Límite ΛCDM.** Si el modelo tiene un límite en que w = −1, regístrelo
temporalmente con esos parámetros (p. ej. `JBPModel(0.3103, -1.0, 0.0)`) y
compare con ΛCDM: δ_c, D/a, 1+δ_ta, y_vir y Δ_vir deben coincidir. Con los
ejemplos de esta guía la diferencia es ≤ 10⁻¹².

```bash
paste datos/LCDM/datos-scm-parameters.dat datos/PRUEBA/datos-scm-parameters.dat | LC_ALL=C awk '{for(j=3;j<=7;j++){e=$(j+7)/$j-1; if(e<0)e=-e; if(e>m)m=e}} END{printf "error relativo máximo: %.2e\n", m}'
```

**5. Consistencia entre w y g** (casos A y B, donde g se escribe a mano o se
tabula). Debe cumplirse d ln g/d ln a = −3(1 + w). Con las columnas de
`cosmology.dat` (1+z, E, Ω_m, Ω_de, w, g), el residuo debe ser ≲ 10⁻⁴ (es el
error de la diferencia finita). Un valor de orden 1 indica un error en g:

```bash
LC_ALL=C awk 'NR>1 && $1>=1 && $1<=1e6 {l=-log($1); lg=log($6); if(p){e=(lg-plg)/(l-pl)+3*(1+0.5*($5+pw)); if(e<0)e=-e; if(e>m)m=e} p=1; pl=l; plg=lg; pw=$5} END{printf "max |dlng/dlna + 3(1+w)| = %.2e\n", m}' datos/JBP/cosmology.dat
```

**6. Graficar.** Con los notebooks (`graficas-SCM.ipynb` o `graficas-SCM.nb`),
compare w, Ω_de, E/E_ΛCDM y δ_c con los demás modelos.

---

## Errores comunes

| Síntoma | Causa probable |
|---|---|
| `Modelo desconocido` | falta la línea en `make_model()`, o el nombre no es igual al canónico de `available_models()` |
| resultados que cambian al empezar la tabla antes (sin ningún error) | w o g no cubren a = 10⁻⁷: `tabulate` con `lna_min > −16.1`, o z_ini < 10⁷ |
| `OdeSolver: fallo del integrador` o w = NaN | división por cero o `∞/∞` en `w`, `rhs` u `observables` |
| `w no finita antes de a = 1` | el sistema dinámico diverge antes de hoy: condiciones iniciales o ecuaciones |
| g(a = 1) ≠ 1 | error en la integral de w o en la normalización de g |
| Ω de hoy distintos de lo esperado (caso C) | condiciones iniciales mal ajustadas (ver el script de disparo) |
| resultados distintos en cada corrida | estado mutable en el modelo usado desde varios hilos |
| muy lento | `w` o `g` costosas: páselo al caso B |
