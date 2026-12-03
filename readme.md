# SCM: modelo de colapso esférico con energía oscura

Programa que calcula la evolución de perturbaciones esféricas de densidad con el
modelo de colapso esférico (SCM) para distintos modelos cosmológicos de energía
oscura. Para cada redshift de colapso calcula:

- el contraste inicial δ_i que colapsa en ese instante,
- la sobredensidad lineal crítica δ_c(z),
- el factor de crecimiento lineal D(a)/a (normalizado a D(1) = 1),
- la sobredensidad no lineal en el turnaround, 1 + δ_ta,
- el radio virial y_vir = R_vir/R_ta y la sobredensidad virial Δ_vir.

Opcionalmente escribe las funciones de fondo, la evolución completa de δ y
estadísticas de halos (Press-Schechter).

## Requisitos

- Compilador C++17 (g++ ≥ 9 o clang ≥ 9).
- [GSL](https://www.gnu.org/software/gsl/) ≥ 2.0 (`libgsl-dev` en Debian/Ubuntu).
- OpenMP (opcional; viene con g++). Sin OpenMP: `make OPENMP=0`.

## Compilación

```bash
make                          # compila ./main (equivalente: make comp)
make modelos ARGS="--halos"   # corre los 9 modelos, cada uno en datos/<carpeta>/
make check                    # prueba contra los valores analíticos de EdS
make clean                    # borra build/ y ./main
make help                     # resumen de objetivos y variables
```

Variables del Makefile:
- `OPENMP=0`: compila sin paralelismo.
- `OPT="-O2"`: cambia la optimización. Por defecto es `-O3 -march=native`,
  que genera un binario optimizado para la máquina donde se compila.
- `MODELOS="LCDM:LCDM devgf:ESCVG"`: corre solo esos modelos (`nombre:carpeta`).
- `RUN=ruta/al/main`: ejecutable usado por `run`, `modelos` y `check`.

`ARGS` se pasa tal cual al programa; por ejemplo, `make modelos ARGS="--all"`
escribe los cuatro archivos de cada modelo.

> Si el proyecto está en una unidad que no permite ejecutar binarios (p. ej.
> NTFS montado sin permiso de ejecución), `make run`, `make modelos` y
> `make check` copian `main` a `$TMPDIR` (o `/tmp`) y lo ejecutan desde allí.
> Para ejecutarlo a mano, haga lo mismo:
> `cp main /tmp/scm-main && /tmp/scm-main LCDM --halos`.

## Uso

```bash
./main [MODELO] [opciones]
./main LCDM                    # tabla SCM de ΛCDM en datos/
./main devgf --all -o datos/ESCVG
./main EdS --singular-collapse --zmax 1
make run MODEL=CPL ARGS="--cosmology"
```

| Opción | Descripción |
|---|---|
| `-m, --model NOMBRE` | Modelo cosmológico (por defecto `LCDM`). También se acepta como primer argumento. |
| `-l, --list` | Lista los modelos disponibles. |
| `-o, --output DIR` | Carpeta de salida (por defecto `datos/`; se crea si no existe). |
| `--cosmology` | Escribe `cosmology.dat`. |
| `--delta` | Escribe `datos-delta.dat`. |
| `--halos` | Escribe `datos-halos.dat`. |
| `--all` | Equivale a `--cosmology --delta --halos`. |
| `-q, --quiet` | No imprime la tabla por pantalla. |
| `--zmax Z` | Redshift de colapso máximo (por defecto 10.4). |
| `--dlna H` | Paso en ln(a) de la tabla SCM (por defecto 0.01). |
| `--delta-points N` | Número de puntos de `datos-delta.dat` (por defecto 100000). |
| `--threshold X` | Valor de δ_nl que define el colapso (por defecto 1e8). |
| `--singular-collapse` | Extrapola el colapso al instante de la singularidad (umbral 1e12 por defecto). |
| `--legacy-ic` | Condición inicial de la versión anterior, δ'_i = 1e-7/ln(1e-7). |
| `--rtol X` | Tolerancia relativa del integrador (por defecto 1e-11). |

El número de hilos se controla con `OMP_NUM_THREADS`. Los resultados son
idénticos con cualquier número de hilos.

## Modelos

| Nombre | Alias | Carpeta en `datos/` | Descripción |
|---|---|---|---|
| `EdS` | | `EdS` | Einstein-de Sitter (Ω_m = 1) |
| `LCDM` | | `LCDM` | ΛCDM (Ω_m = 0.3103, Ω_Λ = 0.6897) |
| `CPL` | | `CPL` | w(a) = w0 + wa(1−a), w0 = −0.75, wa = 0.40 |
| `CPLF` | | `CPLF` | CPL fantasma, w0 = −1.1, wa = −1.0 |
| `neDE` | | `neDE` | Energía oscura temprana |
| `2EXP` | `EXP2` | `2EXP` | Energía oscura doble exponencial |
| `devgf` | `ESCVG` | `ESCVG` | Campos gauge vectoriales ("modelo Melissa"), w numérica |
| `nonabelian` | `NonAbelian` | `NonAbelian` | Energía oscura no abeliana (arXiv:2007.12964), w numérica |
| `twoform` | `2FORM` | `2FORM` | Energía oscura de 2-formas (arXiv:1902.05846), w numérica |

EdS, ΛCDM, CPL y CPLF son la misma clase (`CPLModel`) con distintos
parámetros. En 2EXP, g(a) no tiene forma cerrada: al construir el modelo se
tabulan w(a) y g(a) (paso 10⁻³ en ln a, de ln a = −17 a 5) y después se
evalúan con splines cúbicos, sin exponenciales ni integrales en cada paso.
Error relativo del spline frente a la expresión exacta: < 10⁻¹¹. En los
modelos numéricos, el sistema dinámico se integra una sola vez al construir el
modelo; w(a) y ∫w se interpolan después con splines cúbicos.

## Archivos de salida

Todos se escriben en notación científica con 17 cifras.

**`datos-scm-parameters.dat`** (siempre): una fila por redshift de colapso,
con z de 0 a `--zmax` en pasos de `--dlna` en ln(a).

| z | δ_i | δ_c | D/a | 1+δ_ta | y_vir | Δ_vir |
|---|---|---|---|---|---|---|

**`cosmology.dat`** (`--cosmology`): desde z_ini del modelo hasta a = e⁵, en
pasos de 0.005 en ln(a).

| 1+z | E = H/H0 | Ω_m | Ω_de | w | g = ρ_de/ρ_de0 |
|---|---|---|---|---|---|

**`datos-delta.dat`** (`--delta`): evolución de la perturbación que colapsa hoy,
con a decreciente desde 1 hasta a_i. Con `--singular-collapse` se omiten los
puntos posteriores al umbral de colapso.

| a | δ_i | δ_nl(a) | δ_lin(a) |
|---|---|---|---|

**`datos-halos.dat`** (`--halos`): función de masa de Press-Schechter y número
de halos en todo el cielo, con 15 columnas.

| Col. | Cantidad | Unidades |
|---|---|---|
| 1 | z | |
| 2 | dn/dM en M = 10¹⁴ | (h⁻¹Mpc)⁻³ (h⁻¹M_⊙)⁻¹ |
| 3 | dV/(dz dΩ) | (h⁻¹Mpc)³ |
| 4–6 | dN/dz en los bins [10¹³,10¹⁴], [10¹⁴,10¹⁵], [10¹⁵,10¹⁶] | por unidad de z |
| 7–9 | dN/dz para M > 10¹³, 10¹⁴, 10¹⁵ (hasta 10¹⁶) | por unidad de z |
| 10–12 | N(<z) en los mismos bins | número |
| 13–15 | N(<z) para M > 10¹³, 10¹⁴, 10¹⁵ | número |

Las masas están en h⁻¹M_⊙. Las columnas 4–9 son conteos diferenciales,
dN/dz = 4π dV/(dz dΩ) ∫ dn/dM dM. Las columnas 10–15 son el número
acumulado hasta z, N(<z) = ∫₀^z (dN/dz′) dz′. La integral se hace con el
spline cúbico del integrando sobre la malla en ln a, con error < 10⁻⁵ para
`--dlna 0.01`. Como esa integral necesita todos los redshifts menores, N(<z)
solo es correcto si la tabla empieza en z = 0.

Press-Schechter: dn/dM = √(2/π)(ρ_m0/M²) ν |dlnσ/dlnM| e^(−ν²/2), con
ν = δ_c(z)/(σ(M)D(z)) y ρ_m0 = Ω_m ρ_crit,0 del modelo. σ(M) usa el ajuste de
Viana & Liddle (1996) al espectro BBKS:
σ(M) = σ8 (M/M8)^(−γ(M)/3), con γ(M) = (0.3Γ + 0.2)[2.92 + ⅓ log₁₀(M/M8)],
Γ = Ω_m h e^(−Ω_b − Ω_b/Ω_m) y M8 = 6×10¹⁴ Ω_m h⁻¹M_⊙. σ8 se reescala como
σ8 = 0.8083·δ_c(0)/δ_c,ΛCDM(0), con δ_c,ΛCDM(0) calculado con la misma
configuración, para que todos los modelos tengan la misma abundancia de
cúmulos hoy.

## Gráficas (Mathematica y Python)

Hay dos notebooks equivalentes que grafican todos los archivos de
`datos/<carpeta>/`, con las mismas figuras, nombres y colores:

| Notebook               | Requisitos                 | Cómo se ejecuta                                    |
|------------------------|----------------------------|----------------------------------------------------|
| `graficas-SCM.nb`      | Mathematica                | *Evaluación → Evaluar notebook*                    |
| `graficas-SCM.ipynb`   | Python 3, numpy, matplotlib | Jupyter o VS Code: *Run All*                     |

Los dos deben estar en la raíz del proyecto, junto a `datos/`: el de
Mathematica busca los datos con `NotebookDirectory[]` y el de Python en la
carpeta de trabajo, que Jupyter y VS Code fijan en la del notebook. Los modelos
sin carpeta en `datos/` se omiten solos.

Contenido (26 figuras y dos tablas):

- **Parámetros del SCM**: δ_c, D/a, 1+δ_ta, y_vir y Δ_vir contra z, más δ_c y
  Δ_vir relativos a ΛCDM.
- **Cosmología de fondo**: w (completa y a bajo z), Ω_de, Ω_m, E/E_ΛCDM y
  g = ρ_de/ρ_de0 contra 1+z.
- **Contraste de densidad**: δ_nl y δ_lin contra a para todos los modelos, y
  la comparación lineal/no lineal de uno solo (`modeloDelta`).
- **Halos**: dn/dM en 10¹⁴ h⁻¹M_⊙, dV/dz dΩ, dN/dz y N(<z) para M > 10¹³,
  10¹⁴ y 10¹⁵ h⁻¹M_⊙, N(<z) relativo a ΛCDM, dN/dz por bin de masa
  (`modeloHalos`) y una tabla con N(z<1) y N total.

La primera celda de código tiene las opciones (mismos nombres en los dos):

| Variable        | Por defecto | Efecto                                              |
|-----------------|-------------|-----------------------------------------------------|
| `exportar`      | `False`     | `True`: guarda cada figura en `graficas/`           |
| `formato`       | `"pdf"`     | solo Python: formato de exportación (`"png"`, `"svg"`…); Mathematica exporta PDF |
| `incluirFuturo` | `False`     | `True`: incluye a > 1 en las gráficas de cosmología |
| `zmaxHalos`     | `3`         | z máximo de las gráficas de dn/dM y dN/dz           |
| `excluirRel`    | `EdS`       | modelos omitidos en las gráficas relativas a ΛCDM   |
| `modelosTodos`  | 9 modelos   | carpeta → etiqueta de la leyenda (orden y nombres)  |

Las figuras quedan también en `figs` (p. ej. `figs["delta_c"]`), una
asociación en Mathematica y un diccionario de figuras de matplotlib en Python,
para reutilizarlas o exportarlas a mano. Para tener todos los paneles, los
datos se generan con `make modelos ARGS="--all"`.

## Física y método numérico

Se usa ln(a) como variable de tiempo, con fondo plano de materia + energía
oscura homogénea (sin radiación):

- No lineal: δ'' + ½(1 − 3wΩ_de)δ' − (4/3)δ'²/(1+δ) − (3/2)Ω_m δ(1+δ) = 0
- Lineal: δ'' + ½(1 − 3wΩ_de)δ' − (3/2)Ω_m δ = 0

Detalles:

- **Condición inicial** en a_i = 10⁻⁷: modo creciente, δ'_i = δ_i. La ecuación
  no lineal arranca con la corrección de segundo orden δ = δ_i + (17/21)δ_i².
  Con `--legacy-ic` se usa la condición de la versión anterior.
- **Colapso**: instante en que δ_nl alcanza el umbral (10⁸). Se localiza con
  Brent dentro del paso del integrador. Con `--singular-collapse` se extrapola
  a la singularidad usando 1+δ ∝ (ln a_c − ln a)⁻².
- **Búsqueda de δ_i**: método de Brent sobre ln a_c(δ_i) − ln a_c, partiendo de
  una estimación lineal. Cada redshift es independiente y se calcula en
  paralelo.
- **Turnaround**: máximo de R ∝ a(1+δ)^(−1/3), es decir, donde
  δ'/(1+δ) = 3. Se obtiene en la misma integración del colapso, refinado con
  Brent.
- **Virialización**: n = −(1+3w)ρ_de/ρ_cluster(ta),
  y_vir = (1 − n_c/2)/(2 + n_ta − 3n_c/2) y
  Δ_vir = (1+δ_ta)(a_c/a_ta)³/y_vir³.
- **Integrador**: Runge-Kutta Prince-Dormand 8(9) adaptativo de GSL, con
  tolerancia relativa 10⁻¹¹. Halos y volumen comóvil usan cuadratura adaptativa
  QAG de GSL; la integral en masa se hace en ln M.

## Estructura del código

```
include/
  numerics.hpp      integrador de EDOs (GSL), spline uniforme, Brent, cuadratura
  cosmology.hpp     interfaz CosmologyModel y todos los modelos, fábrica
  collapse.hpp      SphericalCollapse: δ_i, δ_c, turnaround, virialización
  halos.hpp         función de masa y número de halos
src/
  numerics.cpp
  cosmology.cpp       modelos analíticos (CPL, neDE, 2EXP) y fábrica
  numeric_models.cpp  modelos con w numérica (devgf, nonabelian, twoform)
  collapse.cpp
  halos.cpp
  main.cpp            línea de comandos y escritura de archivos
datos/              resultados guardados por modelo
graficas-SCM.nb     notebook de Mathematica que grafica datos/
graficas-SCM.ipynb  el mismo notebook en Python (numpy + matplotlib)
manual-modelos.md   guía para agregar un modelo nuevo
test/               notebooks de Mathematica y datos de comparación
```

### Agregar un modelo

1. Analítico: derivar de `CosmologyModel` e implementar `name()`,
   `description()`, `w(lna)` y `g(lna)`. Si g no tiene forma cerrada (o w es
   costosa de evaluar), derivar de `TabulatedWModel`, implementar
   `w_exact(lna)` y llamar a `tabulate(...)` en el constructor; w y g quedan
   como splines. Fijar `p0_` (densidades hoy).
2. Numérico: derivar de `NumericDEModel` e implementar `initial_state`, `rhs`
   y `observables`; llamar a `build()` al final del constructor.
3. Registrarlo en `available_models()` y `make_model()` (`src/cosmology.cpp`).

La guía completa, con un ejemplo que compila para cada caso, los requisitos
(dominio, hilos), cómo ajustar condiciones iniciales y cómo verificar el
modelo, está en [manual-modelos.md](manual-modelos.md).

## Validación

`make check` compara EdS con los valores analíticos: δ_c = (3/20)(12π)^(2/3),
1+δ_ta = (3π/4)², y_vir = 1/2 y Δ_vir = 18π². Coinciden con errores relativos
menores que 10⁻⁹.

## Cambios respecto a la versión 1.55

- Reestructuración en clases (`CosmologyModel`, `SphericalCollapse`,
  `HaloStats`), sin variables globales. El modelo se elige en tiempo de
  ejecución; ya no hace falta editar `modelSelect.cpp` ni recompilar.
- El integrador RKF45 y la librería de splines propios se sustituyen por GSL.
  La búsqueda lineal de δ_i se sustituye por Brent, y el turnaround se calcula
  en una sola integración en lugar de un barrido. Un modelo completo tarda
  ~0.1 s; la versión anterior tardaba ~74 s en ΛCDM.
- Errores corregidos:
  - Las segundas derivadas de los splines se liberaban justo después de
    calcularse, así que la interpolación usaba memoria sin inicializar.
  - La columna δ_i de `datos-scm-parameters.dat` mostraba un valor extrapolado
    en lugar del δ_i real.
  - a_ta y δ_ta se evaluaban en puntos distintos.
  - El fondo de los modelos numéricos se integraba con tolerancia absoluta
    1.5×10⁻⁸, insuficiente para variables iniciales de ~10⁻¹⁹. El error llegaba
    a Δw ≈ 0.03 en devgf y ≈ 0.005 en 2-formas.
  - Nunca se verificaba el código de error del integrador.
  - Halos: γ(M) usaba logaritmo natural en lugar de log₁₀. (c/H0)³ estaba en
    Mpc³ mientras las masas y densidades estaban en unidades con h, lo que
    inflaba los conteos en ~h⁻³. ρ_m0 era una constante fija en lugar de
    Ω_m ρ_crit de cada modelo. Faltaba la integral en redshift del número de
    halos.
- La condición inicial por defecto es ahora el modo creciente; la anterior
  sigue disponible con `--legacy-ic`. δ_c, D/a, 1+δ_ta, y_vir y Δ_vir no
  dependen de esa elección (salvo diferencias de ~10⁻⁶); δ_i sí.
- Los datos guardados en `datos/` se generaron con versiones anteriores del
  código. Para ΛCDM, 1+δ_ta, y_vir y Δ_vir de esos archivos corresponden a una
  fórmula de virialización distinta de la del código 1.55. Conviene
  regenerarlos.
