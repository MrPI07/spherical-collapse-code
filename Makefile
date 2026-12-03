# SCM — Modelo de colapso esférico
#
#   make                 compila ./main
#   make run MODEL=EdS ARGS="--all"
#   make modelos ARGS="--halos"   corre los 9 modelos, cada uno en datos/<carpeta>/
#   make check           prueba rápida contra los valores analíticos de EdS
#   make clean           borra build/ y ./main
#
# Variables útiles:
#   OPENMP=0             compila sin OpenMP (un solo hilo)
#   OPT="-O2"            cambia la optimización (por defecto -O3 -march=native)
#   MODELOS="LCDM:LCDM devgf:ESCVG"   subconjunto de modelos (nombre:carpeta)
#   RUN="ruta/al/main"   ejecutable usado por run/modelos/check. Si ./main no
#                        tiene permiso de ejecución (p. ej. unidad NTFS), se
#                        copia solo a $TMPDIR (o /tmp) y se ejecuta desde allí.

CXX    ?= g++
OPENMP ?= 1
OPT    ?= -O3 -march=native
RUN    ?= ./main

# Fragmento de shell que deja en $$exe el ejecutable a usar.
EXEC = exe="$(RUN)"; \
	if [ "$$exe" = "./main" ] && [ ! -x ./main ]; then \
	  exe="$${TMPDIR:-/tmp}/scm-main-$$(id -u)"; \
	  cp ./main "$$exe" && chmod +x "$$exe" || exit 1; \
	  echo "(./main no es ejecutable en esta unidad; se usa la copia $$exe)"; \
	fi

MODELOS ?= EdS:EdS LCDM:LCDM CPL:CPL CPLF:CPLF neDE:neDE 2EXP:2EXP \
           devgf:ESCVG nonabelian:NonAbelian twoform:2FORM

GSL_CFLAGS := $(shell gsl-config --cflags 2>/dev/null)
GSL_LIBS   := $(shell gsl-config --libs 2>/dev/null || echo -lgsl -lgslcblas -lm)

override CXXFLAGS += -std=c++17 $(OPT) -Wall -Wextra -Wpedantic -Iinclude $(GSL_CFLAGS) -MMD -MP
override LDLIBS   += $(GSL_LIBS)

ifeq ($(OPENMP),1)
override CXXFLAGS += -fopenmp
override LDFLAGS  += -fopenmp
else
override CXXFLAGS += -Wno-unknown-pragmas
endif

SRC := $(wildcard src/*.cpp)
OBJ := $(SRC:src/%.cpp=build/%.o)
BIN := main

MODEL ?= LCDM
ARGS  ?=

.PHONY: all comp run modelos check clean help

all: $(BIN)

comp: all  # nombre usado en versiones anteriores

$(BIN): $(OBJ)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)

build/%.o: src/%.cpp | build
	$(CXX) $(CXXFLAGS) -c -o $@ $<

build:
	mkdir -p build

run: $(BIN)
	@$(EXEC); "$$exe" $(MODEL) $(ARGS)

modelos: $(BIN)
	@$(EXEC); \
	for p in $(MODELOS); do \
	  m=$${p%%:*}; d=$${p##*:}; \
	  echo "=================== $$m -> datos/$$d ==================="; \
	  "$$exe" "$$m" -q -o "datos/$$d" $(ARGS) || exit 1; \
	done

# EdS: δ_c = (3/20)(12π)^(2/3) = 1.686470, 1+δ_ta = (3π/4)^2 = 5.551652,
#      y_vir = 1/2, Δ_vir = 18π^2 = 177.6529 (colapso extrapolado a la singularidad).
check: $(BIN)
	@mkdir -p build/check
	@$(EXEC); "$$exe" EdS --singular-collapse --zmax 1 -q -o build/check > build/check/log.txt 2>&1
	@LC_ALL=C awk 'NR==1 { \
	  e1 = $$3/1.686470199841 - 1; e2 = $$5/5.551652475612 - 1; e3 = $$6/0.5 - 1; e4 = $$7/177.6528792919 - 1; \
	  printf "  δ_c     = %.10f  (error relativo % .1e)\n", $$3, e1; \
	  printf "  1+δ_ta  = %.10f  (error relativo % .1e)\n", $$5, e2; \
	  printf "  y_vir   = %.10f  (error relativo % .1e)\n", $$6, e3; \
	  printf "  Δ_vir   = %.10f  (error relativo % .1e)\n", $$7, e4; \
	  tol = 1e-8; ok = (e1*e1 < tol*tol && e2*e2 < tol*tol && e3*e3 < tol*tol && e4*e4 < tol*tol); \
	  print (ok ? "check: OK" : "check: FALLÓ"); exit !ok }' build/check/datos-scm-parameters.dat

clean:
	rm -rf build $(BIN)

help:
	@sed -n "3,17p" Makefile

-include $(OBJ:.o=.d)
