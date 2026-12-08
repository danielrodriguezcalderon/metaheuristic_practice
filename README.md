# Metaheurísticas para el Problema del Cubrimiento (SCP)

Práctica de la asignatura **Técnicas Avanzadas en Optimización** del Máster en Ingeniería Matemática de la Universidad Complutense de Madrid (curso 2026–2027).

Autores **Daniel Rodríguez Calderón** ([@danielrodriguezcalderon](https://github.com/danielrodriguezcalderon)) y **Javier Cabrera Torres** ([@Javier-Cabrera-Torres](https://github.com/Javier-Cabrera-Torres)).

Se implementan en Fortran heurísticas clásicas y metaheurísticas para el problema de cubrimiento de mínimo coste y se comparan sobre las 30 instancias de la práctica.

## El problema

Dada una matriz binaria $A \in \{0,1\}^{m \times n}$ y unos costes $c_j > 0$, se busca el conjunto de columnas de menor coste que cubre todas las filas,

$$
\min \; z(x) = \sum_{j=1}^{n} c_j x_j
\quad \text{s.a.} \quad
\sum_{j=1}^{n} a_{ij} x_j \geq 1 \;\; \forall i,
\qquad x \in \{0,1\}^n .
$$

## Contenido del repositorio

| Fichero | Descripción |
|---|---|
| `codes/P1.f90` | Heurísticas clásicas (Práctica 1) |
| `codes/PM.f90` | Constructivo por escasez y metaheurísticas |
| `codes/PM03.sol`, `codes/PM19.sol` | Salida completa de `PM.f90` para SCP03 y SCP19 |
| `codes/L-P1.sol`, `codes/L-PM.sol` | Resumen de resultados en las 30 instancias |

### Métodos de `P1.f90`

- Voraces por columnas **G1var** (máxima cobertura nueva) y **G2var** (máxima cobertura nueva por unidad de coste).
- Voraces por filas **G1row** (menor coste) y **G2row** (menor coste por cobertura nueva), eligiendo en cada paso la fila descubierta con menos alternativas.
- Sus versiones con eliminación de columnas redundantes (**+R**) y con búsqueda local (**+LS**).
- Heurística lagrangiana (**HLagr**) y cota inferior dual (**Cinf**).

### Métodos de `PM.f90`

- **Scarcity+R**, constructivo voraz que pondera cada fila descubierta por su escasez $d_i^{-\beta}$, siendo $d_i$ el número de columnas que la cubren, seguido de la eliminación de redundantes.
- **Scarcity+R+LS**, con una búsqueda local de dos entornos (retirada y reparación, inserción y poda).
- **Búsqueda tabú**, con memoria a corto y largo plazo y criterio de aspiración.
- **GRASP reactivo**, que ajusta durante la búsqueda el nivel de aleatorización de la lista restringida de candidatos.
- **Algoritmo genético Beta–Gamma**, en el que cada individuo lleva su propio $\beta$. Los individuos se enfrentan en duelos 1 contra 1, los ganadores se cruzan con cruce uniforme y el $\beta$ de cada hijo se obtiene de una distribución Gamma centrada en el de sus padres.
- **GVNS**, búsqueda en entorno variable general con perturbaciones de intensidad creciente.
- **Heurística lagrangiana**, que se usa como referencia para calcular las brechas.

## Compilación y ejecución

Se necesita un compilador de Fortran 90, por ejemplo `gfortran`.

Las instancias `SCP01.dat`, …, `SCP30.dat` son material de la asignatura y no se incluyen en el repositorio. Deben copiarse en la carpeta `codes/`. La instancia que se resuelve se elige con el parámetro `data_file` al comienzo del programa principal de cada código.

### `P1.f90`

```bash
cd codes
gfortran -O2 P1.f90 -o P1
./P1
```

Los resultados se escriben en `P1.sol`.

### `PM.f90`

El algoritmo genético utiliza el generador de la distribución Gamma `gamdev` de *Numerical Recipes in Fortran 90*, proporcionado en la asignatura. Por la licencia de *Numerical Recipes*, esos ficheros no se incluyen en el repositorio. Para compilar `PM.f90` hay que copiar en `codes/` los ficheros `Modulos.f90` y `nr_gamma.f90` de la biblioteca de la asignatura.

```bash
cd codes
gfortran -O2 -fwrapv Modulos.f90 nr_gamma.f90 PM.f90 -o PM
./PM 60
```

- El argumento es el tiempo máximo de CPU, en segundos, de cada metaheurística.
- La opción `-fwrapv` es necesaria para el generador de números aleatorios de *Numerical Recipes*.
- Los resultados se escriben en el fichero indicado por `sol_file` y en `PM_resumen.csv`.
- Además, para cada método se escribe un fichero de traza `PM_<método>_r1.csv` con la evolución de las evaluaciones, el tiempo de CPU, el coste de cada candidata y el mejor coste registrado.

## Resultados

Ejecución con semilla 19019 y 60 s de CPU por metaheurística en las 30 instancias. La brecha se calcula respecto al coste de la solución de la heurística lagrangiana de `PM.f90`, que obtiene el mejor cubrimiento en todas las instancias.

| Método | Código | Brecha media | Mejor metaheurística en | Mejor de todos los métodos en |
|---|---|---|---|---|
| Scarcity+R | `PM.f90` | 6,19 % | | |
| Scarcity+R+LS | `PM.f90` | 5,81 % | | |
| Búsqueda tabú | `PM.f90` | 4,85 % | 2 instancias | |
| GRASP reactivo | `PM.f90` | 5,43 % | | |
| **Algoritmo genético Beta–Gamma** | `PM.f90` | **4,37 %** | **28 instancias** | 7 instancias |
| GVNS | `PM.f90` | 5,61 % | | |
| G1var + LS | `P1.f90` | 3,36 % | | 23 instancias |

El algoritmo genético es la mejor metaheurística en 28 de las 30 instancias. Sin embargo, la combinación G1var + LS de `P1.f90` obtiene el mejor resultado en 23 instancias, ya que construye soluciones con pocas columnas que cubren muchas filas, una estructura a la que no llegan las reglas que dividen entre el coste. El análisis completo de los métodos y de los resultados se encuentra en la memoria de la práctica.

### Generar la distribución Gamma sin *Numerical Recipes*

Para no depender de `gamdev`, basta con sustituirlo por un generador propio. Para $k$ entero, una variable $\operatorname{Gamma}(k,1)$ es la suma de $k$ exponenciales independientes de media 1, por lo que puede obtenerse a partir de $k$ uniformes $U_1,\dots,U_k$ en $(0,1)$ como

$$
G = -\sum_{i=1}^{k} \ln U_i .
$$

Con este cambio los resultados son estadísticamente equivalentes, aunque no coinciden cifra a cifra con los de la memoria, ya que cambian los números aleatorios.

## Licencia

El código propio se publica bajo la licencia CC0 1.0 (ver `LICENSE`). Los ficheros de *Numerical Recipes* no están cubiertos por esta licencia y no forman parte del repositorio.
