# Variables a ponderar por población

**Regla general.** Se pondera por población toda variable que describe una *condición* en cada celda
(temperatura, humedad, precipitación, probabilidades, R0) cuando se quiere un valor único para la comuna
o región que represente lo que experimenta la población. Las *cantidades* que se suman (población, casos)
no se ponderan, y las variables categóricas no se promedian.

Fórmula, para cada (año, semana epidemiológica), usando solo las celdas con `population > 0` (33 celdas):

    x_pw = Σ_i (population_i · x_i) / Σ_i population_i

La población es fija (manzanas censales, campo `n_per`), la misma para todas las semanas y años.
Si una celda no tiene dato para una variable en una semana, se excluye de numerador y denominador.

## A. Clima ERA5-Land (entradas del modelo Q1) — SÍ ponderar

| Variable  | Qué es                                                        | Unidad          | Uso en Q1                       |
|-----------|---------------------------------------------------------------|-----------------|---------------------------------|
| `tmean_c` | media semanal de la temperatura media diaria a 2 m            | °C              | sí, + rezagos 1/2/4 y media móvil 4 |
| `tmin_c`  | mínimo semanal de la temperatura **media diaria** (no la mínima horaria) | °C   | sí (semana actual)              |
| `tmax_c`  | máximo semanal de la temperatura **media diaria** (no la máxima horaria) | °C   | sí (semana actual)              |
| `rh_mean` | media semanal de la humedad relativa media diaria             | %               | sí, + rezagos 1/2/4 y media móvil 4 |
| `rh_min`  | mínimo semanal de la HR media diaria                          | %               | se pondera, no entra al modelo  |
| `rh_max`  | máximo semanal de la HR media diaria                          | %               | se pondera, no entra al modelo  |
| `tp_sum`  | precipitación total semanal (días UTC)                        | **metros** (×1000 = mm) | sí, + rezagos 1/2/4 y media móvil 4 |

En el código estas variables están en `CLIMATE_VARS`; las ponderadas llevan prefijo `pw_` (p. ej. `pw_tmean_c`).

## B. Salidas de los modelos, al resumirlas a nivel comunal — SÍ ponderar

| Variable          | Archivo                              | Qué es                                   |
|-------------------|--------------------------------------|------------------------------------------|
| `p_vector`        | `vector_suitability_arica_{año}`     | P(presencia de *Ae. aegypti*) (Q1)       |
| `R0`              | `R0_arica_{año}`                     | número reproductivo básico (Q2)          |
| `p_any_secondary` | `R0_arica_{año}`                     | P(≥ 1 caso secundario) (Q2)              |
| `p_outbreak`      | `R0_arica_{año}`                     | P(brote sostenido) (Q2)                  |

Importante: las variables no lineales como R0 se calculan **por celda** (con la temperatura de la celda) y
**después** se ponderan. No calcular R0 a partir de la temperatura ya ponderada.

## C. NO ponderar

| Variable                          | Qué hacer                                                            |
|-----------------------------------|----------------------------------------------------------------------|
| `population`                      | sumar (población total)                                              |
| casos (confirmados, importados)   | sumar                                                                |
| `*_lag1`, `*_lag2`, `*_lag4`, `*_roll4` | no se ponderan aparte: se calculan **sobre la serie ya ponderada**, dentro de cada año |
| `alt_min`, `alt_mean`, `alt_max`  | estáticas; se usan por celda (máscara: `alt_min > 2900 m` ⇒ `p_vector = 0`), no se agregan |
| `koppen_fin`                      | categórica: no se promedia (si hace falta, usar la clase de la mayor parte de la población) |
| `ew_sin`, `ew_cos`                | dependen solo de la semana; no se ponderan                           |
| `grid_id`, `year`, `epiweek`, `geometry` | claves / geometría                                            |
