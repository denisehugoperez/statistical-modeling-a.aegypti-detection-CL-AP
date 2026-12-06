## Filtro automático vigente — 01/12/2026

Esta decisión sustituye las listas manuales y la exclusión histórica del nivel
de vegetación. Los dos notebooks usan la misma fuente salvo el título y
`VERSION_PREDICTORES`; ambos dejan `INTERPRETAR` en False hasta revisar modelos nuevos.

1. En 4.2 se mantienen los seis representantes ambientales por menor AIC válido.
   Se añaden intercepto + population e intercepto + seno + coseno mediante
   `select_domain_representatives(..., include_independents=True)`, reutilizando
   `fit_multistart_truncated`. Estacionalidad es una unidad, no un dominio nuevo.
   Seno/coseno aportan dos coeficientes: k=3 en Poisson y k=4 en NB, incluido alpha.
2. En 4.4 se conservan matriz y pares del EDA, sin redondear ni usar la respuesta
   para filtrar. Spearman equivale a correlacionar rangos promedio de empates.
   `UMBRAL_SPEARMAN=0.7` es independiente de AIC_TIE_ATOL y TOL_LLF_NUMERICA.
3. `filtrar_correlacion` en 4.5 ordena conflictos con |rho| >= 0.7 de mayor a menor;
   empates del recorrido siguen las posiciones originales. Recorrer una vez:
   si una unidad salió, omitir el par; si ambas siguen, conservar menor AIC válido.
   Una candidata frente a seno/coseno compite con el AIC conjunto; al perder el
   bloque salen ambos términos. No recuperar variables ni segundos representantes.
4. Empate AIC, AIC requerido inválido, Spearman indefinido, pares de otra muestra,
   dominio pendiente o conflicto interno seno/coseno dejan esa rama pendiente.
   Se distingue lista provisional de habilitada; solo esta última pasa a stepwise.
   Las ramas resueltas continúan sin convertir otras advertencias numéricas en
   bloqueos nuevos. Se comprueban pares finales, bloque completo y pertenencia.
5. `stepwise_truncated(..., selection_units=...)` agrega/retira unidades enteras,
   desde solo intercepto, con multistart y descenso de AIC estrictamente >2.
   Sin ese argumento conserva las llamadas anteriores de una columna por unidad.
   Los ajustes y predicciones reciben columnas reales; el historial identifica
   `unidad`, `columnas_movimiento`, operación, AIC y todos los intentos.
6. En 5.4 se revisan los modelos nuevos y en 5.5 Denise autoriza interpretar cada
   rama. Reejecutar el filtro borra modelos y permisos anteriores del kernel.

Productos añadidos por versión/modelo: `intentos_comparacion_{modelo}.csv` y
`decisiones_filtro_spearman_{modelo}.csv`. Este último registra orden, par,
correlación con signo/absoluta, unidades, AIC, ganador/perdedor, motivo y estado.
`sintesis_revision_ramas.csv` conserva listas de entrada, provisional y habilitada,
unidades, estado e incidencias numéricas separadas de las del filtro.
Los destinos provienen de `MODELING_TABLES` y `MODELING_FILTER_DECISIONS`.
No se borran CSV ni figuras históricas al implementar este cambio.

El algoritmo es secuencial y depende del orden; no maximiza el conjunto conservado
ni demuestra ausencia de toda multicolinealidad. Los AIC individuales no predicen
necesariamente las comparaciones condicionadas del stepwise. NB1/NB2 siguen como
exploración: AIC en el borde e inferencia postselección mantienen sus limitaciones.

Fundamento: Dormann, C. F., et al. (2013). *Collinearity: a review of methods to
deal with it and a simulation study evaluating their performance*. Ecography,
36(1), 27–46. [DOI](https://doi.org/10.1111/j.1600-0587.2012.07348.x),
[texto completo](https://www.biometrie.uni-freiburg.de/mitarbeiter/dormann/dormann2013ecography.pdf).
Se verificaron p. 33 y pp. 42–44: selección univariada, interpretación y relaciones
monótonas. Spearman, el corte inclusivo, AIC truncado, orden y bloque son una
adaptación propia; no una validación específica de n=24 ni de NB truncadas.

Verificación: 45 pruebas sintéticas y análisis estático. No se ejecutaron
notebooks, modelos de tesis ni exportaciones científicas. Para ejecutar, reiniciar
kernel; disponer de EDA sección 8 vigente; correr 1–4.5, revisar incidencias;
seguir con ramas resueltas hasta 5.4; autorizar por rama en 5.5 antes de 6–7.

> Limpieza del 01/12/2026: por decisión de Denise se eliminaron definitivamente
> los outputs históricos de modelamiento y los archivos Spearman anteriores.
> No se conservan el directorio de recuperación ni el ZIP histórico. Los productos
> actuales se generarán en sus carpetas por versión al ejecutar el pipeline.

> Actualización del 01/12/2026 — versiones comparables
>
> Los notebooks activos son `notebooks/04_modeling/modeling_popw.ipynb` y
> `notebooks/04_modeling/modeling_raw.ipynb`. La especificación anterior describe
> el procedimiento común; las rutas antiguas `outputs/.../modeling/` son históricas.

## Adaptación mínima popw/raw

- Ambas leen el panel integrado existente, con la misma respuesta y muestra positiva.
- `candidate_columns(columns, version='popw')` y `get_domains(version='popw')`
  seleccionan exactamente los mismos dominios/rezagos con nombres de esa versión.
  `DOMAINS` sigue siendo popw; el orden de candidatas sigue el del panel.
- Raw usa directamente las columnas originales: `tmin_c_lag_4`, por ejemplo,
  corresponde a `tmin_c_lag_4_popw`. Altitud, población y seno/coseno son comunes.
  Son 58 candidatas de dominios y tres independientes en cada versión.
- `VERSION_PREDICTORES` se define solo en sección 2. Después se configuran rutas,
  dominios, matrices y casos de perfil. No cambian verosimilitudes ni ajustes.
- El bloque autónomo 8 del EDA exporta los cuatro archivos Spearman popw
  históricos y cuatro raw, sin nuevas figuras. Puede ejecutarse desde kernel
  nuevo, evitando el bloque inicial que borra salidas del EDA.
- Rutas: tablas `outputs/tables/modeling_{version}/`, figuras
  `outputs/figures/modeling_{version}/`. Entradas Spearman en `outputs/tables/eda/`:
  `spearman_modelamiento.csv` para popw y `spearman_modelamiento_raw.csv` para raw,
  con sus correspondientes `_pares.csv`, `_identificadores.csv` y `_trazabilidad.json`.
- La identidad de entrada se conserva en `version_predictores.json`: versión,
  fuente, filas, columnas/orden, huella común de claves/respuesta y huella de
  respuesta/predictores. Estas identifican comparabilidad; no cambian los modelos.
- Ambas versiones calculan `CANDIDATAS_APROBADAS` automáticamente mediante el
  filtro vigente; no hay exclusiones manuales de dominio. Las autorizaciones de
  interpretación comienzan en False y no se heredan de modelos anteriores.
- Se conservaron sensibilidad al máximo, historial y marca de extrapolación.
  El análisis sin el máximo tiene otra muestra: su AIC no se compara con el de
  la muestra completa. No se añade selección automática de una versión ganadora.

Orden manual: EDA **solo exportación 8** → cada notebook hasta **4.5** →
revisión del filtro y ramas pendientes → stepwise y revisión final → autorización **5.5**
antes de 6–7. Las salidas raw están limpias; las conservadas en popw son
históricas y no acreditan productos regenerados en las nuevas carpetas.
La adaptación se comprobó con pruebas sintéticas y metadatos del esquema,
sin leer observaciones, ejecutar notebooks ni regenerar productos reales.

# Modelamiento por dominios — actualización del 30/11/2026

Estado: implementación preparada. No se ejecutaron notebooks, celdas, ajustes
reales ni scripts del pipeline en esta actualización. La corrección NB1 se
validó evaluando únicamente fórmulas con entradas sintéticas; los resultados
del pipeline quedan pendientes de ejecución manual.

Verificación realizada: JSON conforme a nbformat, sintaxis AST de todas las
celdas y `src/modeling.py`, imports/referencias y guardas de aprobación. La
configuración literal contiene 61 nombres únicos, presentes en el esquema del
pie parquet y la trazabilidad del EDA; no se leyeron observaciones para analizar.
Se conservan muestra, dominios y fórmulas vigentes; se amplían perfiles y revisión final por rama. Tamaños/fechas de parquets y productos existentes,
y huellas de EDA/rutas/utilidades permanecieron iguales antes y después.
Estas comprobaciones no validan convergencia, representantes ni resultados.

## Procedimiento vigente

`notebooks/04_modeling/modeling_popw.ipynb` conserva su estructura, diagnósticos y
figuras. Consume `ANALYTICAL_GRID_WEEK_LAGS_ROLLS_POPW_PATH` y las matrices
`spearman_modelamiento*` existentes en `EDA_TABLES`. No modifica preparación,
integración, EDA, parquets ni LaTeX. No crea un panel analítico nuevo.

La muestra común contiene únicamente `vector_findings > 0`, por celda–semana.
Se verifican claves, duplicados, tipos, año, semanas, respuesta y covariables.
Los antecedentes guardados (24 positivos, 7 celdas, 18 semanas) se contrastarán
al ejecutar; una diferencia detiene para revisión, sin asumir cifras nuevas.
Nulos, infinitos o constantes se documentan y detienen, sin imputación ni
eliminación silenciosa. Se guardan identificadores/respuesta y huella de muestra.

La configuración `DOMAINS` de `src/modeling.py` contiene:

| Dominio | Bases | Opciones |
|---|---|---:|
| Temperatura | tmean_c, tmin_c, tmax_c | 15 |
| Humedad | rh_mean, rh_min, rh_max | 15 |
| Precipitación | tp_sum | 5 |
| Nivel de vegetación | ndvi_mean, ndvi_min, ndvi_max | 15 |
| Variabilidad de vegetación | ndvi_std | 5 |
| Altitud | elevation_min, elevation_mean, elevation_max | 3 |

Cada base ambiental tiene contemporánea, lag 1, lag 2, lag 4 y rolling_mean_4,
exclusivamente popw. `population`, `epiweek_sin` y `epiweek_cos` son candidatas
independientes, opcionales y sin representante común estacional: total 61.
Se verifica la configuración sin duplicados contra el esquema real.

Se estandarizan todas las X en la muestra positiva con ddof=0 antes de los
ajustes individuales, conservando media, sd y unidad. Y y claves no se
estandarizan. No se bloquea por el rango global de las 61 candidatas.

Cada familia Poisson+, NB1+ y NB2+ ajusta solo intercepto y una candidata por opción
de cada dominio y elige el menor AIC válido dentro de ese dominio. No se exige
mejora >2 en esta etapa. Empates con tolerancia absoluta de AIC 1e-6 (rtol=0)
o dominios sin ajuste válido requieren revisión. La tolerancia detecta igualdad
numérica; no es un criterio adicional de selección. Hasta nueve candidatas
quedan disponibles por rama, sin forzar representantes idénticos entre familias.

`fit_truncated` extrae la lógica antes anidada en `stepwise_truncated` y la
comparte con `select_domain_representatives`: misma muestra y orden, rango del
diseño efectivamente ajustado, convergencia, parámetros, covarianza, alpha NB y
medias válidas. Se conserva BFGS, maxiter=1000, enlace log y truncation=0.
NB1 usa p=1 y NB2 p=2; alpha se estima por ML y cuenta en el AIC junto al
intercepto y beta. Se registran también rechazos y advertencias.

### Corrección numérica local de NB1

Se inspeccionó la instalación real de statsmodels 0.14.6. Su gradiente truncado
no conserva p=1, su verosimilitud puede perder precisión en log(1-P0) y su media
positiva NB1 utiliza una probabilidad de cero incorrecta. `_TruncatedNB1`
implementa coherentemente la misma NB1 truncada en cero, sin cambiar la
instalación: log_P0=-(mu/alpha)*log1p(alpha), probabilidad positiva
-expm1(log_P0) y media positiva mu/probabilidad positiva.

La PMF se evalúa con un producto finito equivalente, evitando diferencias entre
gammaln casi iguales y cancelaciones de logaritmos cuando mu es diminuta.
`exprel` y series locales conservan precisión del gradiente; no recortan
probabilidades. BFGS optimiza beta y log(alpha), sin límites estadísticos
arbitrarios. La Hessiana numérica heredada utiliza estas mismas coordenadas.
Al devolver el resultado, alpha=exp(tau) y la covarianza se transforma como
J V J^T con J=diag(1,...,1,alpha), incluidas covarianzas cruzadas. `params`, SE,
`cov_params`, AIC y predicciones mantienen la interfaz natural en escala alpha.
Los detalles `mle_retvals` permanecen en coordenadas del optimizador, señaladas
en `mle_settings['parametrizacion_optimizacion']`.

Se mantiene el modelo log(mu)=X beta, Var(Y|X)=mu+alpha*mu, truncamiento en cero,
el algoritmo BFGS y todos los controles de validación. Las medias subyacente y
positiva, probabilidades y varianza funcionan también con exog nuevo. Poisson,
NB2, dominios, stepwise, muestra y revisión manual permanecen intactos.

Ocho pruebas reproducibles en `tests/test_nb1_truncated.py` evaluaron fórmulas
sin leer datos de tesis ni llamar al optimizador: referencia independiente NB1
con Decimal (80 dígitos), diferencias finitas, probabilidades normalizadas,
momentos, exog nuevo, alpha pequeña/grande y transformación de covarianza.
El optimizador se sustituyó por un resultado artificial conocido solo para
comprobar la interfaz de parámetros/SE/covarianza/AIC. Errores absolutos máximos
observados: log-probabilidades 1.14e-13; gradiente natural 2.46e-8; gradiente
en log(alpha) 9.11e-10. Comando: `python -m unittest discover -s tests -p test_nb1_truncated.py -v`.

Los llf=+inf y AIC=-inf anteriores son fallos numéricos, no resultados válidos.
Los CSV históricos se conservan hasta la reejecución manual; esta edición solo
limpia salidas incrustadas invalidadas. Reiniciar el kernel y ejecutar 1–4.5,
manteniendo la pausa manual. Las pruebas sintéticas no garantizan convergencia
ni identificabilidad sobre los datos reales.

## Ejecución manual y decisiones pendientes

1. Reiniciar kernel. Si faltan las correlaciones vigentes, ejecutar solo EDA
   sección 8; no requiere recalcular figuras del EDA.
2. Ejecutar 1–4.5 en cada versión: escala propia, comparaciones, perfiles,
   Spearman y filtro automático. Revisar auditoría y síntesis.
3. Las ramas pendientes por dominio sin representante, empate, AIC inválido o
   correlación incompatible permanecen pausadas. No elegir representantes por
   orden ni excluir automáticamente nivel de vegetación NB1-popw.
4. Ejecutar 5–5.4: stepwise de ramas resueltas con bloque estacional inseparable,
   historial por inicio y revisión de los modelos finales nuevos.
5. Completar `INTERPRETAR` en 5.5, por rama, y después ejecutar 6–7. Pasar el
   filtro o tener convergencia no autoriza interpretación automáticamente.

NB1/NB2 continúan como exploración. La mejora estricta AIC >2 no es la tolerancia
para desempates de representantes ni el umbral de correlación 0.7.

## Tolerancia, perfiles y revisión final

`src.modeling.TOL_LLF_NUMERICA = 1e-3` es la única tolerancia técnica para
comparaciones de ln-verosimilitud **total**, no dividida por n. los resúmenes
conservan la diferencia cruda y registran incidencia si la superioridad excede
la tolerancia; una diferencia menor no convierte un ajuste inválido en válido.
Se aplica a perfil frente a mejor libre conocido, mejor finito frente a mejor
válido y D negativo (se compara 0 frente a D). Dentro de tolerancia no se bloquea
solo por esa comparación. Se conservan advertencias, rechazos, covarianza ausente
e información degenerada; ningún ajuste inválido pasa a válido.
No se usa para empates de representantes (AIC atol=1e-6, rtol=0), mejora AIC >2,
aprobar candidatas, decidir identificación ni cambiar resultados. No hay una
equivalencia universal entre diferencias de AIC y llf: depende también de k.
Los antecedentes de diferencias pequeñas suministrados por Denise no se
introdujeron como resultados fijos ni constantes de los cálculos.

`profile_nb_intercept` implementa el algoritmo común de NB1/NB2. Fija b, reoptimiza pendientes y ln(alpha), reconstruye
el vector completo sin una constante libre adicional y crea un modelo por
inicio. NB1 usa su implementación estable local. NB2 conserva la verosimilitud
instalada de statsmodels 0.14.6 y evalúa en beta/alpha aplicando al gradiente libre
la cadena d ell/d ln(alpha)=alpha*d ell/d alpha. No se modifica su verosimilitud.
El diagnóstico de información de los ajustes **libres** mantiene sus coordenadas
reales: NB1 beta/ln(alpha), NB2 beta/alpha y Poisson beta. No se confunden estas
coordenadas con las de los perfiles restringidos.

Se añade `tmin_c_popw` a los ocho casos NB1 previos; NB2 contrasta los mismos
nueve casos, incluido solo intercepto. La grilla base [-30,10], 25 puntos,
incluye interceptos encontrados y extensiones 10 por debajo/2 por encima si
corresponde. Se registran grillas, todos los inicios, gradiente, parámetros,
convergencia, advertencias y mejor punto convergido/finito por separado.
Solo intercepto usa Brent para ln(alpha); con pendientes usa BFGS. No se exige
la covarianza del modelo completo para el problema restringido. Los rangos son
exploraciones, no IC ni límites estadísticos; un máximo interior en esta grilla
no demuestra ausencia de borde. Superar al libre genera una incidencia sujeta
a tolerancia, sin afirmar automáticamente un error ni un máximo global.

La log-serie constante sigue siendo referencia descriptiva. En NB1 con alpha
fijo y mu→0, la media positiva tiende a alpha/ln(1+alpha). En NB2 con covariables
el límite puede conservar efectos mediante alpha*mu_i; estar lejos de la
log-serie constante no demuestra ausencia de borde. Se dice «proximidad a la
referencia», nunca «borde confirmado» por esa sola comparación. No se añaden
umbrales inferenciales ni de parámetros extremos.

**5.4** reutiliza todos los inicios del movimiento que produjo el modelo final;
compara llf, parámetros y predicciones contra el retenido, preservando también
soluciones peores. Sus matrices de información observada, autovalores, condición,
covarianza y SE se muestran antes de cualquier aprobación inferencial. Para
NB1/NB2 reoptimiza el perfil final y registra rango y extremos potencialmente
no resueltos. Una diagonal positiva no demuestra validez de toda una covarianza;
convergencia no es identificación, e información definida positiva no prueba
identificación global. Variación entre todos los inicios no se equipara con
inestabilidad del mejor máximo: distinguir soluciones peores, mesetas y
repetición del mejor punto sigue siendo revisión humana.

**5.5** mantiene una única autorización manual `INTERPRETAR` por rama,
inicialmente False en ambas versiones. El resultado automático de 4.5 no
constituye autorización. Las secciones 6–7 producen resultados interpretativos
solo para las ramas autorizadas; las demás conservan los diagnósticos de 5.4.

## Productos previstos y qué compartir

Los productos se generan solo durante la ejecución manual. Tablas en
`MODELING_TABLES[VERSION_PREDICTORES]` y figuras en `MODELING_FIGURES[VERSION_PREDICTORES]`:

- 3: `parametros_estandarizacion.csv` y `muestra_ajuste.csv`.
- 4.1–4.2: `referencia_logserie.csv`, `candidatas_dominios_{modelo}.csv`,
  `intentos_comparacion_{modelo}.csv`, `representantes_{modelo}.csv` y `distancia_limite_NB1.csv`.
- 4.3–4.4: `perfiles_{modelo}.csv` y PDF NB1/NB2, matrices
  `spearman_representantes_{modelo}.csv` y `pares_representantes_{modelo}.csv`.
- 4.5: `decisiones_filtro_spearman_{modelo}.csv` y `sintesis_revision_ramas.csv`,
  con listas, unidades, estado e incidencias. `version_predictores.json` identifica
  las entradas y la misma muestra; no es una aprobación de modelos.
- 5: `stepwise_{modelo}.csv` y `fallos_{modelo}.csv`, incluyendo unidades,
  columnas reales, todos los inicios y la última ronda sin mejora.
- 5.4: `revision_modelos_finales.csv`, `perfil_final_{modelo}.csv` y PDF NB1/NB2.
- Tras autorizar 5.5: `coeficientes_IRR_{modelo}.csv`, `alpha_NB.csv`, `diagnosticos.csv`,
  figuras `residuos_{modelo}.pdf` y `observados_estimados_{modelo}.pdf`,
  `sensibilidad_maximo.csv`, `comparacion_modelos.csv` y `medias_subyacentes_regionales.parquet`.
  Este último conserva nombre histórico pero contiene filas celda–semana/modelo,
  con `dentro_rango_muestra`; no agrega regionalmente.

Compartir primero auditoría del filtro, síntesis, comparaciones y representantes
para revisar ramas pendientes. Después compartir historial, fallos, revisión y
perfiles finales antes de autorizar interpretación. No se borran productos
científicos existentes durante esta implementación. Se reutilizan estilos y
figuras actuales; no se modifica LaTeX ni se generan nuevas figuras.

## Verificación de esta edición

45 pruebas sintéticas (`python -m unittest discover -s tests -v`) incluyen la
NB1 estable y sus derivadas/covarianza, log-serie, perfiles, separación de mejor
válido/finito, orden secuencial del filtro, límite inclusivo positivo/negativo,
empates y datos indefinidos, decisiones y omisiones, bloque estacional en filtro
más entrada/salida conjunta en stepwise, conteo real de parámetros y llamadas
anteriores sin bloques. También comprueban las versiones y la reutilización de mapas.
Se verifican JSON, sintaxis, imports, rutas y fuentes comunes. No se ejecutan
notebooks ni ajustes con datos reales ni se regeneran salidas científicas.

## Dependencias e interpretación

La referencia log-serie estable conserva ln(theta)=-logaddexp(0,-tau) y
ln(1-theta)=-logaddexp(0,tau), sin potencias de theta ni recortes. Brent parte de
(-2,2), xtol=1e-10, maxiter=500 y registra el rango realmente explorado y avisos.
Se comparan llf y media con SciPy solo en región segura. No se depende de
logser.fit ni se introduce la log-serie como nuevo modelo final.

Python con numpy, pandas, scipy, statsmodels (clases TruncatedLFPoisson y
TruncatedLFNegativeBinomialP), matplotlib, IPython y motor parquet (pyarrow).
Se informará la versión instalada de statsmodels al ejecutar; esta edición no
instala ni actualiza paquetes. R/caret no es una dependencia del nuevo flujo.

`mu = E[Y|X]` es la media subyacente (`which='mean-main'`), usada para el panel
completo cuando haya covariables y valores válidos. `m_positivo = E[Y|Y>0,X]`
(`which='mean'`) se usa para observados frente a estimados y MAE/RMSE dentro de
muestra. Se conservan PIT con distribución truncada, Q-Q uniforme reproducible,
coeficientes/SE recuperados y alpha separado. No se interpreta el intercepto
ni alpha como IRR de predictor.

Un popw local es una contribución ambiental multiplicada por el peso de celda,
no una media regional ponderada ni una unidad física original. IRR se refiere
a la media subyacente. Los p e IC postselección son exploratorios y no incluyen
la incertidumbre de seleccionar representantes y realizar stepwise.
El truncamiento no corrige vigilancia, detectabilidad o selección desconocidas;
la extrapolación no equivale a abundancia verificada. Se mantienen las
limitaciones por muestra pequeña y ausencia de validación fuera de muestra.
Sin offsets, interacciones, efectos aleatorios, splines, train/test, CV,
zero-inflation, VIF, Elastic Net ni otros filtros.

Fundamento suministrado en el encargo: [Hettiarachchige et al. (2018)](https://doi.org/10.1371/journal.pone.0208203)
para grupos y stepwise AIC (nuestro AIC individual y familias truncadas son
adaptaciones, sin traslado de exactitud de clasificación);
[Grogger y Carson (1991)](https://doi.org/10.1002/jae.3950060302) para conteos
truncados y distinción de medias;
[Juárez et al. (2021)](https://doi.org/10.3390/insects12020183) para comparación
Poisson/NB1/NB2 y multicolinealidad, sin atribuirle truncamiento;
[Martin et al. (2026)](https://doi.org/10.1016/j.soh.2026.100164) como antecedente
de selección/diagnóstico indicado por la usuaria, sin atribuirle nuestro
stepwise exacto. Esta última fuente no pudo consultarse en esta revisión.

La descripción metodológica del informe queda pendiente de actualización
después de resolver la revisión manual entre representantes. Esta edición no
modifica ni aprueba contenido LaTeX ni afirma nuevos resultados numéricos.
