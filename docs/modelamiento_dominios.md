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

`notebooks/04_modeling/modeling.ipynb` conserva su estructura, diagnósticos y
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

1. Reiniciar el kernel y ejecutar **1–3**: muestra común, dominios y Z-score ddof=0.
2. Ejecutar **4.1** (log-serie), **4.2** (multistart individual), **4.3–4.3.1**
   (perfiles NB1/NB2 y PDF), **4.4** (Spearman) y **4.5** (síntesis). Pausar.
3. Denise completa `REVISION_RAMA` y `CANDIDATAS_APROBADAS` después de revisar
   las tablas y Spearman. Las listas siguen en None; no se aprueban variables.
   Si aprueba expresamente una exclusión, editar su entrada de 4.5, ejecutarla
   para registrar la decisión y **reejecutar 4.4 → 4.5** para actualizar Spearman.
   La aprobación se registra antes de validar las listas en 5.
4. Ejecutar **5 y 5.1–5.3** para las ramas habilitadas. Una rama pendiente se
   informa y se omite sin bloquear las otras. El inicio sigue siendo intercepto,
   todos los movimientos reutilizan multistart y la mejora AIC es estricta >2.
5. Ejecutar **5.4**: evidencia final multistart, información/covarianza/SE,
   ambas medias y perfiles finales NB1/NB2 con PDF. Aún no interpretar. Pausar.
6. Denise completa **5.5**, `REVISION_FINAL`, con categoría humana,
   `autorizar_interpretacion=True` y justificación por rama que autorice.
   Reejecutar 5.5 y **6.1 → 6.2 → 6.3 → 7**. Las ramas sin autorización
   conservan sus diagnósticos y su estado pendiente, sin coeficientes/IRR ni
   estimaciones interpretativas nuevas. No equivale a descarte definitivo.

**Acuerdo confirmado:** continuar NB1 y NB2 mediante stepwise exploratorio.
En el borde AIC puede perder su justificación habitual; se conserva su número
nominal de parámetros. La exploración no confirma inferencia y un modelo final
estable no valida retrospectivamente todo el recorrido de selección.

**Propuesta pendiente:** «Continuar NB1 sin representante del dominio nivel de
vegetación porque sus ajustes individuales no se distinguen numéricamente de
la referencia límite». Es una exclusión metodológica, no una corrección técnica.
Un resultado univariable no demuestra falta de aporte condicional multivariable,
ni garantiza que excluir ese dominio equivalga a incluir cualquiera de sus
candidatas. No se aplica por defecto. `exclusiones_dominios` queda vacío; solo
NB1/nivel_vegetacion con `aprobada=True` y justificación permite cinco dominios
más tres independientes. Las demás ramas siguen exigiendo seis dominios completos.
No se elige una representante arbitraria ni se usa la lista aprobada para resolver
un empate. Una clasificación humana «no resuelto» puede acompañar una decisión
explícita de explorar sin convertirse en aprobación de interpretación.

## Tolerancia, perfiles y revisión final

`src.modeling.TOL_LLF_NUMERICA = 1e-3` es la única tolerancia técnica para
comparaciones de ln-verosimilitud **total**, no dividida por n. `comparar_llf`
conserva la diferencia cruda, marca «diferencia dentro de tolerancia numérica»
y registra una incidencia para revisar si la superioridad excede la tolerancia.
Se aplica a perfil frente a mejor libre conocido, mejor finito frente a mejor
válido y D negativo (se compara 0 frente a D). Dentro de tolerancia no se bloquea
solo por esa comparación. Se conservan advertencias, rechazos, covarianza ausente
e información degenerada; ningún ajuste inválido pasa a válido.
No se usa para empates de representantes (AIC atol=1e-6, rtol=0), mejora AIC >2,
aprobar candidatas, decidir identificación ni cambiar resultados. No hay una
equivalencia universal entre diferencias de AIC y llf: depende también de k.
Los antecedentes de diferencias pequeñas suministrados por Denise no se
introdujeron como resultados fijos ni constantes de los cálculos.

`profile_nb_intercept` generaliza el algoritmo anterior, manteniendo el alias
`profile_nb1_intercept`. Fija b, reoptimiza pendientes y ln(alpha), reconstruye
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

**5.5** presenta la autorización independiente, inicialmente sin definir:
interior estable en la región explorada / indicios de borde / no resuelto.
Ninguna categoría o permiso se asigna automáticamente. El permiso general de
explorar, las listas aprobadas y la interpretación final son decisiones distintas.
Las secciones 6–7 filtran individualmente por autorización explícita justificada;
la falta de permiso de una rama no bloquea los resultados autorizados de otra.

## Productos previstos y qué compartir

Todos se escribirán solo cuando Denise ejecute; no se regeneraron productos.
Rutas existentes `TABLES_DIR/'modeling'` y `FIGURES_DIR/'modeling'`:

- Antes de 4.5: `referencia_logserie.csv`, `candidatas_dominios_*.csv`,
  `intentos_dominios_*.csv`, `representantes_*.csv`, `incidencias_representantes_*.csv`,
  `distancia_limite_NB1.csv`, `perfiles_NB1.csv`, `perfiles_NB2.csv` y sus
  `perfiles_*_intentos.csv`; matrices `spearman_representantes_*` y `pares_representantes_*`.
- Configuración y decisiones: `sintesis_revision_ramas.csv`,
  `diagnosticos_limite_configuracion.json`, `revision_humana_diagnosticos.json`
  y `candidatas_aprobadas_por_modelo.json` tras la revisión.
- Stepwise: `stepwise_*.csv` y `fallos_*.csv`, por intento y movimiento con
  distribución, variables, operación, llf, k, AIC y mejora, convergencia,
  validez/rechazo, mejores válido/finito, diferencia cruda/tolerancia y auditoría.
  NB1/NB2 se identifican como procedimientos exploratorios.
- Antes de interpretar: `intentos_modelos_finales.csv`, `revision_modelos_finales.csv`,
  `perfil_final_NB1.csv`, `perfil_final_NB2.csv` y `perfil_final_*_intentos.csv`;
  decisiones posteriores en `revision_humana_final.json`.
- PDF: `perfiles_NB1.pdf`, `perfiles_NB2.pdf` y `perfil_final_NB1.pdf`,
  `perfil_final_NB2.pdf`. Mismo trazado compartido, paleta y estilo de tesis,
  fondo blanco, paneles identificados, distribución/variable, sin título global
  incrustado. Latin Modern y respaldo local explícito DejaVu Serif si no está
  instalada; no cambia configuración global, EDA ni Overleaf. El aspecto final
  requiere ejecución y revisión al insertar; no se compiló el PDF de la tesis.
- Solo con autorización final por rama: coeficientes/IRR, alpha separado,
  diagnósticos, observados/estimados, comparación y medias subyacentes existentes.
  `medias_subyacentes_regionales.parquet` mantiene su nombre histórico, con
  filas celda–semana/modelo; no agrega regionalmente. Se preservan cobertura y
  registros sin predicción. Los productos históricos no acreditan permiso actual.

Compartir el notebook guardado, `src/modeling.py` y los productos de 4.1–4.5 para
resolver candidatas/exclusiones. Después, compartir historiales/rechazos del
stepwise, intentos y revisión de modelos finales, perfiles finales con intentos
más PDF y las plantillas de decisiones. Así se revisa 5.5 antes de generar 6–7.
Los antiguos `seleccion_lags.csv`, auditorías de redundancia, `predictores_finales.csv`
y `diagnostico_NB1_*` se mantienen históricos y no se consumen como actuales.

## Verificación de esta edición

19 pruebas sintéticas (`python -m unittest discover -s tests -v`): referencia NB1
independiente, gradiente/Hessiana/cadena y covarianza, probabilidades y exog nuevo,
log-serie estable, perfiles restringidos, concordancia NB2 instalada y gradientes
libres por diferencias finitas en puntos interiores, comparación dentro/fuera
de tolerancia sin convalidar rechazos, separación mejor válido/finito, multistart
en incorporaciones/eliminaciones, mejora AIC estricta >2 y puertas manuales de
exclusión/interpretación. Ninguna usa observaciones de tesis ni ejecuta el pipeline.
Se comprobaron JSON/nbformat, AST, imports, firmas y llamadas. Se limpiaron solo
salidas incrustadas invalidadas. No se concluye viabilidad o solución numérica
NB1/NB2 sobre datos reales, ni identificación, ni verificación del PDF final.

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
