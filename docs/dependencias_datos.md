# Dependencias de datos

Inventario estático de los notebooks conservados. No se ejecutó código ni se validó el contenido analítico de los archivos.

| Notebook | Entradas | Tipo de entrada | Outputs | Ruta nueva | Consumidor posterior | Estado |
|---|---|---|---|---|---|---|
| check_ndvi_tiff_integrity.ipynb | TESIS_NDVI_ROOT/{minimo_bisemanal,maximo_bisemanal,media_bisemanal,desvest_bisemanal}/*_BI??_{min,max,mean,std}.tif | GeoTIFF externos mediante glob | ndvi_pending_tiff_integrity_results.csv; ndvi_pending_tiff_files_to_redownload.csv | GeoTIFF: TESIS_NDVI_ROOT; CSV: data/diagnostics/ | repair_ndvi_bisemanal_from_diagnostics.ipynb consume el CSV de pendientes | DEPENDENCIA EXTERNA / NO GENERA PARQUET |
| download_ndvi_arica_y_parinacota_bisemanal.ipynb | Google Earth Engine (COPERNICUS/S2_SR_HARMONIZED) | Fuente remota | ndvi_arica_y_parinacota_2024_BI??_{min,max,mean,std}.tif | TESIS_NDVI_ROOT/{minimo_bisemanal,maximo_bisemanal,media_bisemanal,desvest_bisemanal}/ | check_ndvi_tiff_integrity.ipynb; environmental/data_aggregation.ipynb | DEPENDENCIA EXTERNA / SE GENERA AL EJECUTAR |
| download_ndvi_arica_y_parinacota_mensual.ipynb | Google Earth Engine (COPERNICUS/S2_SR_HARMONIZED) | Fuente remota | ndvi_arica_y_parinacota_2024_M??_{min,max,mean,std}.tif | TESIS_NDVI_ROOT/ndvi_mensual/... | Ninguno entre los notebooks conservados | DEPENDENCIA EXTERNA / SE GENERA AL EJECUTAR |
| download_ndvi_arica_y_parinacota_SE.ipynb | Google Earth Engine (COPERNICUS/S2_SR_HARMONIZED) | Fuente remota | ndvi_arica_y_parinacota_2024_SE??_{min,max,mean,std}.tif | TESIS_NDVI_ROOT/ndvi_semanal/... | Ninguno entre los notebooks conservados | DEPENDENCIA EXTERNA / SE GENERA AL EJECUTAR |
| repair_ndvi_bisemanal_from_diagnostics.ipynb | data/diagnostics/ndvi_pending_tiff_files_to_redownload.csv; GeoTIFF externos dañados; Google Earth Engine | CSV regenerable, GeoTIFF externo y fuente remota | GeoTIFF bisemanales reemplazados; copias *.damaged_&lt;timestamp&gt;.tif | TESIS_NDVI_ROOT/; TESIS_NDVI_ROOT/damaged_backup/ | check_ndvi_tiff_integrity.ipynb; environmental/data_aggregation.ipynb | DEPENDENCIA EXTERNA / SE GENERA AL EJECUTAR |
| environmental/data_aggregation.ipynb | era5_weather_altitude_epiweek_2024_population.parquet; GeoTIFF bisemanales externos | Parquet inicial y GeoTIFF | quality_check_environment_grid_week_2024_raw.parquet; environment_grid_week_2024_raw.parquet; grid_geometry.parquet | data/interim/environment/; data/processed/environment/grid_geometry.parquet | El panel de calidad alimenta `02`; el panel reducido alimenta `03` | PUNTO DE PARTIDA / SE GENERA AL EJECUTAR; exclusivamente por grilla |
| environmental/data_null_exploration.ipynb | quality_check_environment_grid_week_2024_raw.parquet; Parquet ambiental inicial; grid_geometry.parquet | Parquet | Tablas y figuras diagnósticas de nulos y cobertura | data/diagnostics/; outputs/figures/ | No aplica | DIAGNÓSTICO; NO MODIFICA LOS PANELES |
| environmental/data_cleaning.ipynb | environment_grid_week_2024_raw.parquet; grid_geometry.parquet | Parquet intermedio | environment_grid_week_2024_clean.parquet; diagnostico_vecinos_knn_altura.parquet; diagnostico_vecinos_knn_ndvi.parquet; figuras PNG KNN | data/processed/environment/; data/diagnostics/; outputs/figures/knn_experiments/ | Futuro EDA y modelamiento | SE GENERA AL EJECUTAR |
| entomology/entomology.ipynb | HALLAZGOS_AEDES_AEGYPTI.{shp,shx,dbf,prj,cpg} | Shapefile original | entomology_2024_clean.parquet | data/processed/entomology/entomology_2024_clean.parquet | Futuro EDA | COPIAR RAW / SE GENERA AL EJECUTAR |
| epidemiology/epidemiology.ipynb | TRANSPARENCIA_final Arica.xlsx; grid_geometry.parquet | Excel original y geometría canónica de grilla | epidemiology_2024_clean.parquet; epidemiology_2024_grid_week.parquet | data/processed/epidemiology/ | Futuro EDA exclusivamente por grilla | COPIAR RAW / SE GENERA AL EJECUTAR; ubicación por centro notificador como proxy |
| integration/01_build_analytical_grid_week_2024.ipynb | environment_grid_week_2024_clean.parquet; entomology_2024_clean.parquet; epidemiology_2024_grid_week.parquet | Productos preparados; ambiente con tp_sum corregida | analytical_grid_week_2024.parquet | data/processed/integrated/ | 02_build_population_w.ipynb | IMPLEMENTADO; ejecución manual pendiente |
| integration/02_build_population_w.ipynb | analytical_grid_week_2024.parquet | Panel original completo | analytical_grid_week_2024_popw.parquet; analytical_region_week_2024_popw.parquet | data/processed/integrated/ | 03_build_lags_and_rolls.ipynb | IMPLEMENTADO; ejecución manual pendiente |
| integration/03_build_lags_and_rolls.ipynb | analytical_grid_week_2024_popw.parquet; analytical_region_week_2024_popw.parquet | Paneles ponderados, sin derivados | analytical_grid_week_2024_lags_n_rolls_popw.parquet; analytical_region_week_2024_lags_n_rolls_popw.parquet | data/processed/integrated/ | EDA y posterior selección para modelamiento | IMPLEMENTADO; ejecución manual pendiente |

## Punto de partida ambiental

data/raw/environment/era5_weather_altitude_epiweek_2024_population.parquet es un insumo inmutable. Se lee, no se regenera ni se sobrescribe.

El calendario común está en `src/epidemiological_calendar.py`: define EPI_YEAR=2024, el intervalo 31-12-2023–28-12-2024 y exactamente 52 semanas domingo–sábado. `environmental/data_aggregation.ipynb` no utiliza semanas ISO.

## Orden de ejecución propuesto

1. Conectar el disco externo o definir TESIS_NDVI_ROOT y retirar/refactorizar la lógica distrital señalada.
2. Opcionalmente, ejecutar check_ndvi_tiff_integrity.ipynb con el disco disponible. Su CSV de pendientes alimenta repair_ndvi_bisemanal_from_diagnostics.ipynb.
3. environmental/data_aggregation.ipynb: Parquet ambiental inicial + NDVI → panel de control de calidad, panel raw reducido y grid_geometry.parquet.
4. environmental/data_null_exploration.ipynb: diagnóstico del panel de control de calidad.
5. environmental/data_cleaning.ipynb: panel raw reducido → panel limpio y diagnósticos KNN.
6. entomology/entomology.ipynb: shapefile original → entomology_2024_clean.parquet.
7. epidemiology/epidemiology.ipynb: Excel original + grid_geometry.parquet → epidemiology_2024_clean.parquet y epidemiology_2024_grid_week.parquet. La asignación usa el centro notificador como proxy.
8. Integración, en este orden exacto: `01_build_analytical_grid_week_2024.ipynb` → `02_build_population_w.ipynb` → `03_build_lags_and_rolls.ipynb`. Cada notebook se ejecuta completo, de arriba hacia abajo. Se consumen los productos ambientales actualizados; no se repite preparación ni KNN de precipitación en integración.
9. Futuro EDA exclusivamente a nivel de grilla.

## Diferencias frente a las cadenas esperadas

- La cadena ambiental canónica queda definida como: Parquet ambiental inicial + NDVI externo → `01` → panel de control de calidad para `02` y panel raw reducido para `03`; el producto limpio de `03` alimenta EDA y modelamiento.
- environmental/data_aggregation.ipynb ya no lee carto-chile.gpkg ni genera overlaps territoriales; el GeoPackage puede seguir siendo una dependencia cartográfica potencial para futuros límites regionales o comunales, pero no participa en este panel.
- environmental/data_null_exploration.ipynb usa sólo la grilla canónica para sus visualizaciones espaciales; no consume overlaps distritales.
- environmental/data_cleaning.ipynb genera `environment_grid_week_2024_clean.parquet`, que es el producto ambiental destinado al EDA y modelamiento.
- entomology/entomology.ipynb define nombres para un panel y reporte distritales, pero no los lee ni escribe en el código actual. Se consideran OBSOLETO DISTRITAL.
- epidemiology/epidemiology.ipynb quedó refactorizado para leer sólo grid_geometry.parquet, asignar cada centro notificador a un grid_id y producir únicamente los dos Parquet epidemiológicos canónicos. El lugar de residencia se conserva con fines descriptivos y no participa en la asignación espacial.
- El TSV denv_chile_transparencia.tsv sólo aparece en versiones heredadas; el notebook epidemiológico reorganizado no lo utiliza.

## Dependencia externa NDVI

- La fuente canónica de todos los GeoTIFF es NDVI_EXTERNAL_DIR, definida en src/paths.py desde TESIS_NDVI_ROOT y con D:\GeoTIFF NDVI como valor predeterminado.
- require_ndvi_external_dir() detiene la ejecución con FileNotFoundError si el disco o la carpeta no están disponibles. No existe fallback a data/raw/ndvi ni redescarga automática.
- Leen esta dependencia: environmental/data_aggregation.ipynb y check_ndvi_tiff_integrity.ipynb.
- Escriben en esta dependencia: los tres notebooks de descarga y repair_ndvi_bisemanal_from_diagnostics.ipynb.
- Los CSV de integridad y pendientes permanecen dentro del proyecto en data/diagnostics.
- data/raw/ndvi se mantiene vacío salvo por su README.md y no almacena GeoTIFF.

## Dependencias faltantes, ambiguas u obsoletas

- EXTERNA, NO VERIFICADA: los GeoTIFF permanecen en el disco externo. Su ausencia durante una sesión indica que el disco puede estar desconectado, no que la dependencia sea obsoleta.
- REGENERABLE, NO COPIADO: data/ndvi_quality/ndvi_pending_tiff_integrity_results.csv y ndvi_pending_tiff_files_to_redownload.csv.
- DEPENDENCIA CARTOGRÁFICA POTENCIAL, NO COPIADA: data/raw/geo/carto-chile.gpkg. No debe considerarse completamente obsoleto; revisar sus capas regionales o comunales cuando se implemente el recorte de grilla o la cartografía.
- OBSOLETO DISTRITAL, NO COPIADO: data/processed/geo/district_geometries_eda.parquet.
- OBSOLETO DISTRITAL: data/processed/geo/district_week_eda_area.parquet, declarado pero no usado por el notebook entomológico conservado.
- OBSOLETO DISTRITAL: grid_distrito_overlap.parquet, generado por agregación y consumido por exploración de nulos.
- FALTA DEFINIR: no existe generación de grid_and_data_nonull_features.parquet en el notebook de limpieza actual.

## Scripts requeridos

- src/paths.py: única dependencia importada desde src por los notebooks conservados. Además de las rutas internas, centraliza NDVI_EXTERNAL_DIR, TESIS_NDVI_ROOT y require_ndvi_external_dir().
- No se copiaron generadores, reparadores, ejecutores históricos ni scripts distritales.

## Integración actualizada — 1 de noviembre de 2026

Este apartado y las tres filas de integración sustituyen el inventario histórico de integración. Las descripciones ambientales anteriores no se actualizaron en este encargo. La cadena ambiental vigente ya consume `ERA5_PRECIPITATION_CORRECTED_PATH` y guarda `ENVIRONMENT_GRID_WEEK_CLEAN_PATH`; integración consume únicamente este último producto, sin repetir preparación ni imputación de precipitación.

Las cinco rutas se centralizan en `src/paths.py`: `ANALYTICAL_GRID_WEEK_PATH`, `ANALYTICAL_GRID_WEEK_POPW_PATH`, `ANALYTICAL_REGION_WEEK_POPW_PATH`, `ANALYTICAL_GRID_WEEK_LAGS_ROLLS_POPW_PATH` y `ANALYTICAL_REGION_WEEK_LAGS_ROLLS_POPW_PATH`. Se conserva el nombre y destino de la constante del panel completo final por celda.

`02` añade solo `population_weight` y las once variables ambientales `_popw` al panel original. La población total se calcula entre celdas únicas, con población consistente, finita, no negativa y total positivo. Las medias regionales usan un denominador por variable y periodo: solo población positiva con valor ambiental disponible. Los casos y conteos entomológicos se suman con `min_count=1`. No se agrega `reporting_centers`: su conteo de entidades únicas por celda no permite descartar duplicaciones entre celdas. Queda pendiente definir una agregación regional válida si se necesita.

`03` conserva ambos paneles completos. Calcula lags 1, 2 y 4 y media móvil de cuatro semanas, incluida la actual y con `min_periods=4`. Agrupa por celda y año en grilla, y por año en región. Detiene la ejecución ante huecos semanales; no rellena filas ni imputa los nulos iniciales. Mantiene nombres como `tmean_c_lag_1_popw` y `tmean_c_rolling_mean_4_popw`.

No se exporta un panel específico para modelamiento. Las 62 candidatas futuras son las 11 variables ambientales popw y sus 4 derivados (55), más `elevation_min`, `elevation_mean`, `elevation_max`, `koppen_class`, `population`, `epiweek_sin` y `epiweek_cos` (7). Respuesta sin ponderar: `vector_findings`; claves: `grid_id`, `year`, `epiweek`. El resto de las columnas permanece para EDA y no se convierte automáticamente en predictor. No se filtran filas por disponibilidad de respuesta ni se añaden decisiones sobre modelos.

Productos anteriores: `analytical_grid_week_2024_lags_n_rolls.parquet` queda obsoleto en esta cadena y se conserva sin borrar. El archivo existente `analytical_grid_week_2024_lags_n_rolls_popw.parquet` mantiene su ruta canónica, pero debe regenerarse mediante `03`; su presencia no demuestra que corresponda al nuevo código.

Consumidores fuera del alcance: `notebooks/03_eda/eda.ipynb` conserva la ruta final y requiere regeneración de resultados tras la ejecución manual de integración. `src/eda_common.py` agrega variables mediante medias/sumas simples (incluida precipitación) y trata `reporting_centers` como conteo; revisar su uso regional si se adopta el nuevo producto regional, sin confundir contribuciones por celda con medias ponderadas. `notebooks/04_modeling/NB_model.ipynb` mantiene una lectura compatible de la constante final y selecciona columnas `_popw`, pero sus salidas anteriores deben revisarse sobre los productos regenerados; no se modificó ni ejecutó modelamiento.

Validación de esta entrega: lectura de JSON y análisis estático de sintaxis Python, rutas y correspondencias de columnas, conservación de celdas existentes y comprobación de tamaño/fecha de modificación de todos los parquets antes y después. Los nombres ambientales se contrastaron con los metadatos pandas almacenados en los pies de los parquets ambiental limpio e integrado. No se ejecutaron notebooks, celdas ni scripts del pipeline; las comprobaciones numéricas incorporadas se ejecutarán cuando Denise corra `01` → `02` → `03` manualmente. Los nuevos productos siguen pendientes de generación.

## Modelamiento vigente — 1 de diciembre de 2026

`notebooks/04_modeling/modeling_popw.ipynb` y `modeling_raw.ipynb` consumen el
mismo `ANALYTICAL_GRID_WEEK_LAGS_ROLLS_POPW_PATH`, que contiene las columnas
originales y ponderadas. Mismas claves, respuesta `vector_findings` sin ponderar,
filas positivas y orden; 61 candidatas por versión y escala propia ddof=0.
Los seis dominios, modelos truncados, multistart, reglas AIC, perfiles y
análisis de sensibilidad/rango permanecen iguales. Raw no divide por el peso.

El bloque autónomo 8 del EDA exporta en `EDA_TABLES`:
- Popw: `spearman_modelamiento.csv`, `spearman_modelamiento_pares.csv`,
  `spearman_modelamiento_identificadores.csv`, `spearman_modelamiento_trazabilidad.json`.
- Raw: los mismos cuatro productos con `raw` tras `spearman_modelamiento`.

Las matrices son 62 × 62 (respuesta y 61 candidatas), con pares disponibles
sin descartar filas. Metadatos por versión identifican fuente, columnas y orden,
huella común de claves/respuesta y huella de valores de respuesta/predictores.
Cada notebook comprueba esa identidad antes de reutilizar las correlaciones.

`src.paths` centraliza `SPEARMAN_MODELING`, `MODELING_TABLES` y `MODELING_FIGURES`.
Productos nuevos separados en `outputs/tables/modeling_popw/`,
`outputs/tables/modeling_raw/` y sus equivalentes de figuras. Se conservan los
nombres internos y se añade `version_predictores.json` con identidad de entrada.
En la limpieza autorizada del 01/12/2026, los productos históricos de `modeling/`
fueron eliminados definitivamente. No se copiaron a los destinos nuevos.

Ambas versiones usan el mismo filtro automático de candidatas en 4.5:
conflictos Spearman absoluto >=0.7, decisión por AIC válido y bloque seno/coseno
inseparable. Se añaden en 4.2 los ajustes de population y del bloque estacional.
No se conserva la exclusión histórica de nivel_vegetacion en NB1-popw; empates de
representante dejan pendiente la rama. Solo pasan al stepwise listas resueltas.
`MODELING_FILTER_DECISIONS` centraliza la auditoría `decisiones_filtro_spearman_*`;
la síntesis guarda listas y estado, y `intentos_comparacion_*` registra los inicios.
Las autorizaciones de 5.5 comienzan en False en ambas versiones. No se selecciona
automáticamente una versión ganadora. El EDA ya exporta los coeficientes/pares y
metadatos necesarios; esta adaptación no lo modifica.

Se verificó el esquema del parquet sin leer observaciones: existen las 55
columnas ambientales originales y las 55 popw, más altitud e independientes.
No se ejecutaron EDA, notebooks ni modelos reales; las exportaciones quedan
pendientes de ejecución manual. Detalle en [modelamiento por dominios](modelamiento_dominios.md).

### Limpieza posterior de outputs — 01/12/2026

Se eliminaron definitivamente 57 archivos de tablas y 10 figuras del modelamiento
anterior, además de 3 productos Spearman sin los metadatos de versión actuales.
También se eliminó el ZIP histórico del 29/11/2026 y el archivo de recuperación
preparado durante esta limpieza, por instrucción expresa de Denise.
Los Spearman deben regenerarse con la sección 8 del EDA antes del modelamiento.
Se conservaron los outputs vigentes y los parquets; no se ejecutó el pipeline.

## Reutilización de mapas del EDA — 01/12/2026

En sección 1, `REHACER_MAPAS=False` conserva `outputs/figures/eda/mapas/`
durante la limpieza inicial. La sección 4 muestra los PNG ya guardados sin
recalcular las geometrías y reutiliza los GIF existentes; si falta una vista,
solo genera esa. También se reutilizan los mapas de hallazgos y casos.
Los productos reutilizados siguen registrados en el manifiesto de la sesión.

Para actualizar mapas después de cambiar datos, escalas o estilo, poner
`REHACER_MAPAS=True` y reejecutar desde sección 1. Es un control de existencia,
no de versión de contenidos. El resto de las salidas del EDA mantiene su
renovación habitual. No se ejecutó el EDA ni se regeneraron mapas reales al
implementar el control; se verificó con archivos temporales y geometría artificial.
