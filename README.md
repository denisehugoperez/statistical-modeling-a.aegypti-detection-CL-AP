# statistical-modeling-a.aegypti-detection-CL-AP
Statistical modeling for aedes Aegypti detecyion in the region of Arica y Parinacota, Chile. Analysis unit: grid cell of 2,4 x 2,4 km**2. 

## Resultados del proyecto

- Figuras del EDA: `outputs/figures/eda/`.
- Tablas y correlaciones del EDA: `outputs/tables/eda/`.
- Modelamiento consume las correlaciones de `outputs/tables/eda/`; cada versión escribe en `outputs/tables/modeling_popw/` o `modeling_raw/`, y sus figuras en las carpetas equivalentes de `outputs/figures/`. Los productos históricos de `modeling/` se eliminaron por decisión de Denise el 01/12/2026.

Las rutas del EDA se centralizan en `src/paths.py` (`EDA_FIGURES` y `EDA_TABLES`). El EDA renueva sus tablas y figuras excepto los mapas existentes cuando `REHACER_MAPAS = False` (sección 1). Los PNG/GIF guardados se reutilizan y solo se generan los faltantes; usar `True` para regenerarlos tras cambios de datos o estilo.

## Modelamiento por dominios

- `notebooks/04_modeling/modeling_popw.ipynb`: predictores ambientales locales multiplicados por la fracción poblacional.
- `notebooks/04_modeling/modeling_raw.ipynb`: columnas ambientales originales del mismo panel ya preparado; no vuelve a datos sin limpiar.

Ambas versiones mantienen muestra positiva, respuesta, dominios, ddof=0,
modelos truncados, multistart, perfiles, stepwise y diagnósticos. La única
configuración de versión es `VERSION_PREDICTORES` en sección 2.

Primero ejecutar únicamente el bloque autónomo **8** del EDA para exportar
Spearman popw y raw (no requiere la configuración inicial que borra salidas).
Después ejecutar cada modelamiento hasta **4.5**: filtro automático de conflictos
Spearman absoluto >=0.7 mediante AIC válido, con seno/coseno como bloque.
Solo las ramas resueltas pasan a stepwise, que mueve el bloque entero. Se retiran
las listas/exclusiones históricas; nivel de vegetación vuelve a competir en NB1.
La interpretación requiere autorización manual en **5.5**, inicialmente False
en ambas versiones.
No se ejecutaron notebooks ni modelos reales en esta adaptación.

Especificación y rutas en [modelamiento por dominios](docs/modelamiento_dominios.md).

## Limpieza de outputs — 01/12/2026

Se eliminaron definitivamente los outputs obsoletos del modelamiento anterior,
el Spearman anterior sin metadatos de versión y el ZIP histórico del 29/11/2026.
Los destinos activos se detallan en [outputs/README.md](outputs/README.md).
No se modificaron datos ni outputs vigentes. Las matrices Spearman nuevas y los
resultados por versión están pendientes de generación manual.
