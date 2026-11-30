# statistical-modeling-a.aegypti-detection-CL-AP
Statistical modeling for aedes Aegypti detecyion in the region of Arica y Parinacota, Chile. Analysis unit: grid cell of 2,4 x 2,4 km**2. 

## Resultados del proyecto

- Figuras del EDA: `outputs/figures/eda/`.
- Tablas y correlaciones del EDA: `outputs/tables/eda/`.
- Modelamiento consume las correlaciones desde `outputs/tables/eda/`; sus resultados se guardan en `outputs/tables/modeling/` y `outputs/figures/modeling/`.

Las rutas del EDA se centralizan en `src/paths.py` (`EDA_FIGURES` y `EDA_TABLES`). Una ejecución completa del EDA renueva exclusivamente sus dos carpetas de resultados.

## Modelamiento por dominios

`notebooks/04_modeling/modeling.ipynb` prepara representantes por dominio de forma
independiente para Poisson, NB1 y NB2 truncados en cero. Sustituye la selección
previa de lags por Spearman y la eliminación global por correlación media.
La sección **4.5** detiene la ejecución para revisar correlaciones y definir las
listas de candidatas aprobadas antes del stepwise. No basta con convergencia ni
rango completo para continuar. NB1/NB2 tienen aprobación para stepwise
exploratorio; candidatas y exclusiones siguen pendientes. La revisión **5.4–5.5**
exige autorización independiente por rama antes de interpretar en 6–7.
Perfiles NB1/NB2 y tolerancia técnica llf total 1e-3 preparados; pruebas sintéticas
superadas, sin ejecución de modelos reales ni regeneración de productos. Procedimiento, dependencias, historia y productos en
[modelamiento por dominios](docs/modelamiento_dominios.md).
