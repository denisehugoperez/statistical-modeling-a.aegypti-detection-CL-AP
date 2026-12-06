# Outputs activos

- `figures/eda/` y `tables/eda/`: figuras/tablas vigentes del EDA.
- `figures/modeling_popw/` y `tables/modeling_popw/`: productos del notebook popw.
- `figures/modeling_raw/` y `tables/modeling_raw/`: productos del notebook raw.
- `figures/entomology/`, `tables/entomology/`, `figures/environmental/`,
  `tables/environmental/`, `figures/knn_experiments/` y `figures/source_exploration/`:
  productos de notebooks de preparación que siguen activos.

## Pendientes de generación

Las carpetas de modelamiento por versión están vacías hasta la ejecución manual.
Primero ejecutar **solo la sección 8 del EDA**, que exporta las matrices Spearman
popw/raw con pares, identificadores y metadatos; luego cada modelamiento hasta 4.5.
No copiar los resultados del modelamiento anterior a estas carpetas.

## Limpieza de históricos

Por decisión de Denise, el 01/12/2026 se eliminaron definitivamente los outputs
antiguos de `tables/modeling/` y `figures/modeling/`, los tres archivos Spearman
anteriores y sus archivos históricos en `docs/archivo_outputs/`.
No se conserva una copia de recuperación de esa limpieza en el proyecto.
Los datos y los outputs vigentes permanecen intactos.
