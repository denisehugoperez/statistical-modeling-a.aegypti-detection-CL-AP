# Ponderación poblacional y ERA5-Land con precipitación corregida

Arica y Parinacota, grilla de 2,4 km, semanas epidemiológicas CDC. Preparado el 26-10-2026.

## Contenido

**1_notebook_ponderacion/**
- `ponderacion_poblacional.ipynb`: notebook autónomo que calcula las medias ponderadas por población
  (reproduce las celdas 8–10 de `notebooks/vector_suitability_model.ipynb` del repositorio). Lee los parquet
  de la carpeta 2 y genera `clima_ponderado_poblacion_epiweek.parquet`. Ya viene ejecutado.
- `manzana_population_to_grid.ipynb`: de dónde salen los pesos. La población de las manzanas censales
  (campo `n_per`) se reparte entre las celdas de la grilla en proporción al área de intersección.
  Resultado: 217.882 personas en 33 celdas con población > 0.
- `add_population_to_climate_dataset.py`: la misma lógica en forma de script; agrega la columna
  `population` a los parquet climáticos.

**2_era5_precipitacion_corregida/**
- `era5_weather_altitude_epiweek_{2021,2024,2025}_population.parquet`: grilla completa
  (una fila por celda × semana), con la precipitación corregida.
- `clima_ponderado_poblacion_epiweek.parquet`: la agregación ya ponderada (una fila por año × semana,
  columnas `pw_*`, más rezagos y medias móviles), lista para usar.
- `generate_climate_dataset.py`: el script que genera los parquet. La corrección está en
  `era5_land_daily_precip()` y en la suma semanal (`min_count=1`).

**3_variables_a_ponderar.md**: qué variables se ponderan por población y cuáles no.

## Qué se corrigió en la precipitación (`tp_sum`)

1. **Desacumulación.** ERA5-Land entrega `tp` acumulada desde las 00 UTC de cada día. La versión anterior
   sumaba esos valores horarios acumulados, lo que inflaba los totales unas 10–15 veces (p. ej., ~2.900 mm/año
   en las celdas pobladas en 2019). Ahora se convierte primero a incrementos horarios y después se suma por
   día y por semana.
2. **Celdas costeras.** Al sumar por semana, los píxeles de océano (sin dato en ERA5-Land) se contaban como 0 mm,
   y las celdas que tocan la costa quedaban promediadas con esos ceros. Varias celdas de Arica tenían la mitad
   o un cuarto de su precipitación, entre ellas dos de las más pobladas (~31 mil y ~29 mil habitantes).

Temperatura y humedad no cambian (salvo 2 celdas de borde sin población, < 0,3 °C).

Precipitación anual ponderada por población:

| Año  | Antes de la corrección 2 | Corregido |
|------|--------------------------|-----------|
PRECIP_TABLE

## Advertencias

- **Años disponibles: solo 2021, 2024 y 2025.** En 2019, 2020, 2022 y 2023 el `tp_sum` del repositorio todavía
  tiene el error 1 (inflado ~10–15×). Los datos horarios de esos años no están en este computador; se enviarán
  cuando se regeneren. Temperatura y humedad de esos años están bien. Si tienes copias antiguas de esos
  parquet, no uses su `tp_sum`.
- **ERA5-Land sobreestima la llovizna en la costa de Arica.** Incluso corregido, da ~330 mm/año en Arica
  ciudad (2021), con ~300 días/año con más de 0,1 mm, máximo en invierno (jun–ago) y ningún día sobre 5 mm.
  Arica registra del orden de 1 mm/año. Es un sesgo conocido del reanálisis (llovizna/camanchaca), no del
  procesamiento. Usa `tp_sum` con cautela: como mucho como índice relativo, y conviene revisar los
  resultados sin precipitación.
- **Unidades y horario.** `tp_sum` está en metros por semana (×1000 = mm). Los días son días UTC, no hora de
  Chile. Al 31 de diciembre le falta la última hora (23–24 UTC) porque está en el archivo del año siguiente.
- **Semanas de borde.** El número de semana se asigna día a día dentro del año calendario, así que algunas
  semanas de inicio/fin de año no tienen 7 días. Esto afecta sobre todo a `tp_sum` (que es una suma):

  | Año  | Semana | Días |
  |------|--------|------|
  | 2021 | 52     | 6 (26–31 dic) |
  | 2021 | 53     | 2 (1–2 ene; en rigor pertenecen a la semana 53 de 2020) |
  | 2024 | 1      | 9 (1–6 ene + 29–31 dic) |
  | 2025 | 1      | 4 (1–4 ene) |
  | 2025 | 53     | 4 (28–31 dic) |

- `tmin_c` / `tmax_c` son el mínimo / máximo semanal de la temperatura **media diaria**, no las extremas
  horarias. Lo mismo para `rh_min` / `rh_max`.
