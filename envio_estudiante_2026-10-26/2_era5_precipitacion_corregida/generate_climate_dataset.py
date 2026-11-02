#!/usr/bin/env python3
"""
Build temperature + altitude parquet files and merge them.

This script reproduces the non-plotting work from:
  - notebooks/temperature.ipynb
  - notebooks/altitude.ipynb
  - notebooks/temperature_altitude_merge.ipynb
"""

from __future__ import annotations

import argparse
import re
import tempfile
import zipfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rioxarray  # noqa: F401
import xarray as xr
from epiweeks import Week
from rasterstats import zonal_stats
from tqdm.auto import tqdm


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build epiweekly ERA5 stats, altitude stats, and merge them.",
    )
    parser.add_argument(
        "--grid",
        default="../data/processed/arica_clipped_square_24km_grid.gpkg",
        help="Grid file (GeoPackage, Shapefile, etc.).",
    )
    parser.add_argument(
        "--dem",
        default="/media/leo/dataset/raw/geo/elevation/arica_clipped.tif",
        help="Path to DEM raster.",
    )
    parser.add_argument(
        "--era5-dir",
        default="/media/leo/dataset/fonis-dengue-data/era5-land/",
        help="Directory containing ERA5 NetCDF files.",
    )
    parser.add_argument(
        "--region",
        default=None,
        help="COD_REGION to select ERA5 files (uses chile-regions naming).",
    )
    parser.add_argument(
        "--year",
        type=int,
        default=2016,
        help="Year to process.",
    )
    parser.add_argument(
        "--altitude-out",
        default="../data/processed/arica_grid_altitude.parquet",
        help="Output path for altitude stats parquet.",
    )
    parser.add_argument(
        "--temperature-out",
        default=None,
        help="Output path for epiweekly temperature stats parquet.",
    )
    parser.add_argument(
        "--merged-out",
        default=None,
        help="Output path for merged parquet.",
    )
    parser.add_argument(
        "--skip-altitude",
        action="store_true",
        help="Reuse the existing --altitude-out parquet instead of rebuilding it from the DEM.",
    )
    parser.add_argument(
        "--koppen",
        default="../data/external/koppen-chile.gpkg",
        help="Path to Koppen climate GeoPackage (optional).",
    )
    parser.add_argument(
        "--no-koppen",
        action="store_true",
        help="Disable Koppen assignment even if --koppen is set.",
    )
    return parser.parse_args()


def epiweeks_for_years(start_year: int, end_year: int | None = None) -> pd.DataFrame:
    if end_year is None:
        end_year = start_year
    dates = pd.date_range(f"{start_year}-01-01", f"{end_year}-12-31", freq="D")
    df = pd.DataFrame({"date": dates})
    df["epiweekCDC"] = df["date"].apply(lambda d: Week.fromdate(d, system="cdc").week)
    df["epiweekISO"] = df["date"].apply(lambda d: Week.fromdate(d, system="iso").week)
    return df


def normalize_cod_region(value) -> str:
    if value is None:
        raise ValueError("COD_REGION value is missing.")
    s = str(value).strip()
    if s.endswith(".0"):
        s = s[:-2]
    return s


def collect_nc(
    era5_dir: Path, prefix: str, region: str | None = None, year: int | None = None
) -> list[Path]:
    if region is None:
        files = sorted(era5_dir.glob(f"{prefix}_*.nc"))
    else:
        region = normalize_cod_region(region)
        if year is None:
            files = sorted(era5_dir.glob(f"{prefix}_{region}_*.nc"))
        else:
            files = sorted(era5_dir.glob(f"{prefix}_{region}_{year}.nc"))
            files.extend(sorted(era5_dir.glob(f"{prefix}_{region}_{year}_*.nc")))
    if not files:
        return []
    tmpdir = Path(tempfile.mkdtemp(prefix="era5_"))
    nc_files: list[Path] = []
    for f in files:
        with open(f, "rb") as fh:
            magic = fh.read(4)
        if magic == b"PK\x03\x04":
            target_dir = tmpdir / f.stem
            target_dir.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(f, "r") as zf:
                zf.extractall(target_dir)
            nc_files.extend(sorted(target_dir.glob("*.nc")))
        else:
            nc_files.append(f)
    return nc_files


def open_var(nc_files: list[Path]) -> xr.Dataset | None:
    datasets = []
    pattern = re.compile(r"(\d{4})_(\d{2})")
    engine = None
    try:
        import netCDF4  # noqa: F401

        engine = "netcdf4"
    except Exception:
        try:
            import h5netcdf  # noqa: F401

            engine = "h5netcdf"
        except Exception:
            engine = "scipy"

    for p in nc_files:
        ds_i = xr.open_dataset(p, engine=engine, decode_times=False)
        if "valid_time" in ds_i.dims and "time" not in ds_i.dims:
            ds_i = ds_i.rename({"valid_time": "time"})
        if "time" not in ds_i.dims:
            raise ValueError(f"No time dimension found in {p.name}: {list(ds_i.dims)}")
        if not np.issubdtype(ds_i["time"].dtype, np.datetime64):
            name_hint = p.name + " " + p.parent.name
            m = pattern.search(name_hint)
            if m is None:
                raise ValueError(f"Cannot infer year/month from filename or folder: {p}")
            y, mo = int(m.group(1)), int(m.group(2))
            start = pd.Timestamp(y, mo, 1, 0, 0, 0)
            periods = ds_i.sizes["time"]
            time_index = pd.date_range(start, periods=periods, freq="h")
            ds_i = ds_i.assign_coords(time=("time", time_index))
        datasets.append(ds_i)
    if not datasets:
        return None
    ds = xr.concat(datasets, dim="time").sortby("time")
    return ds


def era5_land_daily_precip(tp: xr.DataArray) -> xr.DataArray:
    """Daily total precipitation (m) from ERA5-Land hourly ``tp``.

    ERA5-Land accumulations are cumulative since 00 UTC of the same day: the
    value at hour h is the 00->h total, and the value at 00:00 of day D+1 is
    the 24 h total for day D. Summing the hourly fields therefore sums a
    cumulative curve and inflates weekly totals several-fold. We first
    difference back to per-hour increments, label each increment by the start
    of the hour it covers, and only then aggregate to calendar (UTC) days.

    The 23:00->24:00 increment of the final day in the record is unavailable
    (it lives in the next month's file), so that last day is short one hour.
    """
    inc = tp.diff("time")
    step = tp["time"].diff("time")
    # 01:00 restarts the accumulation, so that value is already the increment.
    # A gap in the record also breaks the difference, so fall back to the raw
    # (since-00-UTC) value there rather than differencing across the gap.
    fresh = (inc["time"].dt.hour == 1) | (step != np.timedelta64(1, "h"))
    inc = xr.where(fresh, tp.isel(time=slice(1, None)), inc)
    inc = inc.assign_coords(time=inc["time"] - pd.Timedelta("1h"))
    inc = inc.clip(min=0)  # guard against tiny negative rounding artefacts
    # min_count=1 keeps all-NaN (ocean) pixels as NaN instead of 0, matching
    # how the temperature and humidity aggregations treat them.
    return inc.resample(time="D").sum(min_count=1)


def build_altitude_stats(grid_path: str, dem_path: str, out_path: str) -> gpd.GeoDataFrame:
    import rasterio

    print(f"[Altitude] Loading grid: {grid_path}")
    grid = gpd.read_file(grid_path)
    print(f"[Altitude] Loading DEM: {dem_path}")
    with rasterio.open(dem_path) as src:
        dem_crs = src.crs
        dem = src.read(1)
        transform = src.transform
        nodata = src.nodata

    grid_dem = grid.to_crs(dem_crs)
    stats = zonal_stats(
        grid_dem,
        dem,
        affine=transform,
        stats=["min", "mean", "max"],
        nodata=nodata,
    )

    grid_dem["alt_min"] = [s["min"] for s in stats]
    grid_dem["alt_mean"] = [s["mean"] for s in stats]
    grid_dem["alt_max"] = [s["max"] for s in stats]

    if "grid_id" not in grid_dem.columns:
        grid_dem = grid_dem.reset_index(drop=True)
        grid_dem["grid_id"] = grid_dem.index

    out_cols = ["grid_id", "alt_min", "alt_mean", "alt_max", "geometry"]
    grid_dem[out_cols].to_parquet(out_path, index=False)
    print(f"[Altitude] Wrote altitude stats: {out_path}")
    return grid_dem[out_cols]


def build_temperature_stats(
    grid_path: str, era5_dir: str, year: int, out_path: str, region: str | None
) -> pd.DataFrame:
    print(f"[Temperature] Loading grid: {grid_path}")
    grid = gpd.read_file(grid_path)
    grid = grid.reset_index(drop=True)
    grid["grid_id"] = grid.index
    grid_ll = grid.to_crs("EPSG:4326")

    era5_dir_path = Path(era5_dir)
    print(f"[Temperature] Reading ERA5 files from: {era5_dir_path}")
    t2m_files = collect_nc(era5_dir_path, "era5_land_t2m", region=region, year=year)
    d2m_files = collect_nc(era5_dir_path, "era5_land_d2m", region=region, year=year)
    tp_files = collect_nc(era5_dir_path, "era5_land_tp", region=region, year=year)

    if not t2m_files:
        if region is None:
            raise FileNotFoundError("No ERA5 temperature files found (era5_land_t2m_*.nc)")
        raise FileNotFoundError(
            "No ERA5 temperature files found (era5_land_t2m_<region>_<year>*.nc)"
        )
    print(
        f"[Temperature] Files: t2m={len(t2m_files)} d2m={len(d2m_files)} tp={len(tp_files)}"
    )

    ds_t = open_var(t2m_files)
    if ds_t is None:
        raise FileNotFoundError("Failed to open ERA5 temperature files.")
    ds = ds_t

    if d2m_files:
        ds_d = open_var(d2m_files)
        if ds_d is not None:
            ds = ds.merge(ds_d, join="left", compat="override")

    if tp_files:
        ds_p = open_var(tp_files)
        if ds_p is not None:
            ds = ds.merge(ds_p, join="left", compat="override")

    print(f"[Temperature] Slicing to year {year}")
    # Keep the unsliced hourly precipitation: de-accumulation needs the 00:00
    # sample of 1 January of the following year to close out 31 December.
    tp_hourly = ds["tp"] if "tp" in ds else None
    ds = ds.sel(time=slice(f"{year}-01-01", f"{year}-12-31"))

    t2m_c = ds["t2m"] - 273.15
    daily = t2m_c.resample(time="D").mean()

    if "d2m" in ds:
        d2m_c = ds["d2m"] - 273.15
        d2m_daily = d2m_c.resample(time="D").mean()
        rh = 100 * (
            (6.112 * np.exp((17.67 * d2m_daily) / (d2m_daily + 243.5)))
            / (6.112 * np.exp((17.67 * daily) / (daily + 243.5)))
        )
        rh = rh.clip(0, 100)
        rh.name = "rh2m"

    if "tp" in ds:
        tp_daily = era5_land_daily_precip(tp_hourly).sel(
            time=slice(f"{year}-01-01", f"{year}-12-31")
        )
        tp_daily = tp_daily.reindex(time=daily["time"])

    print("[Temperature] Building epiweek index")
    epi_df = epiweeks_for_years(year)
    epi_map = dict(zip(epi_df["date"].dt.date, epi_df["epiweekCDC"]))
    epiweek = [epi_map[pd.Timestamp(t).date()] for t in daily["time"].values]
    daily = daily.assign_coords(epiweek=("time", epiweek))

    if "rh" in locals():
        rh = rh.assign_coords(epiweek=("time", epiweek))
    if "tp" in ds:
        tp_daily = tp_daily.assign_coords(epiweek=("time", epiweek))

    daily = daily.rio.set_spatial_dims(x_dim="longitude", y_dim="latitude")
    daily = daily.rio.write_crs("EPSG:4326")

    epi_mean = daily.groupby("epiweek").mean("time")
    epi_min = daily.groupby("epiweek").min("time")
    epi_max = daily.groupby("epiweek").max("time")

    if "rh" in locals():
        rh_mean = rh.groupby("epiweek").mean("time")
        rh_min = rh.groupby("epiweek").min("time")
        rh_max = rh.groupby("epiweek").max("time")

    if "tp" in ds:
        # min_count=1 again: a plain sum turns all-NaN (ocean) pixels into 0,
        # and zonal_stats(all_touched=True) then averages those zeros into
        # coastal cells, halving their totals.
        tp_sum = tp_daily.groupby("epiweek").sum("time", min_count=1)

    print("[Temperature] Determining grid cells with data")
    sample = epi_mean.isel(epiweek=0)
    mask = ~np.isnan(sample.values)
    mask = mask.astype(int)

    stats = zonal_stats(
        grid_ll,
        mask,
        affine=sample.rio.transform(),
        stats=["sum"],
        nodata=0,
        all_touched=True,
    )
    grid_ll["valid_px"] = [s["sum"] for s in stats]
    grid_ll["valid_px"] = grid_ll["valid_px"].fillna(0)
    grid_ll["has_data"] = grid_ll["valid_px"] > 0

    records = []
    grid_use = grid_ll[grid_ll["has_data"]].copy()
    for ew in tqdm(epi_mean["epiweek"].values, desc="Epiweeks"):
        da_mean = epi_mean.sel(epiweek=ew)
        da_min = epi_min.sel(epiweek=ew)
        da_max = epi_max.sel(epiweek=ew)

        stats_mean = zonal_stats(
            grid_use,
            da_mean.values,
            affine=da_mean.rio.transform(),
            stats=["mean"],
            nodata=float("nan"),
            all_touched=True,
        )
        stats_min = zonal_stats(
            grid_use,
            da_min.values,
            affine=da_min.rio.transform(),
            stats=["mean"],
            nodata=float("nan"),
            all_touched=True,
        )
        stats_max = zonal_stats(
            grid_use,
            da_max.values,
            affine=da_max.rio.transform(),
            stats=["mean"],
            nodata=float("nan"),
            all_touched=True,
        )

        if "rh" in locals():
            rhm = rh_mean.sel(epiweek=ew)
            rhn = rh_min.sel(epiweek=ew)
            rhx = rh_max.sel(epiweek=ew)
            stats_rh_mean = zonal_stats(
                grid_use,
                rhm.values,
                affine=rhm.rio.transform(),
                stats=["mean"],
                nodata=float("nan"),
                all_touched=True,
            )
            stats_rh_min = zonal_stats(
                grid_use,
                rhn.values,
                affine=rhn.rio.transform(),
                stats=["mean"],
                nodata=float("nan"),
                all_touched=True,
            )
            stats_rh_max = zonal_stats(
                grid_use,
                rhx.values,
                affine=rhx.rio.transform(),
                stats=["mean"],
                nodata=float("nan"),
                all_touched=True,
            )
        else:
            stats_rh_mean = stats_rh_min = stats_rh_max = None

        if "tp" in ds:
            tps = tp_sum.sel(epiweek=ew)
            stats_tp_sum = zonal_stats(
                grid_use,
                tps.values,
                affine=tps.rio.transform(),
                stats=["mean"],
                nodata=float("nan"),
                all_touched=True,
            )
        else:
            stats_tp_sum = None

        for i, (gid, s_mean, s_min, s_max) in enumerate(
            zip(grid_use["grid_id"], stats_mean, stats_min, stats_max)
        ):
            rec = {
                "year": year,
                "epiweek": int(ew),
                "grid_id": gid,
                "tmean_c": s_mean["mean"],
                "tmin_c": s_min["mean"],
                "tmax_c": s_max["mean"],
            }
            if stats_rh_mean is not None:
                rec["rh_mean"] = stats_rh_mean[i]["mean"]
                rec["rh_min"] = stats_rh_min[i]["mean"]
                rec["rh_max"] = stats_rh_max[i]["mean"]
            if stats_tp_sum is not None:
                rec["tp_sum"] = stats_tp_sum[i]["mean"]
            records.append(rec)

    epiweekly_grid = pd.DataFrame.from_records(records)
    epiweekly_grid.to_parquet(out_path, index=False)
    print(f"[Temperature] Wrote epiweekly stats: {out_path}")
    return epiweekly_grid


def merge_temperature_altitude(
    temperature_path: str, altitude_path: str, out_path: str
) -> gpd.GeoDataFrame:
    print(f"[Merge] Loading temperature stats: {temperature_path}")
    temp = pd.read_parquet(temperature_path)
    print(f"[Merge] Loading altitude stats: {altitude_path}")
    alt_gdf = gpd.read_parquet(altitude_path)

    keep_alt = alt_gdf[["grid_id", "alt_min", "alt_mean", "alt_max", "geometry"]].drop_duplicates()
    merged = keep_alt.merge(temp, on="grid_id", how="left")

    cols = [
        "grid_id",
        "year",
        "epiweek",
        "tmean_c",
        "tmin_c",
        "tmax_c",
        "alt_min",
        "alt_mean",
        "alt_max",
        "geometry",
    ]

    for extra in ["rh_mean", "rh_min", "rh_max", "tp_sum"]:
        if extra in merged.columns:
            cols.insert(-1, extra)

    merged = merged[cols]
    merged = gpd.GeoDataFrame(merged, geometry="geometry", crs=alt_gdf.crs)
    merged.to_parquet(out_path, index=False)
    print(f"[Merge] Wrote merged dataset: {out_path}")
    return merged


def assign_koppen(cells: gpd.GeoDataFrame, koppen_path: str) -> gpd.GeoDataFrame:
    print(f"[Koppen] Loading Koppen layer: {koppen_path}")
    koppen = gpd.read_file(koppen_path)
    if "koppen_fin" not in koppen.columns:
        raise ValueError("Koppen layer must contain a 'koppen_fin' column.")

    if cells.crs is None:
        raise ValueError("Cells dataset has no CRS.")
    if koppen.crs is None:
        raise ValueError("Koppen layer has no CRS.")

    koppen = koppen.to_crs(cells.crs)

    print("[Koppen] Assigning categories with centroid join")
    cells_centroids = cells.copy()
    cells_centroids["geometry"] = cells.geometry.centroid
    joined = gpd.sjoin(
        cells_centroids,
        koppen[["koppen_fin", "geometry"]],
        how="left",
        predicate="within",
    )

    missing = joined["koppen_fin"].isna().mean()
    print(f"[Koppen] Missing after centroid join: {missing:.2%}")

    if joined["koppen_fin"].isna().any():
        print("[Koppen] Filling missing with nearest join")
        missing_idx = joined["koppen_fin"].isna()
        nearest = gpd.sjoin_nearest(
            cells_centroids[missing_idx],
            koppen[["koppen_fin", "geometry"]],
            how="left",
        )
        joined.loc[missing_idx, "koppen_fin"] = nearest["koppen_fin"].values

    enriched = cells.copy()
    enriched["koppen_fin"] = joined["koppen_fin"].values
    return enriched


def main() -> None:
    args = parse_args()

    if args.temperature_out is None:
        args.temperature_out = (
            f"../data/processed/era5_land_epiweekly_tstats_{args.year}.parquet"
        )
    if args.merged_out is None:
        args.merged_out = (
            f"../data/processed/era5_weather_altitude_epiweek_{args.year}.parquet"
        )

    if args.skip_altitude:
        print(f"Step 1/3: Reusing existing altitude stats: {args.altitude_out}")
        if not Path(args.altitude_out).exists():
            raise FileNotFoundError(
                f"--skip-altitude was set but {args.altitude_out} does not exist."
            )
    else:
        print("Step 1/3: Building altitude stats parquet...")
        build_altitude_stats(args.grid, args.dem, args.altitude_out)
    print("Step 2/3: Building epiweekly temperature stats parquet...")
    build_temperature_stats(
        args.grid, args.era5_dir, args.year, args.temperature_out, args.region
    )
    print("Step 3/3: Merging temperature + altitude...")
    merged = merge_temperature_altitude(args.temperature_out, args.altitude_out, args.merged_out)

    if args.koppen and not args.no_koppen:
        print("Step 4/4: Assigning Koppen category...")
        merged = assign_koppen(merged, args.koppen)
        merged.to_parquet(args.merged_out, index=False)
        print(f"[Koppen] Updated merged dataset: {args.merged_out}")

    print(f"Done. Output written to: {args.merged_out}")


if __name__ == "__main__":
    main()
