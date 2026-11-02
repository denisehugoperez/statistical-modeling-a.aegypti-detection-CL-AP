#!/usr/bin/env python3
"""
Enrich a climate dataset (from generate_climate_dataset.py) with population.

Population is allocated from manzanas by area-weighted intersection with the grid.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import geopandas as gpd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Add population by grid cell to a climate GeoParquet dataset.",
    )
    parser.add_argument(
        "--climate",
        required=True,
        help="Input climate GeoParquet (from generate_climate_dataset.py).",
    )
    parser.add_argument(
        "--manzanas",
        default="../data/processed/manzanas_censales.gpkg",
        help="Input manzanas GeoPackage with population column.",
    )
    parser.add_argument(
        "--grid-id-col",
        default="grid_id",
        help="Grid ID column name in climate dataset.",
    )
    parser.add_argument(
        "--pop-col",
        default="n_per",
        help="Population column name in manzanas dataset.",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Output GeoParquet path (default: input name + _population).",
    )
    return parser.parse_args()


def compute_population_by_grid(
    grid: gpd.GeoDataFrame,
    manz: gpd.GeoDataFrame,
    grid_id_col: str,
    pop_col: str,
) -> gpd.GeoDataFrame:
    if grid.crs is None:
        raise ValueError("Grid has no CRS; please assign one.")

    manz = manz.to_crs(grid.crs)

    grid = grid[[grid_id_col, "geometry"]].copy()
    manz = manz[[pop_col, "geometry"]].copy()

    # Clean invalid geometries
    grid["geometry"] = grid["geometry"].buffer(0)
    manz["geometry"] = manz["geometry"].buffer(0)

    # Compute original manzana areas
    manz["manz_area"] = manz.geometry.area
    manz = manz[manz["manz_area"] > 0].copy()

    # Intersect manzanas with grid
    intersections = gpd.overlay(manz, grid, how="intersection")

    # Overlap area per intersection
    intersections["overlap_area"] = intersections.geometry.area

    # Proportion of each manzana allocated to this grid cell
    intersections["weight"] = intersections["overlap_area"] / intersections["manz_area"]

    # Allocate population
    intersections["pop_alloc"] = intersections[pop_col] * intersections["weight"]

    # Sum per grid cell
    grid_pop = (
        intersections.groupby(grid_id_col, as_index=False)["pop_alloc"]
        .sum()
        .rename(columns={"pop_alloc": "population"})
    )
    return grid_pop


def main() -> None:
    args = parse_args()

    climate_path = Path(args.climate)
    out_path = Path(args.out) if args.out else climate_path.with_stem(
        f"{climate_path.stem}_population"
    )

    print(f"[Load] Climate dataset: {climate_path}")
    climate = gpd.read_parquet(climate_path)
    if args.grid_id_col not in climate.columns:
        raise ValueError(f"Missing grid id column: {args.grid_id_col}")

    print(f"[Load] Manzanas dataset: {args.manzanas}")
    manz = gpd.read_file(args.manzanas)
    if args.pop_col not in manz.columns:
        raise ValueError(f"Missing population column: {args.pop_col}")

    grid = climate[[args.grid_id_col, "geometry"]].drop_duplicates(
        subset=[args.grid_id_col]
    )

    print("[Population] Allocating population to grid cells...")
    total_pop_in = float(manz[args.pop_col].sum())
    grid_pop = compute_population_by_grid(
        grid=grid,
        manz=manz,
        grid_id_col=args.grid_id_col,
        pop_col=args.pop_col,
    )
    total_pop_out = float(grid_pop["population"].sum())
    if total_pop_in > 0:
        diff = total_pop_out - total_pop_in
        pct = (diff / total_pop_in) * 100
        print(
            "[QA] Population sum check: "
            f"in={total_pop_in:.2f}, out={total_pop_out:.2f}, "
            f"diff={diff:.2f} ({pct:+.3f}%)"
        )
        if abs(pct) > 1.0:
            print("[QA][WARN] Population allocation differs by more than 1%.")

    print("[Merge] Adding population to climate dataset...")
    climate = climate.merge(grid_pop, on=args.grid_id_col, how="left")
    climate["population"] = climate["population"].fillna(0)
    climate = gpd.GeoDataFrame(climate, geometry="geometry", crs=climate.crs)

    climate.to_parquet(out_path, index=False)
    print(f"[Done] Wrote enriched dataset: {out_path}")


if __name__ == "__main__":
    main()
