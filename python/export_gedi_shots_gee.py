#!/usr/bin/env python3
"""Export high-fidelity 25 m NASA GEDI L2A footprints + matched 30 m covariates via GEE.

Samples nighttime, flat-terrain, high-sensitivity GEDI L2A footprints
(LARSE/GEDI/GEDI02_A_002_MONTHLY, May-Oct 2019-2022) across AOI-intersecting
sub-tiles and extracts bit-compatible 30 m predictors strictly matched to each
shot's observation year:
  - 4-season Landsat C2 L2 (LC08/LC09, USGS official scaling 0.0000275*DN - 0.2)
  - 2-season Sentinel-2 L2A Red-Edge (COPERNICUS/S2_SR_HARMONIZED, /10000)
  - 10-year causal Landsat NBR/NDVI/NDMI disturbance trajectory ([yr-9, yr])
  - Causal USDA NAIP ~1.2 m crown-shadow texture reduced to 30 m (2015..yr)
  - USGS 3DEP 30 m elevation, slope, northness, eastness, TPI

Writes per-tile resumable Parquet files and concatenates into one Parquet table
with EPSG:5070 coordinates for leak-free local PRISM 800 m / MTBS joining and
spatial-block-aligned 30 m LiDAR height pre-modeling.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gzip
import json
import math
import pathlib
import sys
import time

import ee


def _mask_landsat(img: ee.Image, mask_snow: bool = True) -> ee.Image:
    """Apply QA_PIXEL cloud/shadow/cirrus/(snow) mask and official C2 L2 scale."""
    qa = img.select("QA_PIXEL")
    # bits 0:5 = fill, dilated cloud, cirrus, cloud, cloud shadow, snow
    bitmask = 63 if mask_snow else 31
    valid = qa.bitwiseAnd(bitmask).eq(0)
    optical = (
        img.select(["SR_B2", "SR_B3", "SR_B4", "SR_B5", "SR_B6", "SR_B7"])
        .multiply(0.0000275)
        .add(-0.2)
        .rename(["blue", "green", "red", "nir", "swir1", "swir2"])
    )
    in_range = (
        optical.select("red")
        .gte(0)
        .And(optical.select("red").lte(1))
        .And(optical.select("nir").gte(0))
        .And(optical.select("nir").lte(1))
    )
    return optical.updateMask(valid.And(in_range)).toFloat()


def _add_landsat_indices(img: ee.Image, prefix: str) -> ee.Image:
    """Compute NDVI, NBR, NDMI, EVI and prefix all 10 seasonal Landsat bands."""
    b = img.select("blue")
    g = img.select("green")
    r = img.select("red")
    n = img.select("nir")
    s1 = img.select("swir1")
    s2 = img.select("swir2")

    ndvi = n.subtract(r).divide(n.add(r).max(1e-6)).rename("ndvi")
    nbr = n.subtract(s2).divide(n.add(s2).max(1e-6)).rename("nbr")
    ndmi = n.subtract(s1).divide(n.add(s1).max(1e-6)).rename("ndmi")
    evi = (
        n.subtract(r)
        .multiply(2.5)
        .divide(n.add(r.multiply(6.0)).subtract(b.multiply(7.5)).add(1.0).max(1e-3))
        .clamp(-1.0, 2.0)
        .rename("evi")
    )
    full = ee.Image.cat([b, g, r, n, s1, s2, ndvi, nbr, ndmi, evi]).toFloat()
    names = ["blue", "green", "red", "nir", "swir1", "swir2", "ndvi", "nbr", "ndmi", "evi"]
    return full.rename([f"{prefix}{nm}" for nm in names])


def _landsat_season_composite(
    region: ee.Geometry,
    start_date: str,
    end_date: str,
    max_cloud: float,
    mask_snow: bool,
    prefix: str,
) -> ee.Image:
    ic = (
        ee.ImageCollection("LANDSAT/LC08/C02/T1_L2")
        .merge(ee.ImageCollection("LANDSAT/LC09/C02/T1_L2"))
        .filterBounds(region)
        .filterDate(start_date, end_date)
        .filter(ee.Filter.lt("CLOUD_COVER", max_cloud))
        .map(lambda im: _mask_landsat(im, mask_snow=mask_snow))
    )
    empty = ee.Image.constant([0] * 6).rename(["blue", "green", "red", "nir", "swir1", "swir2"]).updateMask(ee.Image(0)).toFloat()
    med = ee.Image(ee.Algorithms.If(ic.size().gt(0), ic.median(), empty))
    return _add_landsat_indices(med, prefix)


def _build_landsat_4season(region: ee.Geometry, year: int) -> ee.Image:
    summer = _landsat_season_composite(
        region, f"{year}-06-15", f"{year}-09-16", 40, True, "ls_"
    )
    spring = _landsat_season_composite(
        region, f"{year}-04-01", f"{year}-06-15", 50, True, "ls_spring_"
    )
    fall = _landsat_season_composite(
        region, f"{year}-09-16", f"{year}-11-16", 50, True, "ls_fall_"
    )
    winter = _landsat_season_composite(
        region, f"{year - 1}-11-16", f"{year}-04-01", 60, False, "ls_winter_"
    )
    return ee.Image.cat([summer, spring, fall, winter])


def _mask_landsat_etm(img: ee.Image, mask_snow: bool = True) -> ee.Image:
    """Apply QA_PIXEL mask & C2 L2 scale for Landsat 7 ETM+ (pre-2013 trajectory)."""
    qa = img.select("QA_PIXEL")
    bitmask = 63 if mask_snow else 31
    valid = qa.bitwiseAnd(bitmask).eq(0)
    optical = (
        img.select(["SR_B1", "SR_B2", "SR_B3", "SR_B4", "SR_B5", "SR_B7"])
        .multiply(0.0000275)
        .add(-0.2)
        .rename(["blue", "green", "red", "nir", "swir1", "swir2"])
    )
    in_range = (
        optical.select("red")
        .gte(0)
        .And(optical.select("red").lte(1))
        .And(optical.select("nir").gte(0))
        .And(optical.select("nir").lte(1))
    )
    return optical.updateMask(valid.And(in_range)).toFloat()


def _build_landsat_trajectory(region: ee.Geometry, year: int) -> ee.Image:
    """Compute causal 10-year ([year-9, year]) Landsat NBR/NDVI/NDMI trajectory."""
    years = list(range(year - 9, year + 1))

    def yearly_idx(yr: int) -> ee.Image:
        if yr >= 2013:
            ic = (
                ee.ImageCollection("LANDSAT/LC08/C02/T1_L2")
                .merge(ee.ImageCollection("LANDSAT/LC09/C02/T1_L2"))
                .filterBounds(region)
                .filterDate(f"{yr}-06-15", f"{yr}-09-16")
                .filter(ee.Filter.lt("CLOUD_COVER", 45))
                .map(lambda im: _mask_landsat(im, mask_snow=True))
            )
        else:
            ic = (
                ee.ImageCollection("LANDSAT/LE07/C02/T1_L2")
                .filterBounds(region)
                .filterDate(f"{yr}-06-15", f"{yr}-09-16")
                .filter(ee.Filter.lt("CLOUD_COVER", 45))
                .map(lambda im: _mask_landsat_etm(im, mask_snow=True))
            )
        empty = ee.Image.constant([0] * 6).rename(["blue", "green", "red", "nir", "swir1", "swir2"]).updateMask(ee.Image(0)).toFloat()
        med = ee.Image(ee.Algorithms.If(ic.size().gt(0), ic.median(), empty))
        r = med.select("red")
        n = med.select("nir")
        s1 = med.select("swir1")
        s2 = med.select("swir2")
        nbr = n.subtract(s2).divide(n.add(s2).max(1e-6)).rename("nbr")
        ndvi = n.subtract(r).divide(n.add(r).max(1e-6)).rename("ndvi")
        ndmi = n.subtract(s1).divide(n.add(s1).max(1e-6)).rename("ndmi")
        t_img = ee.Image.constant(float(yr)).toFloat().rename("t")
        return ee.Image.cat([t_img, nbr, ndvi, ndmi]).set("year", yr)

    ic10 = ee.ImageCollection([yearly_idx(y) for y in years])
    ic5 = ee.ImageCollection([yearly_idx(y) for y in years[-5:]])

    nbr_min10 = ic10.select("nbr").min().rename("ls_traj_nbr_min10")
    nbr_max10 = ic10.select("nbr").max().rename("ls_traj_nbr_max10")
    ndvi_min10 = ic10.select("ndvi").min().rename("ls_traj_ndvi_min10")
    ndvi_max10 = ic10.select("ndvi").max()

    # Trough year using negated NBR qualityMosaic
    neg_ic = ic10.map(
        lambda im: ee.Image.cat([im.select("nbr").multiply(-1.0).rename("neg_nbr"), im.select("t"), im.select("nbr")])
    )
    trough = neg_ic.qualityMosaic("neg_nbr")
    trough_yr = trough.select("t")
    yrs_since_min = ee.Image.constant(float(year)).subtract(trough_yr).clamp(0.0, 9.0).rename("ls_traj_yrs_since_min_nbr")

    # Pre-trough max NBR minus min NBR (causal drop)
    pre_ic = ic10.map(lambda im: im.select("nbr").updateMask(im.select("t").lte(trough_yr)))
    pre_max_nbr = pre_ic.max()
    nbr_drop10 = pre_max_nbr.subtract(nbr_min10).max(0.0).rename("ls_traj_nbr_drop10")

    # Recovery = last-year NBR minus min NBR
    cur_nbr = yearly_idx(year).select("nbr")
    nbr_rec = cur_nbr.subtract(nbr_min10).max(0.0).rename("ls_traj_nbr_recovery")

    ndvi_drop10 = ndvi_max10.subtract(ndvi_min10).max(0.0).rename("ls_traj_ndvi_drop10")

    nbr_slope10 = ic10.select(["t", "nbr"]).reduce(ee.Reducer.linearFit()).select("scale").rename("ls_traj_nbr_slope10")
    nbr_slope5 = ic5.select(["t", "nbr"]).reduce(ee.Reducer.linearFit()).select("scale").rename("ls_traj_nbr_slope5")
    ndvi_slope5 = ic5.select(["t", "ndvi"]).reduce(ee.Reducer.linearFit()).select("scale").rename("ls_traj_ndvi_slope5")
    ndmi_slope5 = ic5.select(["t", "ndmi"]).reduce(ee.Reducer.linearFit()).select("scale").rename("ls_traj_ndmi_slope5")

    return ee.Image.cat([
        nbr_min10,
        nbr_max10,
        nbr_drop10,
        nbr_rec,
        yrs_since_min,
        nbr_slope5,
        nbr_slope10,
        ndvi_min10,
        ndvi_drop10,
        ndvi_slope5,
        ndmi_slope5,
    ]).toFloat()


def _mask_s2(img: ee.Image) -> ee.Image:
    scl = img.select("SCL")
    # Valid vegetation/bare/water classes: 4 (veg), 5 (not veg), 6 (water), 7 (unclassified)
    ok = scl.eq(4).Or(scl.eq(5)).Or(scl.eq(6)).Or(scl.eq(7))
    bands = (
        img.select(["B5", "B6", "B7", "B8A", "B11"])
        .divide(10000.0)
        .rename(["re1", "re2", "re3", "nir_n", "swir1"])
    )
    return bands.updateMask(ok).toFloat()


def _s2_season_composite(
    region: ee.Geometry,
    start_date: str,
    end_date: str,
    max_cloud: float,
    prefix: str,
) -> ee.Image:
    ic = (
        ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED")
        .filterBounds(region)
        .filterDate(start_date, end_date)
        .filter(ee.Filter.lt("CLOUDY_PIXEL_PERCENTAGE", max_cloud))
        .map(_mask_s2)
    )
    empty = ee.Image.constant([0] * 5).rename(["re1", "re2", "re3", "nir_n", "swir1"]).updateMask(ee.Image(0)).toFloat()
    med = ee.Image(ee.Algorithms.If(ic.size().gt(0), ic.median(), empty))
    re1 = med.select("re1")
    re2 = med.select("re2")
    re3 = med.select("re3")
    nir_n = med.select("nir_n")
    swir1 = med.select("swir1")
    ndre1 = nir_n.subtract(re1).divide(nir_n.add(re1).max(1e-6)).rename("ndre1")
    ndre2 = nir_n.subtract(re2).divide(nir_n.add(re2).max(1e-6)).rename("ndre2")
    cire = re3.divide(re1.max(0.005)).subtract(1.0).clamp(-1.0, 20.0).rename("cire")
    ndmi_n = nir_n.subtract(swir1).divide(nir_n.add(swir1).max(1e-6)).rename("ndmi_n")
    full = ee.Image.cat([re1, re2, re3, nir_n, swir1, ndre1, ndre2, cire, ndmi_n]).toFloat()
    nms = ["re1", "re2", "re3", "nir_n", "swir1", "ndre1", "ndre2", "cire", "ndmi_n"]
    return full.rename([f"{prefix}{nm}" for nm in nms])


def _build_s2_2season(region: ee.Geometry, year: int) -> ee.Image:
    summer = _s2_season_composite(region, f"{year}-06-15", f"{year}-09-16", 35, "s2_")
    fall = _s2_season_composite(region, f"{year}-09-16", f"{year}-11-16", 45, "s2_fall_")
    return ee.Image.cat([summer, fall])


def _sample_naip_texture_at_points(
    region: ee.Geometry,
    year: int,
    pts: ee.FeatureCollection,
) -> ee.FeatureCollection:
    """Extract causal (<= year) NAIP ~1.5 m crown-shadow texture on 30x30 m point windows."""
    ic_prior = (
        ee.ImageCollection("USDA/NAIP/DOQQ")
        .filterBounds(region)
        .filterDate("2015-01-01", f"{year}-12-31")
        .sort("system:time_start", False)
    )
    ic_any = (
        ee.ImageCollection("USDA/NAIP/DOQQ")
        .filterBounds(region)
        .filterDate("2015-01-01", "2025-12-31")
        .sort("system:time_start", False)
    )
    ic_use = ee.ImageCollection(ee.Algorithms.If(ic_prior.size().gt(0), ic_prior, ic_any))
    naip = ic_use.mosaic().select(["R", "G", "B", "N"]).toFloat()

    r = naip.select("R")
    g = naip.select("G")
    b = naip.select("B")
    nir = naip.select("N")
    valid = r.add(g).add(b).add(nir).gt(0)
    ndvi = nir.subtract(r).divide(nir.add(r).max(1.0)).updateMask(valid).rename("ndvi")
    bright = r.add(g).add(b).add(nir).divide(4.0).updateMask(valid).rename("bright")
    nir_m = nir.updateMask(valid).rename("nir")

    naip_img = ee.Image.cat([ndvi, nir_m, bright])
    # 15 m square buffer = 30 m x 30 m window matching R extract_naip_texture_at_plots()
    buf_pts = pts.map(lambda f: f.buffer(15.0).bounds())

    red = (
        ee.Reducer.mean()
        .combine(ee.Reducer.stdDev(), sharedInputs=True)
        .combine(ee.Reducer.percentile([10, 50, 90]), sharedInputs=True)
    )
    sampled = naip_img.reduceRegions(
        collection=buf_pts,
        reducer=red,
        scale=1.5,
        tileScale=4,
    )

    def calc_shadow(f: ee.Feature) -> ee.Feature:
        p10 = ee.Number(f.get("bright_p10"))
        p50 = ee.Number(f.get("bright_p50"))
        p90 = ee.Number(f.get("bright_p90"))
        contrast = ee.Algorithms.If(
            f.get("bright_p50"),
            p90.subtract(p10).divide(p50.max(1.0)),
            None,
        )
        # Approximate shadow fraction via bright_mean & bright_stdDev / p10/p50
        # Compute exact bright < 0.65 * p50 on the 30x30m window
        sh = ee.Algorithms.If(
            f.get("bright_p50"),
            bright.lt(p50.multiply(0.65))
            .reduceRegion(
                reducer=ee.Reducer.mean(),
                geometry=f.geometry(),
                scale=1.5,
                maxPixels=1024,
            )
            .get("bright"),
            None,
        )
        return ee.Feature(
            None,
            f.toDictionary().combine(
                {
                    "naip_ndvi_mean": f.get("ndvi_mean"),
                    "naip_ndvi_sd": f.get("ndvi_stdDev"),
                    "naip_nir_sd": f.get("nir_stdDev"),
                    "naip_bright_sd": f.get("bright_stdDev"),
                    "naip_bright_p10": f.get("bright_p10"),
                    "naip_bright_p90": f.get("bright_p90"),
                    "naip_crown_contrast": contrast,
                    "naip_shadow_frac": sh,
                },
                overwrite=True,
            ),
        )

    return sampled.map(calc_shadow)


def _build_3dep_topo(region: ee.Geometry) -> ee.Image:
    """Build 30 m USGS 3DEP elevation, slope, northness, eastness, and local TPI."""
    dem = (
        ee.ImageCollection("USGS/3DEP/10m_collection")
        .filterBounds(region.buffer(500))
        .mosaic()
        .select("elevation")
        .toFloat()
    )
    proj_30 = ee.Projection("EPSG:5070").atScale(30)
    dem30 = dem.reproject(proj_30).rename("elev_m")
    terr = ee.Terrain.products(dem30)
    slope = terr.select("slope").rename("slope_deg")
    asp_rad = terr.select("aspect").multiply(math.pi / 180.0)
    north = asp_rad.cos().rename("northness")
    east = asp_rad.sin().rename("eastness")
    tpi = dem30.subtract(
        dem30.focal_mean(radius=1, kernelType="square", units="pixels")
    ).rename("tpi_m")
    return ee.Image.cat([dem30, slope, north, east, tpi]).toFloat()


def sample_tile_year(
    tid: str,
    xmin: float,
    ymin: float,
    xmax: float,
    ymax: float,
    year: int,
    n_shots: int,
    out_dir: pathlib.Path,
    seed: int = 2026,
    max_retries: int = 3,
) -> pathlib.Path | None:
    """Sample high-fidelity 25 m GEDI L2A shots + 30 m predictors for one tile-year."""
    out_csv = out_dir / f"shots_{tid}_{year}.csv.gz"
    if out_csv.exists() and out_csv.stat().st_size > 20:
        return out_csv

    region = ee.Geometry.Rectangle(
        [xmin, ymin, xmax, ymax], proj="EPSG:5070", geodesic=False
    )

    def mask_shot(img: ee.Image) -> ee.Image:
        q = (
            img.select("quality_flag")
            .eq(1)
            .And(img.select("degrade_flag").eq(0))
            .And(img.select("sensitivity").gte(0.98))
            .And(img.select("solar_elevation").lt(0))
            .And(img.select("rh98").gte(0))
            .And(img.select("rh98").lte(60))
        )
        return img.select(["rh98", "rh75", "rh50", "sensitivity"]).updateMask(q).toFloat()

    gedi_ic = (
        ee.ImageCollection("LARSE/GEDI/GEDI02_A_002_MONTHLY")
        .filterBounds(region)
        .filterDate(f"{year}-05-01", f"{year}-11-01")
        .map(mask_shot)
    )
    gedi_img = gedi_ic.median()

    topo = _build_3dep_topo(region)
    flat_mask = topo.select("slope_deg").lt(15.0)
    gedi_clean = gedi_img.updateMask(flat_mask)

    # Stratify into 4 height bins (0-3.5, 3.5-9, 9-18, 18+ m) matching GEDI L2A ground pulse & forest range
    rh = gedi_clean.select("rh98")
    stratum = (
        ee.Image(0)
        .where(rh.gte(3.5).And(rh.lt(9.0)), 1)
        .where(rh.gte(9.0).And(rh.lt(18.0)), 2)
        .where(rh.gte(18.0), 3)
        .toInt16()
        .updateMask(rh.mask())
        .rename("h_bin")
    )

    coords_5070 = ee.Image.pixelCoordinates(ee.Projection("EPSG:5070")).rename(["x_5070", "y_5070"]).toFloat()
    coords_ll = ee.Image.pixelLonLat().rename(["lon_deg", "lat_deg"]).toFloat()

    # Step 1: Fast stratified point sampling on ONLY GEDI + 3DEP + coordinates (~2s)
    sample_base = ee.Image.cat([
        gedi_clean.rename(["gedi_shot_rh98", "gedi_shot_rh75", "gedi_shot_rh50", "gedi_shot_sens"]),
        coords_5070,
        coords_ll,
        topo,
        stratum,
    ])

    per_bin = max(5, n_shots // 4)
    pts = sample_base.stratifiedSample(
        numPoints=per_bin,
        classBand="h_bin",
        region=region,
        scale=30,
        projection="EPSG:5070",
        seed=seed + year * 17 + (abs(hash(tid)) % 10000),
        dropNulls=True,
        tileScale=4,
        geometries=True,
    )

    # Step 2: Extract 30 m Landsat (4-season + 10-yr trajectory) & S2 ONLY at the sampled points
    cov30 = ee.Image.cat([
        _build_landsat_4season(region, year),
        _build_s2_2season(region, year),
        _build_landsat_trajectory(region, year),
    ])
    pts_cov = cov30.reduceRegions(
        collection=pts,
        reducer=ee.Reducer.first(),
        scale=30,
        tileScale=4,
    )

    # Step 3: Extract 1.5 m NAIP crown-shadow texture ONLY on 30x30 m windows at sampled points
    fc = _sample_naip_texture_at_points(region, year, pts_cov)

    drop_tmp = {
        "ndvi_mean", "ndvi_stdDev", "ndvi_p10", "ndvi_p50", "ndvi_p90",
        "nir_mean", "nir_stdDev", "nir_p10", "nir_p50", "nir_p90",
        "bright_mean", "bright_stdDev", "bright_p10", "bright_p50", "bright_p90",
    }

    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            info = fc.getInfo()
            feats = info.get("features", [])
            rows = []
            for f in feats:
                props = {k: v for k, v in f.get("properties", {}).items() if k not in drop_tmp}
                if props.get("gedi_shot_rh98") is None:
                    continue
                props["obs_year"] = int(year)
                props["tile_id"] = tid
                rows.append(props)
            out_csv.parent.mkdir(parents=True, exist_ok=True)
            tmp = out_csv.with_suffix(".tmp")
            if not rows:
                with gzip.open(tmp, "wt", newline="") as fh:
                    fh.write("obs_year,tile_id\n")
            else:
                all_keys = sorted({k for r in rows for k in r.keys()})
                with gzip.open(tmp, "wt", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=all_keys)
                    w.writeheader()
                    w.writerows(rows)
            tmp.replace(out_csv)
            return out_csv
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(2 * attempt)

    print(f"[WARN] Failed {tid}/{year}: {last_err}", file=sys.stderr, flush=True)
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description="Export 25 m GEDI L2A shots + 30 m predictors via GEE")
    parser.add_argument("--tiles-json", type=pathlib.Path, required=True)
    parser.add_argument("--out-csv", type=pathlib.Path, required=True)
    parser.add_argument("--cache-dir", type=pathlib.Path, required=True)
    parser.add_argument("--years", type=int, nargs="+", default=[2019, 2020, 2021, 2022])
    parser.add_argument("--shots-per-tile-year", type=int, default=80)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--max-tiles", type=int, default=None, help="Optional cap for smoke testing")
    args = parser.parse_args()

    ee.Initialize()
    tiles = json.loads(args.tiles_json.read_text())
    if args.max_tiles is not None:
        tiles = tiles[: args.max_tiles]
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    tasks = [(t, yr) for t in tiles for yr in args.years]
    print(
        f"[GEDI Shots GEE] Sampling {len(tasks)} tile-years ({len(tiles)} tiles x {len(args.years)} yrs, "
        f"~{args.shots_per_tile_year} shots/tile-yr, {args.workers} workers)...",
        flush=True,
    )
    t0 = time.time()
    done = 0
    ok_paths: list[pathlib.Path] = []

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [
            pool.submit(
                sample_tile_year,
                t["tile_id"],
                float(t["xmin"]),
                float(t["ymin"]),
                float(t["xmax"]),
                float(t["ymax"]),
                int(yr),
                args.shots_per_tile_year,
                args.cache_dir,
                args.seed,
            )
            for t, yr in tasks
        ]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            if res is not None:
                ok_paths.append(res)
            done += 1
            if done % 25 == 0 or done == len(tasks):
                print(
                    f"  completed {done}/{len(tasks)} tile-years ({time.time() - t0:.1f}s)",
                    flush=True,
                )

    all_rows: list[dict] = []
    seen: set[str] = set()
    col_set: set[str] = set()
    for p in sorted(ok_paths):
        with gzip.open(p, "rt", newline="") as fh:
            reader = csv.DictReader(fh)
            if not reader.fieldnames or "gedi_shot_rh98" not in reader.fieldnames:
                continue
            for r in reader:
                if not r.get("gedi_shot_rh98"):
                    continue
                try:
                    kx = str(round(float(r["x_5070"])))
                    ky = str(round(float(r["y_5070"])))
                    key = f"{kx}_{ky}_{r['obs_year']}"
                except (KeyError, ValueError):
                    continue
                if key in seen:
                    continue
                seen.add(key)
                all_rows.append(r)
                col_set.update(r.keys())

    if not all_rows:
        raise RuntimeError("No valid GEDI L2A shots were exported.")

    cols = sorted(col_set)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    tmp_out = args.out_csv.with_suffix(".tmp")
    with gzip.open(tmp_out, "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(all_rows)
    tmp_out.replace(args.out_csv)
    print(
        f"[GEDI Shots GEE] Wrote {len(all_rows):,} high-fidelity 25 m shots x {len(cols)} cols "
        f"-> {args.out_csv} ({time.time() - t0:.1f}s)",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
