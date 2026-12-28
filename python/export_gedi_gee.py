#!/usr/bin/env python3
"""Export official NASA GEDI L2A + L2B + L4B 500 m structural rasters via GEE.

Builds a growing-season (May-Oct), quality-filtered NASA GEDI composite from:
  - LARSE/GEDI/GEDI02_A_002_MONTHLY (rh98 mean/p90/sd, rh75, rh50, rh25)
  - LARSE/GEDI/GEDI02_B_002_MONTHLY (cover, pai, fhd_normal)
  - LARSE/GEDI/GEDI04_B_002 (1 km gridded aboveground biomass MU & SE)

Downloads lean AOI-intersecting sub-tiles (default 50-60 km) in EPSG:5070 via
ee.Image.getDownloadURL so every request stays well within GEE memory limits,
then mosaics and fills sparse inter-track gaps locally in R.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import pathlib
import sys
import time

import ee
import requests


def build_l2a_mean_image(region: ee.Geometry) -> ee.Image:
    """Build 4-band GEDI L2A 500 m height means image for one sub-tile."""

    def mask_l2a(img: ee.Image) -> ee.Image:
        q = (
            img.select("quality_flag")
            .eq(1)
            .And(img.select("degrade_flag").eq(0))
            .And(img.select("sensitivity").gte(0.95))
        )
        return (
            img.select(["rh98", "rh75", "rh50", "rh25"])
            .updateMask(q)
            .toFloat()
        )

    ic = (
        ee.ImageCollection("LARSE/GEDI/GEDI02_A_002_MONTHLY")
        .filterBounds(region)
        .filter(ee.Filter.calendarRange(5, 10, "month"))
    )
    proj = ic.first().projection()
    l2a_25m = ic.map(mask_l2a).mean().setDefaultProjection(proj)

    return l2a_25m.reduceResolution(
        reducer=ee.Reducer.mean(), bestEffort=True, maxPixels=512
    ).rename(["gedi_rh98_mean", "gedi_rh75_mean", "gedi_rh50_mean", "gedi_rh25_mean"]).toFloat()


def build_l2a_stats_image(region: ee.Geometry) -> ee.Image:
    """Build 2-band GEDI L2A 500 m rh98 p90 and SD image for one sub-tile."""

    def mask_rh98(img: ee.Image) -> ee.Image:
        q = (
            img.select("quality_flag")
            .eq(1)
            .And(img.select("degrade_flag").eq(0))
            .And(img.select("sensitivity").gte(0.95))
        )
        return img.select(["rh98"]).updateMask(q).toFloat()

    ic = (
        ee.ImageCollection("LARSE/GEDI/GEDI02_A_002_MONTHLY")
        .filterBounds(region)
        .filter(ee.Filter.calendarRange(5, 10, "month"))
    )
    proj = ic.first().projection()
    rh98_25m = ic.map(mask_rh98).mean().setDefaultProjection(proj)

    return (
        rh98_25m.reduceResolution(
            reducer=ee.Reducer.stdDev().combine(
                ee.Reducer.percentile([90]), sharedInputs=True
            ),
            bestEffort=True,
            maxPixels=512,
        )
        .rename(["gedi_rh98_sd", "gedi_rh98_p90"])
        .select(["gedi_rh98_p90", "gedi_rh98_sd"])
        .toFloat()
    )


def build_l2b_image(region: ee.Geometry) -> ee.Image:
    """Build 3-band GEDI L2B 500 m cover/PAI/FHD image for one sub-tile."""

    def mask_l2b(img: ee.Image) -> ee.Image:
        q = (
            img.select("l2b_quality_flag")
            .eq(1)
            .And(img.select("degrade_flag").eq(0))
            .And(img.select("algorithmrun_flag").eq(1))
        )
        return (
            img.select(["cover", "pai", "fhd_normal"])
            .updateMask(q)
            .toFloat()
        )

    ic = (
        ee.ImageCollection("LARSE/GEDI/GEDI02_B_002_MONTHLY")
        .filterBounds(region)
        .filter(ee.Filter.calendarRange(5, 10, "month"))
    )
    proj = ic.first().projection()
    l2b_25m = ic.map(mask_l2b).mean().setDefaultProjection(proj)

    return l2b_25m.reduceResolution(
        reducer=ee.Reducer.mean(), bestEffort=True, maxPixels=512
    ).rename(["gedi_cover_mean", "gedi_pai_mean", "gedi_fhd_mean"]).toFloat()


def build_l4b_image() -> ee.Image:
    """Build 2-band official NASA GEDI L4B 1 km gridded biomass image."""
    raw = ee.Image("LARSE/GEDI/GEDI04_B_002")
    ok = raw.select("MU").gte(0)
    return (
        raw.select(["MU", "SE"])
        .updateMask(ok)
        .rename(["gedi_agbd_mean", "gedi_agbd_se"])
        .toFloat()
    )


def fetch_geotiff(
    build_fn,
    xmin: float,
    ymin: float,
    xmax: float,
    ymax: float,
    scale_m: int,
    out_tif: pathlib.Path,
    max_retries: int = 3,
    depth: int = 0,
) -> list[pathlib.Path]:
    """Download one GeoTIFF from GEE, auto-splitting into quadrants on OOM."""
    if out_tif.exists() and out_tif.stat().st_size > 1000:
        return [out_tif]

    # Check if already split into 4 quadrants from a previous run
    q_paths = [out_tif.with_name(f"{out_tif.stem}_q{q}.tif") for q in range(4)]
    if all(p.exists() and p.stat().st_size > 1000 for p in q_paths):
        return q_paths

    region = ee.Geometry.Rectangle(
        [xmin, ymin, xmax, ymax], proj="EPSG:5070", geodesic=False
    )
    img = build_fn(region)
    params = {
        "region": region,
        "crs": "EPSG:5070",
        "scale": scale_m,
        "format": "GEO_TIFF",
    }
    last_err: Exception | None = None
    hit_oom = False
    for attempt in range(1, max_retries + 1):
        try:
            url = img.getDownloadURL(params)
            resp = requests.get(url, timeout=240)
            if resp.status_code != 200:
                if "User memory limit exceeded" in resp.text:
                    hit_oom = True
                    break
                raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:300]}")
            out_tif.parent.mkdir(parents=True, exist_ok=True)
            tmp = out_tif.with_suffix(".tif.tmp")
            tmp.write_bytes(resp.content)
            tmp.replace(out_tif)
            return [out_tif]
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(2 * attempt)

    if hit_oom and depth < 2:
        xm = 0.5 * (xmin + xmax)
        ym = 0.5 * (ymin + ymax)
        quads = [
            (xmin, ymin, xm, ym),
            (xm, ymin, xmax, ym),
            (xmin, ym, xm, ymax),
            (xm, ym, xmax, ymax),
        ]
        paths: list[pathlib.Path] = []
        for q, (qx0, qy0, qx1, qy1) in enumerate(quads):
            paths.extend(
                fetch_geotiff(
                    build_fn,
                    qx0,
                    qy0,
                    qx1,
                    qy1,
                    scale_m,
                    q_paths[q],
                    max_retries=max_retries,
                    depth=depth + 1,
                )
            )
        return paths

    raise RuntimeError(f"Failed downloading {out_tif.name}: {last_err}")


def download_tile_pair(
    tid: str,
    xmin: float,
    ymin: float,
    xmax: float,
    ymax: float,
    scale_m: int,
    out_dir: pathlib.Path,
) -> list[pathlib.Path]:
    """Download L2A mean (4b), L2A p90/sd (2b), and L2B (3b) 500 m GeoTIFFs."""
    out: list[pathlib.Path] = []
    out.extend(
        fetch_geotiff(
            build_l2a_mean_image, xmin, ymin, xmax, ymax, scale_m, out_dir / f"l2am_{tid}.tif"
        )
    )
    out.extend(
        fetch_geotiff(
            build_l2a_stats_image, xmin, ymin, xmax, ymax, scale_m, out_dir / f"l2as_{tid}.tif"
        )
    )
    out.extend(
        fetch_geotiff(
            build_l2b_image, xmin, ymin, xmax, ymax, scale_m, out_dir / f"l2b_{tid}.tif"
        )
    )
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Export NASA GEDI 500 m tiles via GEE")
    parser.add_argument(
        "--tiles-json",
        type=pathlib.Path,
        required=True,
        help="JSON file listing [{tile_id, xmin, ymin, xmax, ymax}] in EPSG:5070",
    )
    parser.add_argument(
        "--bbox",
        type=float,
        nargs=4,
        required=True,
        metavar=("XMIN", "YMIN", "XMAX", "YMAX"),
        help="Full AOI bounding box in EPSG:5070 for single-shot 1 km L4B download",
    )
    parser.add_argument("--scale", type=int, default=500, help="L2A/L2B resolution (m)")
    parser.add_argument("--workers", type=int, default=6, help="Parallel GEE download workers")
    parser.add_argument("--out-dir", type=pathlib.Path, required=True, help="Output directory")
    parser.add_argument("--project", type=str, default=None, help="Optional GEE GCP project ID")
    args = parser.parse_args()

    if args.project:
        ee.Initialize(project=args.project)
    else:
        ee.Initialize()

    tiles = json.loads(args.tiles_json.read_text())
    args.out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    # 1. Download official NASA GEDI L4B 1 km gridded biomass in one fast call
    xmin, ymin, xmax, ymax = args.bbox
    l4b_paths = fetch_geotiff(
        lambda _reg: build_l4b_image(),
        xmin,
        ymin,
        xmax,
        ymax,
        scale_m=1000,
        out_tif=args.out_dir / "l4b_1km.tif",
    )
    l4b_path = l4b_paths[0]
    print(
        f"[GEDI GEE] Downloaded L4B 1 km ({l4b_path.stat().st_size / 1e6:.2f} MB) in {time.time() - t0:.1f}s",
        flush=True,
    )

    # 2. Download AOI-intersecting 500 m L2A & L2B sub-tiles in parallel
    print(
        f"[GEDI GEE] Exporting {len(tiles)} AOI sub-tiles at {args.scale}m ({args.workers} workers)...",
        flush=True,
    )
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [
            pool.submit(
                download_tile_pair,
                t["tile_id"],
                float(t["xmin"]),
                float(t["ymin"]),
                float(t["xmax"]),
                float(t["ymax"]),
                args.scale,
                args.out_dir,
            )
            for t in tiles
        ]
        for fut in concurrent.futures.as_completed(futs):
            fut.result()
            done += 1
            if done % 10 == 0 or done == len(tiles):
                print(
                    f"  completed {done}/{len(tiles)} sub-tiles ({time.time() - t0:.1f}s)",
                    flush=True,
                )

    print(f"[GEDI GEE] Export finished in {time.time() - t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
