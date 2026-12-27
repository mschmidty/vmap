#!/usr/bin/env python3
"""Extract exact-coordinate non-BLM/FIA/NEON plots from LANDFIRE Public LFRDB (.accdb).

Reads dtPoints, dtVisits, lutdtVisitsSourceID, dtStands, dtCommunities, and
dtSpecies from one or more LANDFIRE Public LFRDB Access databases, filters to a
geographic bounding box, minimum year, and exact GPS/non-fuzzed location methods,
and writes compact Parquet files for R ingestion.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path
from access_parser import AccessParser


ALLOWED_AGENCIES = {"NPS", "USFS"}
BAD_LOC_SUBSTRINGS = ("fuzz", "swap", "cent", "trs", "county", "quad", "unknown")


def _to_float(val) -> float | None:
    if val is None or val == "":
        return None
    try:
        f = float(val)
        # access-parser scales Access Numeric/Decimal values in (0, 1) by 1e18
        if 1e13 <= f < 1e18:
            f /= 1e18
        return f
    except (ValueError, TypeError):
        return None


def _to_int(val) -> int | None:
    if val is None or val == "":
        return None
    try:
        return int(float(val))
    except (ValueError, TypeError):
        return None


def _is_exact_loc(loc_meth) -> bool:
    if loc_meth is None:
        return True
    s = str(loc_meth).strip().lower()
    if not s:
        return True
    return not any(tok in s for tok in BAD_LOC_SUBSTRINGS)


def extract_db(
    accdb_path: Path,
    xmin: float,
    xmax: float,
    ymin: float,
    ymax: float,
    min_year: int,
    max_year: int,
) -> tuple[list[dict], list[dict]]:
    db = AccessParser(str(accdb_path))

    # 1. Source agency lookup
    lut = db.parse_table("lutdtVisitsSourceID")
    src_agency: dict[str, str] = {}
    src_credit: dict[str, str] = {}
    for sid, ag, cr in zip(
        lut.get("SourceID", []),
        lut.get("AgencyCd", []),
        lut.get("DatasetCredit", []),
    ):
        if sid is not None:
            src_agency[str(sid)] = str(ag or "").strip()
            src_credit[str(sid)] = str(cr or "").strip()

    # 2. Visits filtered by year & agency (exclude BLM AIM/LMF, NEON, FIA duplicates)
    vis = db.parse_table("dtVisits")
    valid_visits: dict[str, dict] = {}
    for eid, yr, mo, dy, sid, seid, proto in zip(
        vis.get("EventID", []),
        vis.get("YYYY", []),
        vis.get("MM", []),
        vis.get("DD", []),
        vis.get("SourceID", []),
        vis.get("SourceEventID", []),
        vis.get("Protocol", []),
    ):
        if eid is None:
            continue
        y = _to_int(yr)
        if y is None or y < min_year or y > max_year:
            continue
        sid_s = str(sid or "").strip()
        ag = src_agency.get(sid_s, "")
        cr_lo = src_credit.get(sid_s, "").lower()
        # Keep strictly exact NPS & USFS vegetation plots (exclude FIA/BLM/NEON)
        if ag.upper() not in ALLOWED_AGENCIES:
            continue
        if any(k in cr_lo for k in ("forest inventory and analysis", "fia", "assessment, inventory, and monitoring", "neon", "national ecological observatory")):
            continue
        valid_visits[str(eid)] = {
            "event_id": str(eid),
            "obs_year": y,
            "obs_month": _to_int(mo) or 7,
            "obs_day": _to_int(dy) or 15,
            "source_id": sid_s,
            "agency": ag,
            "source_event_id": str(seid or ""),
            "protocol": str(proto or ""),
        }

    # 3. Points filtered by bbox & non-fuzzed location method
    pts = db.parse_table("dtPoints")
    kept_plots: dict[str, dict] = {}
    for eid, lat, lon, locm in zip(
        pts.get("EventID", []),
        pts.get("Lat", []),
        pts.get("Long", []),
        pts.get("LocMeth", []),
    ):
        eid_s = str(eid or "")
        if eid_s not in valid_visits:
            continue
        la = _to_float(lat)
        lo = _to_float(lon)
        if la is None or lo is None:
            continue
        if not (ymin <= la <= ymax and xmin <= lo <= xmax):
            continue
        if not _is_exact_loc(locm):
            continue
        rec = dict(valid_visits[eid_s])
        rec["lat"] = la
        rec["lon"] = lo
        rec["loc_meth"] = str(locm or "").strip()
        rec["cover_tree_pct"] = None
        rec["cover_shrub_pct"] = None
        rec["tree_hgt_m"] = None
        rec["dom_lifeform"] = ""
        rec["dom_sp"] = ""
        rec["dom_sp_cov"] = None
        kept_plots[eid_s] = rec

    if not kept_plots:
        return [], []

    # 4. Stand cover & height
    st = db.parse_table("dtStands")
    for eid, lftc, srctc, lfsc, lfth, srcth in zip(
        st.get("EventID", []),
        st.get("LFTreeCov", []),
        st.get("SourceTreeCov", []),
        st.get("LFShrubCov", []),
        st.get("LFTreeHgt", []),
        st.get("SourceTreeHgt", []),
    ):
        eid_s = str(eid or "")
        if eid_s not in kept_plots:
            continue
        tc = _to_float(lftc)
        if tc is None or tc < 0:
            tc = _to_float(srctc)
        if tc is not None and tc >= 0:
            kept_plots[eid_s]["cover_tree_pct"] = min(tc, 100.0)
        sc = _to_float(lfsc)
        if sc is not None and sc >= 0:
            kept_plots[eid_s]["cover_shrub_pct"] = min(sc, 100.0)
        th = _to_float(lfth)
        if th is None or th < 0:
            th = _to_float(srcth)
        if th is not None and th >= 0:
            kept_plots[eid_s]["tree_hgt_m"] = th

    # 5. Community dominant species
    cm = db.parse_table("dtCommunities")
    for eid, dlf, dsp, dsc in zip(
        cm.get("EventID", []),
        cm.get("DomLifeform", []),
        cm.get("DomSp", []),
        cm.get("DomSpCov", []),
    ):
        eid_s = str(eid or "")
        if eid_s not in kept_plots:
            continue
        kept_plots[eid_s]["dom_lifeform"] = str(dlf or "").strip()
        kept_plots[eid_s]["dom_sp"] = str(dsp or "").strip()
        kept_plots[eid_s]["dom_sp_cov"] = _to_float(dsc)

    # 6. Species records strictly for kept_plots (+ DomSp fallback when dtSpecies empty)
    sp = db.parse_table("dtSpecies")
    kept_species: list[dict] = []
    seen_eids: set[str] = set()
    for eid, item, sci, lf, abscov, relcov in zip(
        sp.get("EventID", []),
        sp.get("Item", []),
        sp.get("SciName", []),
        sp.get("Lifeform", []),
        sp.get("LFAbsCov", []),
        sp.get("LFRelCov", []),
    ):
        eid_s = str(eid or "")
        if eid_s not in kept_plots:
            continue
        seen_eids.add(eid_s)
        cov = _to_float(abscov)
        if cov is None or cov < 0:
            cov = _to_float(relcov)
        kept_species.append(
            {
                "event_id": eid_s,
                "species_code": str(item or "").strip().upper(),
                "scientific_name": str(sci or "").strip(),
                "lifeform": str(lf or "").strip(),
                "cover_pct": cov if (cov is not None and cov >= 0) else None,
            }
        )

    for eid_s, rec in kept_plots.items():
        if eid_s not in seen_eids and rec.get("dom_sp"):
            kept_species.append(
                {
                    "event_id": eid_s,
                    "species_code": "",
                    "scientific_name": rec["dom_sp"],
                    "lifeform": rec.get("dom_lifeform", ""),
                    "cover_pct": rec.get("dom_sp_cov") or 50.0,
                }
            )

    return list(kept_plots.values()), kept_species


def _write_csv_gz(rows: list[dict], out_path: Path, default_cols: list[str]) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cols = list(rows[0].keys()) if rows else default_cols
    with gzip.open(out_path, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        if rows:
            w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--accdb", nargs="+", required=True)
    ap.add_argument("--out-plots", required=True)
    ap.add_argument("--out-species", required=True)
    ap.add_argument("--xmin", type=float, default=-109.5)
    ap.add_argument("--xmax", type=float, default=-104.5)
    ap.add_argument("--ymin", type=float, default=34.5)
    ap.add_argument("--ymax", type=float, default=43.2)
    ap.add_argument("--min-year", type=int, default=2000)
    ap.add_argument("--max-year", type=int, default=2025)
    args = ap.parse_args()

    all_plots: dict[str, dict] = {}
    all_species: list[dict] = []
    for p_str in args.accdb:
        p = Path(p_str)
        if not p.exists():
            continue
        pl, sp = extract_db(
            p,
            xmin=args.xmin,
            xmax=args.xmax,
            ymin=args.ymin,
            ymax=args.ymax,
            min_year=args.min_year,
            max_year=args.max_year,
        )
        for rec in pl:
            all_plots.setdefault(rec["event_id"], rec)
        all_species.extend(sp)

    plots_list = list(all_plots.values())
    valid_eids = set(all_plots.keys())
    species_list = [s for s in all_species if s["event_id"] in valid_eids]

    _write_csv_gz(
        plots_list,
        Path(args.out_plots),
        ["event_id", "obs_year", "obs_month", "obs_day", "source_id", "agency", "source_event_id", "protocol", "lat", "lon", "loc_meth", "cover_tree_pct", "cover_shrub_pct", "tree_hgt_m", "dom_lifeform", "dom_sp", "dom_sp_cov"],
    )
    _write_csv_gz(
        species_list,
        Path(args.out_species),
        ["event_id", "species_code", "scientific_name", "lifeform", "cover_pct"],
    )
    print(f"Extracted {len(plots_list)} plots and {len(species_list)} species records.")


if __name__ == "__main__":
    main()
