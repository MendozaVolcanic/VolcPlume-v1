#!/usr/bin/env python3
"""
tropomi_extractor.py - Extract SO2 data from Sentinel-5P/TROPOMI for Chilean volcanoes.

Two methods:
  A) earthaccess + netCDF4: Download TROPOMI SO2 L2 from NASA Earthdata (recommended)
  B) Fallback: Query NASA SO2 monitoring / MOUNTS for pre-processed values

Usage:
  python tropomi_extractor.py                  # run Method A for all pilot volcanoes
  python tropomi_extractor.py --method B       # fallback method
  python tropomi_extractor.py --days 7         # last 7 days (default: 3)
  python tropomi_extractor.py --volcano Lascar # single volcano

Requirements (Method A):
  pip install earthaccess netCDF4 numpy pandas

Auth (Method A):
  Set env vars NASA_EARTHDATA_USERNAME and NASA_EARTHDATA_PASSWORD
  OR run `earthaccess.login(strategy="interactive")` once to cache credentials.

Author: VolcPlume-v1 project
"""

import argparse
import csv
import json
import logging
import os
import sys
import tempfile
import shutil
from datetime import datetime, timedelta
from pathlib import Path
from typing import Optional

import numpy as np

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger("tropomi_extractor")

# ---------------------------------------------------------------------------
# Volcano dictionary (10 pilot, expandable to 43)
# ---------------------------------------------------------------------------
VOLCANES = {
    "Laguna del Maule":      {"lat": -36.071, "lon": -70.498},
    "Villarrica":            {"lat": -39.421, "lon": -71.939},
    "Copahue":               {"lat": -37.857, "lon": -71.168},
    "Llaima":                {"lat": -38.712, "lon": -71.734},
    "Nevados de Chillan":    {"lat": -37.411, "lon": -71.352},
    "Calbuco":               {"lat": -41.329, "lon": -72.611},
    "Lascar":                {"lat": -23.367, "lon": -67.736},
    "Puyehue - Cordon Caulle": {"lat": -40.559, "lon": -72.125},
    "Chaiten":               {"lat": -42.839, "lon": -72.650},
    "Hudson":                {"lat": -45.900, "lon": -72.970},
}

# Expansion candidates (uncomment to go to 43):
# VOLCANES_EXTRA = {
#     "Osorno":             {"lat": -41.108, "lon": -72.493},
#     "Lonquimay":          {"lat": -38.377, "lon": -71.586},
#     "Sollipulli":         {"lat": -38.976, "lon": -71.519},
#     "Tupungatito":        {"lat": -33.400, "lon": -69.800},
#     "San Jose":           {"lat": -33.783, "lon": -69.900},
#     "Planchon - Peteroa": {"lat": -35.240, "lon": -70.570},
#     "Cerro Azul - Quizapu": {"lat": -35.653, "lon": -70.761},
#     "Antuco":             {"lat": -37.406, "lon": -71.350},
#     "Callaqui":           {"lat": -37.925, "lon": -71.450},
#     "Tolhuaca":           {"lat": -38.310, "lon": -71.645},
#     "Mocho - Choshuenco": {"lat": -39.927, "lon": -72.027},
#     "Carrán - Los Venados": {"lat": -40.350, "lon": -72.070},
#     "Antillanca":         {"lat": -40.771, "lon": -72.153},
#     "Puntiagudo - Cordón Cenizos": {"lat": -40.969, "lon": -72.264},
#     "Yate":               {"lat": -41.755, "lon": -72.396},
#     "Hornopirén":         {"lat": -41.874, "lon": -72.431},
#     "Huequi":             {"lat": -42.377, "lon": -72.578},
#     "Michinmahuida":      {"lat": -42.793, "lon": -72.439},
#     "Corcovado":          {"lat": -43.190, "lon": -72.080},
#     "Melimoyu":           {"lat": -44.081, "lon": -72.856},
#     "Mentolat":           {"lat": -44.700, "lon": -73.080},
#     "Maca":               {"lat": -45.100, "lon": -73.180},
#     "Cerro Hudson":       {"lat": -45.900, "lon": -72.970},
#     "Lautaro":            {"lat": -49.020, "lon": -73.550},
#     "Viedma":             {"lat": -49.358, "lon": -73.283},
#     "Aguilera":           {"lat": -50.330, "lon": -73.750},
#     "Reclus":             {"lat": -50.964, "lon": -73.586},
#     "Monte Burney":       {"lat": -52.330, "lon": -73.400},
#     "Guallatiri":         {"lat": -18.420, "lon": -69.092},
#     "Isluga":             {"lat": -19.150, "lon": -68.830},
#     "Irruputuncu":        {"lat": -20.730, "lon": -68.560},
#     "Olca - Paruma":      {"lat": -20.930, "lon": -68.480},
#     "San Pedro":          {"lat": -21.880, "lon": -68.400},
# }
# VOLCANES.update(VOLCANES_EXTRA)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
ROI_RADIUS_KM = 20.0
ROI_RADIUS_DEG = ROI_RADIUS_KM / 111.0  # rough conversion at mid-latitudes
SO2_VARIABLE = "sulfurdioxide_total_vertical_column_15km"
SO2_VARIABLE_ALT = "SO2_column_number_density_15km"
ANOMALY_SIGMA = 2.0
BASE_DIR = Path(__file__).resolve().parent
DATOS_DIR = BASE_DIR / "datos"

# TROPOMI collection short name at NASA Earthdata
EARTHDATA_SHORT_NAME = "S5P_L2__SO2____HiR"  # TROPOMI SO2 L2 near real-time
EARTHDATA_SHORT_NAME_ALT = "S5P_L2__SO2____"  # offline product


# ---------------------------------------------------------------------------
# Utility helpers
# ---------------------------------------------------------------------------
def ensure_dir(path: Path) -> Path:
    """Create directory if it does not exist."""
    path.mkdir(parents=True, exist_ok=True)
    return path


def haversine_mask(lat_arr, lon_arr, center_lat, center_lon, radius_km):
    """Return boolean mask for points within *radius_km* of the center."""
    R = 6371.0  # Earth radius in km
    dlat = np.radians(lat_arr - center_lat)
    dlon = np.radians(lon_arr - center_lon)
    a = (
        np.sin(dlat / 2.0) ** 2
        + np.cos(np.radians(center_lat))
        * np.cos(np.radians(lat_arr))
        * np.sin(dlon / 2.0) ** 2
    )
    c = 2.0 * np.arctan2(np.sqrt(a), np.sqrt(1 - a))
    dist = R * c
    return dist <= radius_km


def bbox_for_volcano(lat, lon, pad_deg=None):
    """Return (lon_min, lat_min, lon_max, lat_max) bounding box."""
    if pad_deg is None:
        pad_deg = ROI_RADIUS_DEG
    return (lon - pad_deg, lat - pad_deg, lon + pad_deg, lat + pad_deg)


# ---------------------------------------------------------------------------
# Method A: earthaccess + netCDF4
# ---------------------------------------------------------------------------
def method_a_login():
    """Authenticate with NASA Earthdata via earthaccess."""
    try:
        import earthaccess  # noqa: F811
    except ImportError:
        log.error(
            "earthaccess is not installed. Install it with:\n"
            "  pip install earthaccess\n"
        )
        sys.exit(1)

    # Try env-var strategy first, then netrc, then interactive
    username = os.environ.get("NASA_EARTHDATA_USERNAME", "")
    password = os.environ.get("NASA_EARTHDATA_PASSWORD", "")

    if username and password:
        log.info("Logging in to NASA Earthdata with env-var credentials...")
        try:
            auth = earthaccess.login(strategy="environment")
            if auth.authenticated:
                log.info("Authenticated via environment variables.")
                return auth
        except Exception as exc:
            log.warning("Env-var login failed (%s), trying other strategies...", exc)

    # Try persisted / netrc credentials
    try:
        auth = earthaccess.login(strategy="netrc")
        if auth.authenticated:
            log.info("Authenticated via .netrc.")
            return auth
    except Exception:
        pass

    # Interactive as last resort
    try:
        auth = earthaccess.login(strategy="interactive")
        if auth.authenticated:
            log.info("Authenticated interactively.")
            return auth
    except Exception as exc:
        log.error(
            "Could not authenticate with NASA Earthdata.\n"
            "Set NASA_EARTHDATA_USERNAME and NASA_EARTHDATA_PASSWORD env vars,\n"
            "or run: earthaccess.login(strategy='interactive') in a Python shell.\n"
            "Error: %s",
            exc,
        )
        sys.exit(1)


def method_a_search(volcano_name, lat, lon, start_date, end_date):
    """Search for TROPOMI SO2 granules covering the volcano."""
    import earthaccess

    bbox = bbox_for_volcano(lat, lon)
    log.info(
        "Searching TROPOMI SO2 for %s  bbox=%s  %s to %s",
        volcano_name,
        bbox,
        start_date,
        end_date,
    )

    granules = []
    for short_name in [EARTHDATA_SHORT_NAME, EARTHDATA_SHORT_NAME_ALT]:
        try:
            results = earthaccess.search_data(
                short_name=short_name,
                bounding_box=bbox,
                temporal=(start_date, end_date),
                count=10,
            )
            if results:
                granules.extend(results)
                log.info("  Found %d granules with collection %s", len(results), short_name)
                break
        except Exception as exc:
            log.debug("  Collection %s search failed: %s", short_name, exc)

    if not granules:
        log.warning("  No granules found for %s in date range.", volcano_name)
    return granules


def method_a_extract_so2(nc_path, center_lat, center_lon):
    """
    Open a TROPOMI SO2 L2 netCDF file, extract mean SO2 within ROI.
    Returns dict with stats or None on failure.
    """
    try:
        from netCDF4 import Dataset
    except ImportError:
        log.error("netCDF4 is not installed. Install with: pip install netCDF4")
        return None

    try:
        ds = Dataset(nc_path, "r")
    except Exception as exc:
        log.warning("Cannot open %s: %s", nc_path, exc)
        return None

    try:
        # Navigate the TROPOMI L2 SO2 structure
        product = ds.groups.get("PRODUCT", ds)

        # Latitude / longitude
        lat_var = None
        lon_var = None
        so2_var = None

        # Try standard PRODUCT group structure
        if hasattr(product, "variables"):
            if "latitude" in product.variables:
                lat_var = product.variables["latitude"][:]
                lon_var = product.variables["longitude"][:]

        # Fallback: search recursively
        if lat_var is None:
            for path in [
                "PRODUCT/latitude",
                "PRODUCT/SUPPORT_DATA/GEOLOCATIONS/latitude",
                "/latitude",
            ]:
                try:
                    lat_var = ds[path][:]
                    lon_var = ds[path.replace("latitude", "longitude")][:]
                    break
                except (KeyError, IndexError):
                    continue

        if lat_var is None:
            log.warning("Could not find lat/lon variables in %s", nc_path)
            return None

        # SO2 column
        for var_name in [
            SO2_VARIABLE,
            SO2_VARIABLE_ALT,
            "sulfurdioxide_total_vertical_column",
            "SO2_column_number_density",
        ]:
            for prefix in [
                f"PRODUCT/{var_name}",
                f"PRODUCT/SUPPORT_DATA/DETAILED_RESULTS/{var_name}",
                var_name,
            ]:
                try:
                    so2_var = ds[prefix][:]
                    log.debug("  Using SO2 variable: %s", prefix)
                    break
                except (KeyError, IndexError):
                    continue
            if so2_var is not None:
                break

        if so2_var is None:
            log.warning("Could not find SO2 variable in %s", nc_path)
            # List available variables for debugging
            if hasattr(product, "variables"):
                log.debug("  Available: %s", list(product.variables.keys()))
            return None

        # Squeeze extra dimensions (time dimension is usually size 1)
        lat_arr = np.squeeze(lat_var)
        lon_arr = np.squeeze(lon_var)
        so2_arr = np.squeeze(so2_var)

        # Build ROI mask
        mask = haversine_mask(lat_arr, lon_arr, center_lat, center_lon, ROI_RADIUS_KM)

        # Also mask fill/invalid values
        if hasattr(so2_var, "_FillValue"):
            fill = so2_var._FillValue
            valid = (so2_arr != fill) & np.isfinite(so2_arr) & mask
        else:
            valid = np.isfinite(so2_arr) & mask

        n_pixels = int(np.sum(valid))
        if n_pixels == 0:
            log.debug("  No valid SO2 pixels in ROI for %s", nc_path)
            return None

        so2_roi = so2_arr[valid]

        # Convert from mol/m^2 to DU (1 DU = 2.6867e20 molec/m^2, so mol/m^2 * 6.022e23 / 2.6867e20 = DU)
        # TROPOMI L2 SO2 is in mol/m^2
        conversion_factor = 6.022e23 / 2.6867e20  # mol/m^2 -> DU
        so2_mean_raw = float(np.nanmean(so2_roi))
        so2_max_raw = float(np.nanmax(so2_roi))

        # Check units - if values are already in DU range (0.01 - 100), skip conversion
        if abs(so2_mean_raw) > 1e-3:
            # Likely already in DU or similar unit
            so2_mean_du = so2_mean_raw
            so2_max_du = so2_max_raw
        else:
            so2_mean_du = so2_mean_raw * conversion_factor
            so2_max_du = so2_max_raw * conversion_factor

        # Extract timestamp from file attributes
        time_str = ""
        for attr in ["time_coverage_start", "time_reference"]:
            try:
                time_str = ds.getncattr(attr)
                break
            except AttributeError:
                continue

        return {
            "timestamp": time_str,
            "so2_mean_du": round(so2_mean_du, 4),
            "so2_max_du": round(so2_max_du, 4),
            "n_pixels": n_pixels,
            "file": os.path.basename(nc_path),
        }

    except Exception as exc:
        log.warning("Error processing %s: %s", nc_path, exc)
        return None
    finally:
        try:
            ds.close()
        except Exception:
            pass


def run_method_a(volcanoes: dict, days: int = 3):
    """
    Method A: Use earthaccess to download and process TROPOMI SO2 L2 data.
    Returns dict of {volcano_name: [records]}.
    """
    import earthaccess

    method_a_login()

    end_date = datetime.utcnow().strftime("%Y-%m-%d")
    start_date = (datetime.utcnow() - timedelta(days=days)).strftime("%Y-%m-%d")

    all_results = {}
    tmp_base = Path(tempfile.mkdtemp(prefix="tropomi_"))

    try:
        for vname, vinfo in volcanoes.items():
            lat, lon = vinfo["lat"], vinfo["lon"]
            log.info("=" * 60)
            log.info("Processing: %s (%.3f, %.3f)", vname, lat, lon)

            granules = method_a_search(vname, lat, lon, start_date, end_date)
            if not granules:
                all_results[vname] = []
                continue

            # Download to temp dir
            tmp_dir = ensure_dir(tmp_base / vname.replace(" ", "_"))
            try:
                downloaded = earthaccess.download(granules, str(tmp_dir))
            except Exception as exc:
                log.warning("Download failed for %s: %s", vname, exc)
                all_results[vname] = []
                continue

            records = []
            for fpath in downloaded:
                fpath = str(fpath)
                if not fpath.endswith(".nc"):
                    continue
                rec = method_a_extract_so2(fpath, lat, lon)
                if rec:
                    rec["volcano"] = vname
                    records.append(rec)

            all_results[vname] = records
            log.info("  Extracted %d records for %s", len(records), vname)

    finally:
        # Clean up temp files
        try:
            shutil.rmtree(tmp_base, ignore_errors=True)
        except Exception:
            pass

    return all_results


# ---------------------------------------------------------------------------
# Method B: Fallback - scrape SO2 values from public monitoring pages
# ---------------------------------------------------------------------------
def method_b_query_mounts(volcano_name, lat, lon):
    """
    Query the MOUNTS project API for SO2 emissions data.
    MOUNTS (Monitoring Unrest from Space): http://www.mfranceschelli.org/MOUNTS/
    Falls back to NASA SO2 monitoring page.
    """
    import requests

    records = []

    # --- Attempt 1: NASA SO2 monitoring (NOAA STAR / NASA OMI+TROPOMI) ---
    # The NASA SO2 site provides daily maps; we query the data service.
    noaa_url = "https://satepsanone.nesdis.noaa.gov/pub/volcano/SO2/tropomi/"
    try:
        log.info("  Querying NOAA STAR TROPOMI SO2 for %s ...", volcano_name)
        resp = requests.get(noaa_url, timeout=30)
        if resp.status_code == 200:
            # Parse directory listing for recent .txt or .nc files
            from html.parser import HTMLParser

            class LinkParser(HTMLParser):
                def __init__(self):
                    super().__init__()
                    self.links = []

                def handle_starttag(self, tag, attrs):
                    if tag == "a":
                        for attr_name, attr_val in attrs:
                            if attr_name == "href" and attr_val.endswith((".txt", ".csv", ".nc")):
                                self.links.append(attr_val)

            parser = LinkParser()
            parser.feed(resp.text)
            log.info("  Found %d data files at NOAA STAR", len(parser.links))
            # Could download and parse these; for now log availability
    except Exception as exc:
        log.debug("  NOAA STAR query failed: %s", exc)

    # --- Attempt 2: MOUNTS project REST endpoint ---
    mounts_base = "https://mfranceschelli.org/MOUNTS/api"
    try:
        log.info("  Querying MOUNTS API for %s ...", volcano_name)
        resp = requests.get(
            f"{mounts_base}/so2",
            params={"volcano": volcano_name, "lat": lat, "lon": lon},
            timeout=30,
        )
        if resp.status_code == 200:
            data = resp.json()
            for entry in data.get("data", []):
                records.append({
                    "timestamp": entry.get("date", ""),
                    "so2_mean_du": entry.get("so2_du", 0.0),
                    "so2_max_du": entry.get("so2_max_du", 0.0),
                    "n_pixels": entry.get("n_pixels", -1),
                    "file": "MOUNTS",
                    "volcano": volcano_name,
                })
    except Exception as exc:
        log.debug("  MOUNTS API query failed: %s", exc)

    # --- Attempt 3: Direct TROPOMI quicklook from S5P-PAL ---
    s5p_pal = "https://data-portal.s5p-pal.com/api/v1"
    try:
        log.info("  Querying S5P-PAL for %s ...", volcano_name)
        bbox = bbox_for_volcano(lat, lon)
        params = {
            "product": "L2__SO2___",
            "bbox": f"{bbox[0]},{bbox[1]},{bbox[2]},{bbox[3]}",
            "begin": (datetime.utcnow() - timedelta(days=7)).strftime("%Y-%m-%dT00:00:00"),
            "end": datetime.utcnow().strftime("%Y-%m-%dT23:59:59"),
        }
        resp = requests.get(f"{s5p_pal}/products", params=params, timeout=30)
        if resp.status_code == 200:
            data = resp.json()
            n_products = len(data) if isinstance(data, list) else data.get("count", 0)
            log.info("  S5P-PAL found %d products", n_products)
    except Exception as exc:
        log.debug("  S5P-PAL query failed: %s", exc)

    return records


def run_method_b(volcanoes: dict, days: int = 7):
    """
    Method B fallback: Query public monitoring APIs for SO2 data.
    Returns dict of {volcano_name: [records]}.
    """
    try:
        import requests  # noqa: F811
    except ImportError:
        log.error("requests is not installed. Install with: pip install requests")
        sys.exit(1)

    all_results = {}

    for vname, vinfo in volcanoes.items():
        lat, lon = vinfo["lat"], vinfo["lon"]
        log.info("=" * 60)
        log.info("[Method B] Processing: %s (%.3f, %.3f)", vname, lat, lon)

        records = method_b_query_mounts(vname, lat, lon)
        all_results[vname] = records
        log.info("  Got %d records for %s", len(records), vname)

    return all_results


# ---------------------------------------------------------------------------
# Post-processing: save CSV, detect anomalies, print summary
# ---------------------------------------------------------------------------
def save_timeseries(volcano_name: str, records: list):
    """Append records to datos/{volcano}/so2_timeseries.csv."""
    safe_name = volcano_name.replace(" ", "_").replace("/", "-")
    out_dir = ensure_dir(DATOS_DIR / safe_name)
    csv_path = out_dir / "so2_timeseries.csv"

    fieldnames = ["timestamp", "so2_mean_du", "so2_max_du", "n_pixels", "file", "volcano"]

    # Read existing data to avoid duplicates
    existing_timestamps = set()
    if csv_path.exists():
        try:
            with open(csv_path, "r", newline="", encoding="utf-8") as f:
                reader = csv.DictReader(f)
                for row in reader:
                    existing_timestamps.add(row.get("timestamp", ""))
        except Exception:
            pass

    new_records = [r for r in records if r.get("timestamp", "") not in existing_timestamps]

    if not new_records:
        log.info("  No new records to save for %s", volcano_name)
        return csv_path

    write_header = not csv_path.exists() or csv_path.stat().st_size == 0

    with open(csv_path, "a", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        if write_header:
            writer.writeheader()
        for rec in new_records:
            writer.writerow({k: rec.get(k, "") for k in fieldnames})

    log.info("  Saved %d new records to %s", len(new_records), csv_path)
    return csv_path


def load_full_timeseries(volcano_name: str):
    """Load all historical SO2 data for anomaly detection."""
    safe_name = volcano_name.replace(" ", "_").replace("/", "-")
    csv_path = DATOS_DIR / safe_name / "so2_timeseries.csv"
    if not csv_path.exists():
        return []

    records = []
    with open(csv_path, "r", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                row["so2_mean_du"] = float(row["so2_mean_du"])
                row["so2_max_du"] = float(row["so2_max_du"])
                records.append(row)
            except (ValueError, KeyError):
                continue
    return records


def detect_anomalies(records: list, sigma: float = ANOMALY_SIGMA):
    """
    Flag records where SO2 exceeds mean + sigma * std of the full time series.
    Returns list of anomalous records with added 'anomaly' flag.
    """
    if len(records) < 3:
        return []  # not enough data for meaningful statistics

    values = np.array([r["so2_mean_du"] for r in records])
    mean_val = np.nanmean(values)
    std_val = np.nanstd(values)

    if std_val == 0:
        return []

    threshold = mean_val + sigma * std_val
    anomalies = []

    for rec in records:
        if rec["so2_mean_du"] > threshold:
            rec["anomaly"] = True
            rec["threshold_du"] = round(threshold, 4)
            rec["baseline_mean_du"] = round(mean_val, 4)
            rec["baseline_std_du"] = round(std_val, 4)
            anomalies.append(rec)

    return anomalies


def print_summary(all_results: dict):
    """Print a formatted summary table."""
    print("\n" + "=" * 90)
    print(f"{'TROPOMI SO2 EXTRACTION SUMMARY':^90}")
    print(f"{'Date: ' + datetime.utcnow().strftime('%Y-%m-%d %H:%M UTC'):^90}")
    print("=" * 90)
    print(
        f"{'Volcano':<30} {'Records':>8} {'Mean SO2':>10} {'Max SO2':>10} "
        f"{'Anomaly':>8} {'Status':>12}"
    )
    print("-" * 90)

    total_anomalies = 0

    for vname, records in all_results.items():
        n_rec = len(records)
        if n_rec == 0:
            print(f"{vname:<30} {'0':>8} {'N/A':>10} {'N/A':>10} {'--':>8} {'NO DATA':>12}")
            continue

        values = [r["so2_mean_du"] for r in records if isinstance(r.get("so2_mean_du"), (int, float))]
        max_values = [r["so2_max_du"] for r in records if isinstance(r.get("so2_max_du"), (int, float))]

        mean_so2 = np.nanmean(values) if values else 0
        max_so2 = max(max_values) if max_values else 0

        # Load full history for anomaly detection
        full_history = load_full_timeseries(vname)
        anomalies = detect_anomalies(full_history)
        n_anomalies = len(anomalies)
        total_anomalies += n_anomalies

        status = "ALERT" if n_anomalies > 0 else "normal"
        anomaly_str = str(n_anomalies) if n_anomalies > 0 else "--"

        print(
            f"{vname:<30} {n_rec:>8} {mean_so2:>10.3f} {max_so2:>10.3f} "
            f"{anomaly_str:>8} {status:>12}"
        )

    print("-" * 90)
    print(f"Total volcanoes: {len(all_results)}  |  Total anomalies: {total_anomalies}")
    print("=" * 90)

    # Print anomaly details
    if total_anomalies > 0:
        print("\nANOMALY DETAILS:")
        print("-" * 70)
        for vname in all_results:
            full_history = load_full_timeseries(vname)
            anomalies = detect_anomalies(full_history)
            for a in anomalies:
                print(
                    f"  {vname}: {a.get('timestamp', '?')}  "
                    f"SO2={a['so2_mean_du']:.3f} DU  "
                    f"(threshold={a.get('threshold_du', '?')} DU, "
                    f"baseline={a.get('baseline_mean_du', '?')} +/- {a.get('baseline_std_du', '?')})"
                )
        print()

    # Save summary JSON
    summary_path = DATOS_DIR / "last_extraction_summary.json"
    ensure_dir(DATOS_DIR)
    summary = {
        "extraction_time": datetime.utcnow().isoformat() + "Z",
        "total_volcanoes": len(all_results),
        "total_anomalies": total_anomalies,
        "volcanoes": {
            vname: {
                "n_records": len(recs),
                "has_data": len(recs) > 0,
            }
            for vname, recs in all_results.items()
        },
    }
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    log.info("Summary saved to %s", summary_path)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description="Extract TROPOMI SO2 data for Chilean volcanoes.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python tropomi_extractor.py                      # Method A, all volcanoes, last 3 days
  python tropomi_extractor.py --method B           # Fallback method
  python tropomi_extractor.py --days 7             # Last 7 days
  python tropomi_extractor.py --volcano Lascar     # Single volcano
  python tropomi_extractor.py --list               # List available volcanoes
        """,
    )
    parser.add_argument(
        "--method",
        choices=["A", "B"],
        default="A",
        help="Extraction method: A=earthaccess (default), B=web fallback",
    )
    parser.add_argument(
        "--days",
        type=int,
        default=3,
        help="Number of days to look back (default: 3)",
    )
    parser.add_argument(
        "--volcano",
        type=str,
        default=None,
        help="Process a single volcano by name",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="List available volcanoes and exit",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable debug logging",
    )
    args = parser.parse_args()

    if args.verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    if args.list:
        print("Available volcanoes:")
        for i, (name, info) in enumerate(VOLCANES.items(), 1):
            print(f"  {i:2d}. {name:<30} ({info['lat']:.3f}, {info['lon']:.3f})")
        sys.exit(0)

    # Select volcanoes
    if args.volcano:
        # Fuzzy match
        matches = {k: v for k, v in VOLCANES.items() if args.volcano.lower() in k.lower()}
        if not matches:
            log.error("Volcano '%s' not found. Use --list to see available volcanoes.", args.volcano)
            sys.exit(1)
        target_volcanoes = matches
    else:
        target_volcanoes = VOLCANES

    log.info("TROPOMI SO2 Extractor - Method %s", args.method)
    log.info("Volcanoes: %d  |  Days: %d", len(target_volcanoes), args.days)
    log.info("Output directory: %s", DATOS_DIR)

    # Run extraction
    if args.method == "A":
        all_results = run_method_a(target_volcanoes, days=args.days)
    else:
        all_results = run_method_b(target_volcanoes, days=args.days)

    # Save time series
    for vname, records in all_results.items():
        if records:
            save_timeseries(vname, records)

    # Print summary
    print_summary(all_results)


if __name__ == "__main__":
    main()
