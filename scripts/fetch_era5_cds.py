"""Optional high-resolution ECMWF ERA5 (0.25 deg, 1940-2026) downloader via Copernicus CDS API.

Requirements:
  1. Create a free account at https://cds.climate.copernicus.eu
  2. Accept the ERA5 dataset terms on the CDS website
  3. Save your API token in ~/.cdsapirc:
       url: https://cds.climate.copernicus.eu/api
       key: <YOUR-PERSONAL-ACCESS-TOKEN>
  4. Install cdsapi (`uv add cdsapi`) and run:
       uv run python scripts/fetch_era5_cds.py
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parent.parent
ERA5_DIR = PROJECT_ROOT / "data" / "raw" / "era5"
ERA5_DIR.mkdir(parents=True, exist_ok=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch ERA5 0.25-deg monthly SST & Solar Radiation from Copernicus CDS")
    parser.add_argument("--start-year", type=int, default=1940)
    parser.add_argument("--end-year", type=int, default=datetime.now(timezone.utc).year)
    args = parser.parse_args()

    cdsapirc = Path.home() / ".cdsapirc"
    if not cdsapirc.exists():
        print("Missing ~/.cdsapirc. To download 0.25-deg ERA5 grids:")
        print("  1. Register free at https://cds.climate.copernicus.eu")
        print("  2. Put your API key in ~/.cdsapirc:")
        print("       url: https://cds.climate.copernicus.eu/api")
        print("       key: <YOUR-CDS-API-TOKEN>")
        return 1

    try:
        import cdsapi  # type: ignore
    except ImportError:
        print("cdsapi is not installed. Run: uv add cdsapi")
        return 1

    client = cdsapi.Client()
    years = [str(y) for y in range(args.start_year, args.end_year + 1)]
    months = [f"{m:02d}" for m in range(1, 13)]

    out_nc = ERA5_DIR / f"era5_sst_ssrd_monthly_{args.start_year}_{args.end_year}.nc"
    print(f"Requesting ERA5 0.25-deg monthly SST + Surface Solar Radiation ({args.start_year}-{args.end_year}) -> {out_nc.name}")
    client.retrieve(
        "reanalysis-era5-single-levels-monthly-means",
        {
            "product_type": ["monthly_averaged_reanalysis"],
            "variable": [
                "sea_surface_temperature",
                "surface_solar_radiation_downwards",
            ],
            "year": years,
            "month": months,
            "time": ["00:00"],
            "data_format": "netcdf",
            "download_format": "unarchived",
        },
        str(out_nc),
    )
    print(f"Downloaded ERA5 archive to {out_nc}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
