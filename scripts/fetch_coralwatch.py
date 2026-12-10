"""Fetch real citizen-science diver bleaching surveys directly from CoralWatch (UQ / ALA BioCollect).

Uses BioCollect's public unauthenticated endpoints:
  1. /ws/bioactivity/map?projectId=9c55416c-f56a-4917-a65e-da1d64a851f7&hub=coralwatch
     -> recent global survey locations, site names, and activity IDs
  2. /coralwatch/bioActivity/index/<activityId>
     -> embedded survey JSON containing Coral Health Chart scores (1-6), coral growth forms,
        water temperature, and survey date.

Outputs:
  - data/processed/coralwatch_surveys.json
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import re
import sys
from pathlib import Path
import requests

PROJECT_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = PROJECT_ROOT / "data" / "processed"
PROC_DIR.mkdir(parents=True, exist_ok=True)

CORALWATCH_PROJECT_ID = "9c55416c-f56a-4917-a65e-da1d64a851f7"
MAP_URL = "https://biocollect.ala.org.au/ws/bioactivity/map"
DETAIL_URL = "https://biocollect.ala.org.au/coralwatch/bioActivity/index/{aid}"
ACTIVITY_RE = re.compile(r"var activity = JSON\.parse\('((?:\\.|[^'\\])*)'\);")


def parse_color_num(code: str | None) -> float | None:
    if not code:
        return None
    m = re.search(r"([1-6](?:\.\d+)?)", str(code))
    return float(m.group(1)) if m else None


def fetch_survey_detail(aid: str, session: requests.Session) -> dict | None:
    try:
        r = session.get(DETAIL_URL.format(aid=aid), timeout=18)
        if r.status_code != 200:
            return None
        idx = r.text.find("var activity = JSON.parse('")
        if idx < 0:
            return None
        line = r.text[idx:].splitlines()[0]
        end_idx = line.rfind("');")
        if end_idx < 0:
            return None
        raw_js = line[len("var activity = JSON.parse('") : end_idx].encode("utf-8").decode("unicode_escape")
        act = json.loads(raw_js)
        outputs = act.get("outputs") or []
        if not outputs:
            return None
        data = outputs[0].get("data") or {}
        obs = data.get("coralObservations") or []
        scores = []
        lightest = []
        darkest = []
        types: dict[str, int] = {}
        for item in obs:
            l_v = parse_color_num(item.get("colourCodeLightest"))
            d_v = parse_color_num(item.get("colourCodeDarkest"))
            avg_v = parse_color_num(item.get("colourCodeAverage"))
            if l_v is not None and d_v is not None:
                scores.append(0.5 * (l_v + d_v))
                lightest.append(l_v)
                darkest.append(d_v)
            elif avg_v is not None and avg_v >= 1.0:
                scores.append(avg_v)
            ct = item.get("typeOfCoral") or item.get("coralType")
            if ct:
                types[str(ct)] = types.get(str(ct), 0) + 1

        for entry in (data.get("typeOfCoralRecordLevelCount") or []):
            parts = str(entry).split("|||")
            if len(parts) == 3:
                try:
                    types[parts[1]] = max(types.get(parts[1], 0), int(parts[2]))
                except ValueError:
                    pass

        wtemp = data.get("waterTemperatureInDegreesCelcius")
        try:
            wtemp_f = round(float(wtemp), 1) if wtemp not in (None, "", "null") else None
        except (ValueError, TypeError):
            wtemp_f = None
        if wtemp_f is not None and not (12.0 <= wtemp_f <= 38.0):
            wtemp_f = None

        date_str = str(data.get("eventDate") or data.get("surveyDate") or act.get("plannedStartDate") or outputs[0].get("lastUpdated") or "")[:10]
        return {
            "date": date_str,
            "avg_score": round(sum(scores) / len(scores), 2) if scores else None,
            "min_score": round(min(lightest), 1) if lightest else None,
            "max_score": round(max(darkest), 1) if darkest else None,
            "coral_count": len(obs) if obs else sum(types.values()),
            "water_temp_c": wtemp_f,
            "activity_type": data.get("activity") or "Survey",
            "coral_types": types,
        }
    except Exception:
        return None


def main() -> int:
    session = requests.Session()
    session.headers.update({"User-Agent": "CoralReefMonitor/1.0"})

    print("1. Fetching recent CoralWatch global diver survey locations from ALA BioCollect...")
    raw_acts = []
    for offset in range(0, 800, 200):
        r = session.get(
            MAP_URL,
            params={
                "projectId": CORALWATCH_PROJECT_ID,
                "hub": "coralwatch",
                "max": 200,
                "offset": offset,
            },
            timeout=25,
        )
        r.raise_for_status()
        batch = r.json().get("activities") or []
        if not batch:
            break
        raw_acts.extend(batch)
        print(f"   ... fetched {len(raw_acts)} survey stubs")

    # Deduplicate by site (keep most recent survey per unique reef location so globe coverage is rich)
    by_site: dict[str, dict] = {}
    for a in raw_acts:
        coords = a.get("coordinates")
        if not coords or len(coords) < 2:
            continue
        try:
            lon = float(coords[0])
            lat = float(coords[1])
        except (ValueError, TypeError):
            continue
        if not (-40 <= lat <= 40 and -180 <= lon <= 180):
            continue
        sites = a.get("sites") or []
        site_name = sites[0].get("name") if sites else a.get("name") or "CoralWatch Site"
        site_key = f"{round(lat, 2)},{round(lon, 2)}"
        if site_key not in by_site:
            by_site[site_key] = {
                "activity_id": a["activityId"],
                "site_name": str(site_name).strip(),
                "lat": round(lat, 5),
                "lon": round(lon, 5),
                "survey_count_recent": 1,
            }
        else:
            by_site[site_key]["survey_count_recent"] += 1

    unique_sites = list(by_site.values())
    print(f"2. Fetching full Coral Health Chart scores (1-6) for {len(unique_sites)} unique recent diver sites...")

    enriched = []
    with ThreadPoolExecutor(max_workers=12) as pool:
        futs = {pool.submit(fetch_survey_detail, s["activity_id"], session): s for s in unique_sites}
        for fut in as_completed(futs):
            base = futs[fut]
            det = fut.result()
            if det and det.get("avg_score") is not None:
                enriched.append({**base, **det})

    enriched.sort(key=lambda x: x.get("date") or "", reverse=True)
    out = {
        "source": "CoralWatch (University of Queensland / ALA BioCollect)",
        "total_recent_surveys_scanned": len(raw_acts),
        "unique_scored_sites": len(enriched),
        "surveys": enriched,
    }
    dest = PROC_DIR / "coralwatch_surveys.json"
    with open(dest, "w", encoding="utf-8") as f:
        json.dump(out, f)

    bleached = sum(1 for s in enriched if s["avg_score"] <= 2.5)
    stressed = sum(1 for s in enriched if 2.5 < s["avg_score"] < 3.5)
    healthy = sum(1 for s in enriched if s["avg_score"] >= 3.5)
    print(
        f"Done! Saved {len(enriched)} scored CoralWatch diver survey sites to {dest.name} "
        f"(Bleached <=2.5: {bleached}, Stressed 2.5-3.5: {stressed}, Healthy >=3.5: {healthy})"
    )
    if enriched[:3]:
        for s in enriched[:3]:
            print(
                f"  Sample: {s['date']} | {s['site_name'][:42]:42s} | "
                f"Color={s['avg_score']}/6 ({s['coral_count']} corals) | Temp={s['water_temp_c']}°C"
            )
    return 0


if __name__ == "__main__":
    sys.exit(main())
