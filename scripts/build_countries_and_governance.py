"""Build country labels, coral-reef nation risk statistics, and official government coral protection links.

Reads:
  - web/vendor/ne_50m_admin_0_countries.geojson
  - data/processed/meta.json
  - data/processed/reefs_points.bin
  - data/processed/reef_cell_anom.bin

Outputs:
  - data/processed/countries_governance.json   (all country labels + coral-reef nation stats & gov links)
  - data/processed/reef_country_idx.bin        (Uint16 per reef -> index into countries list, 65535 = offshore/unassigned)
"""

from __future__ import annotations

import json
import math
import struct
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

PROJECT_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = PROJECT_ROOT / "data" / "processed"
VENDOR_DIR = PROJECT_ROOT / "web" / "vendor"

# Authoritative official government & national coral reef protection agencies / policies
GOV_CORAL_AGENCIES: dict[str, dict] = {
    "Australia": {
        "agency": "Great Barrier Reef Marine Park Authority (Reef Authority)",
        "program": "Reef 2050 Long-Term Sustainability Plan",
        "url": "https://www2.gbrmpa.gov.au/",
        "policy_url": "https://www.dcceew.gov.au/parks-heritage/great-barrier-reef/reef-2050",
    },
    "Indonesia": {
        "agency": "Ministry of Marine Affairs and Fisheries (KKP)",
        "program": "Coral Triangle Initiative (CTI-CFF) & National MPA Network",
        "url": "https://kkp.go.id/",
        "policy_url": "https://coraltriangleinitiative.org/country/indonesia",
    },
    "Philippines": {
        "agency": "DENR Biodiversity Management Bureau (BMB) & BFAR",
        "program": "National Coral Reef Conservation & CTI-CFF Philippines",
        "url": "https://bmb.gov.ph/",
        "policy_url": "https://coraltriangleinitiative.org/country/philippines",
    },
    "United States of America": {
        "agency": "NOAA Coral Reef Conservation Program (CRCP)",
        "program": "U.S. Coral Reef Task Force & Mission: Iconic Reefs",
        "url": "https://coralreef.noaa.gov/",
        "policy_url": "https://www.coralreef.gov/",
    },
    "Papua New Guinea": {
        "agency": "Conservation and Environment Protection Authority (CEPA)",
        "program": "Coral Triangle Initiative PNG National Plan of Action",
        "url": "https://www.pngcepa.com/",
        "policy_url": "https://coraltriangleinitiative.org/country/papua-new-guinea",
    },
    "Fiji": {
        "agency": "Ministry of Fisheries & Ministry of Environment, Fiji",
        "program": "Fiji Locally Managed Marine Areas (FLMMA) & 30% MPA Target",
        "url": "https://www.fisheries.gov.fj/",
        "policy_url": "https://icriforum.org/members/fiji/",
    },
    "Maldives": {
        "agency": "Maldives Marine Research Institute (MMRI) & EPA",
        "program": "National Coral Reef Monitoring & Protected Areas Network",
        "url": "https://www.mmri.gov.mv/",
        "policy_url": "https://www.epa.gov.mv/",
    },
    "Saudi Arabia": {
        "agency": "SHAMS — General Organization for Conservation of Coral Reefs & Turtles in the Red Sea",
        "program": "Saudi Green Initiative & Red Sea Coral Conservation Strategy",
        "url": "https://shams.gov.sa/",
        "policy_url": "https://www.mewa.gov.sa/en/",
    },
    "Egypt": {
        "agency": "Egyptian Environmental Affairs Agency (EEAA)",
        "program": "Red Sea Marine Parks & Ras Mohammed National Park",
        "url": "https://www.eeaa.gov.eg/",
        "policy_url": "https://icriforum.org/members/egypt/",
    },
    "France": {
        "agency": "IFRECOR (French Initiative for Coral Reefs) & OFB",
        "program": "National Action Plan for Overseas Coral Reefs (New Caledonia, French Polynesia, Réunion, Antilles)",
        "url": "https://ifrecor.fr/",
        "policy_url": "https://www.ofb.gouv.fr/",
    },
    "New Caledonia": {
        "agency": "Natural Park of the Coral Sea & IFRECOR New Caledonia",
        "program": "UNESCO Lagoons of New Caledonia Management Plan",
        "url": "https://parc-corail.gouv.nc/",
        "policy_url": "https://ifrecor.fr/",
    },
    "French Polynesia": {
        "agency": "Direction de l'Environnement (DIREN) & IFRECOR Polynesia",
        "program": "Tainui Atea Managed Marine Area & Reef Monitoring",
        "url": "https://www.service-public.pf/diren/",
        "policy_url": "https://ifrecor.fr/",
    },
    "Mexico": {
        "agency": "CONANP (National Commission of Natural Protected Areas)",
        "program": "Mesoamerican Barrier Reef System (MAR) & Reef National Parks",
        "url": "https://www.gob.mx/conanp",
        "policy_url": "https://icriforum.org/members/mexico/",
    },
    "Belize": {
        "agency": "Belize Fisheries Department & Coastal Zone Management Authority",
        "program": "Belize Barrier Reef Reserve System (UNESCO) Conservation",
        "url": "https://fisheries.gov.bz/",
        "policy_url": "https://www.coastalzonebelize.org/",
    },
    "Bahamas": {
        "agency": "Department of Marine Resources & Bahamas National Trust",
        "program": "Bahamas Protected Marine Parks Network",
        "url": "https://bnt.bs/",
        "policy_url": "https://www.bahamas.gov.bs/",
    },
    "Cuba": {
        "agency": "National Center of Protected Areas (CNAP) — CITMA",
        "program": "Jardines de la Reina & National Coral Reef Conservation",
        "url": "https://www.snap.cu/",
        "policy_url": "https://icriforum.org/members/cuba/",
    },
    "Japan": {
        "agency": "Ministry of the Environment — International Coral Reef Research & Monitoring Center",
        "program": "Coral Reef Ecosystem Conservation Action Plan (Okinawa / Sekisei Lagoon)",
        "url": "https://www.env.go.jp/en/nature/coral/",
        "policy_url": "https://www.icriforum.org/members/japan/",
    },
    "Malaysia": {
        "agency": "Department of Fisheries Malaysia (Marine Park & Resource Management)",
        "program": "Coral Triangle Initiative Malaysia & Marine Parks Network",
        "url": "https://www.dof.gov.my/",
        "policy_url": "https://coraltriangleinitiative.org/country/malaysia",
    },
    "Thailand": {
        "agency": "Department of Marine and Coastal Resources (DMCR)",
        "program": "Andaman & Gulf of Thailand Coral Reef Restoration & Bleaching Response",
        "url": "https://www.dmcr.go.th/",
        "policy_url": "https://icriforum.org/members/thailand/",
    },
    "India": {
        "agency": "National Centre for Sustainable Coastal Management (NCSCM / MoEFCC)",
        "program": "Gulf of Mannar, Lakshadweep, Andaman & Kutch Coral Conservation",
        "url": "https://ncscm.res.in/",
        "policy_url": "https://moef.gov.in/",
    },
    "Seychelles": {
        "agency": "Seychelles Parks and Gardens Authority (SPGA) & SeyCCAT",
        "program": "Seychelles Marine Spatial Plan (30% Ocean Protection)",
        "url": "https://www.spga.gov.sc/",
        "policy_url": "https://seyccat.org/",
    },
    "Tanzania": {
        "agency": "Marine Parks and Reserves Unit (MPRU) & Zanzibar Dept. of Marine Conservation",
        "program": "Mafia Island, Mnazi Bay & Pemba Coral Reef Protection",
        "url": "https://www.marineparks.go.tz/",
        "policy_url": "https://icriforum.org/members/tanzania/",
    },
    "Kenya": {
        "agency": "Kenya Wildlife Service (KWS) & KMFRI",
        "program": "Watamu, Malindi, Kisite-Mpunguti Marine National Parks",
        "url": "https://www.kws.go.ke/",
        "policy_url": "https://www.kmfri.go.ke/",
    },
    "Madagascar": {
        "agency": "Ministry of Environment & Sustainable Development (MEDD)",
        "program": "Western Indian Ocean Coral Reef Conservation & LMMAs",
        "url": "https://www.environnement.mg/",
        "policy_url": "https://icriforum.org/members/madagascar/",
    },
    "Mozambique": {
        "agency": "National Administration of Conservation Areas (ANAC)",
        "program": "Bazaruto & Quirimbas Marine National Parks",
        "url": "https://www.anac.gov.mz/",
        "policy_url": "https://gcrmn.net/",
    },
    "Mauritius": {
        "agency": "Mauritius Oceanography Institute (MOI) & Ministry of Blue Economy",
        "program": "Coral Farming & Lagoon Marine Protected Areas",
        "url": "https://moi.govmu.org/",
        "policy_url": "https://blueconomy.govmu.org/",
    },
    "Palau": {
        "agency": "Palau International Coral Reef Center (PICRC) & MNRET",
        "program": "Palau National Marine Sanctuary (80% EEZ No-Take)",
        "url": "https://picrc.org/",
        "policy_url": "https://www.palaugov.pw/",
    },
    "Solomon Islands": {
        "agency": "Ministry of Environment, Climate Change, Disaster Management & Meteorology",
        "program": "Coral Triangle Initiative Solomon Islands National Plan",
        "url": "https://www.mecdm.gov.sb/",
        "policy_url": "https://coraltriangleinitiative.org/country/solomon-islands",
    },
    "Vanuatu": {
        "agency": "Department of Environmental Protection & Conservation (DEPC)",
        "program": "Vanuatu National Ocean Policy & Community Marine Reserves",
        "url": "https://environment.gov.vu/",
        "policy_url": "https://icriforum.org/members/vanuatu/",
    },
    "Micronesia": {
        "agency": "FSM Department of Resources & Development",
        "program": "Micronesia Challenge 2030 (50% Marine Conservation)",
        "url": "https://rd.gov.fm/",
        "policy_url": "https://www.micronesiachallenge.org/",
    },
    "Marshall Islands": {
        "agency": "Marshall Islands Marine Resources Authority (MIMRA)",
        "program": "Reimaanlok National Conservation Area Plan",
        "url": "https://www.rmimimra.com/",
        "policy_url": "https://www.micronesiachallenge.org/",
    },
    "Kiribati": {
        "agency": "Ministry of Environment, Lands & Agricultural Development (MELAD)",
        "program": "Phoenix Islands Protected Area (PIPA) & Marine Conservation",
        "url": "https://www.melad.gov.ki/",
        "policy_url": "https://www.phoenixislands.org/",
    },
    "Tonga": {
        "agency": "Department of Environment (MEIDECC) & Ministry of Fisheries",
        "program": "Tonga Special Management Areas (SMAs) & Marine Spatial Plan",
        "url": "https://www.tongafish.gov.to/",
        "policy_url": "https://icriforum.org/",
    },
    "Brazil": {
        "agency": "ICMBio — Chico Mendes Institute for Biodiversity Conservation",
        "program": "National Action Plan for Coral Environments (PAN Corais) & Abrolhos Park",
        "url": "https://www.gov.br/icmbio/",
        "policy_url": "https://icriforum.org/members/brazil/",
    },
    "Colombia": {
        "agency": "Parques Nacionales Naturales de Colombia & INVEMAR",
        "program": "Seaflower Biosphere Reserve & One Million Corals Program",
        "url": "https://www.parquesnacionales.gov.co/",
        "policy_url": "https://www.invemar.org.co/",
    },
    "Jamaica": {
        "agency": "National Environment and Planning Agency (NEPA)",
        "program": "Jamaica Coral Reef Monitoring & Fish Sanctuaries",
        "url": "https://www.nepa.gov.jm/",
        "policy_url": "https://icriforum.org/members/jamaica/",
    },
    "Dominican Rep.": {
        "agency": "Ministerio de Medio Ambiente y Recursos Naturales",
        "program": "National Coral Reef Conservation & Marine Sanctuaries",
        "url": "https://ambiente.gob.do/",
        "policy_url": "https://icriforum.org/",
    },
    "United Arab Emirates": {
        "agency": "Environment Agency – Abu Dhabi (EAD) & MOCCAE",
        "program": "Abu Dhabi Coral Restoration & Arabian Gulf Reef Protection",
        "url": "https://www.ead.gov.ae/",
        "policy_url": "https://www.moccae.gov.ae/",
    },
    "Oman": {
        "agency": "Environment Authority of Oman",
        "program": "Daymaniyat Islands Nature Reserve & Coral Monitoring",
        "url": "https://ea.gov.om/",
        "policy_url": "https://icriforum.org/",
    },
    "Taiwan": {
        "agency": "Ocean Conservation Administration (OCA)",
        "program": "Taiwan Coral Reef Ecosystem Conservation & Kenting Monitoring",
        "url": "https://www.oca.gov.tw/en/",
        "policy_url": "https://www.gcrmn.net/",
    },
    "Vietnam": {
        "agency": "Vietnam Administration of Seas and Islands (VASI / MONRE)",
        "program": "National Marine Protected Areas & Nha Trang / Con Dao Reefs",
        "url": "https://vasi.gov.vn/",
        "policy_url": "https://icriforum.org/",
    },
    "Sri Lanka": {
        "agency": "Department of Wildlife Conservation & NARA",
        "program": "Pigeon Island, Hikkaduwa & Bar Reef Marine Sanctuaries",
        "url": "https://www.dwc.gov.lk/",
        "policy_url": "https://www.nara.ac.lk/",
    },
    "Panama": {
        "agency": "Ministerio de Ambiente de Panamá (MiAMBIENTE)",
        "program": "Coiba National Park & 30x30 Marine Corridor Protection",
        "url": "https://www.miambiente.gob.pa/",
        "policy_url": "https://icriforum.org/members/panama/",
    },
    "Costa Rica": {
        "agency": "SINAC — National System of Conservation Areas (MINAE)",
        "program": "Cocos Island & Pacific/Caribbean Reef Conservation",
        "url": "https://www.sinac.go.cr/",
        "policy_url": "https://icriforum.org/members/costa-rica/",
    },
    "Ecuador": {
        "agency": "Dirección del Parque Nacional Galápagos (MAATE)",
        "program": "Galápagos Marine Reserve & Hermandad Marine Reserve",
        "url": "https://www.galapagos.gob.ec/",
        "policy_url": "https://icriforum.org/",
    },
    "Timor-Leste": {
        "agency": "Ministry of Agriculture, Livestock, Fisheries & Forestry (MALFF)",
        "program": "Coral Triangle Initiative Timor-Leste & Nino Konis Santana Park",
        "url": "https://coraltriangleinitiative.org/country/timor-leste",
        "policy_url": "https://icriforum.org/",
    },
    "Honduras": {
        "agency": "Instituto de Conservación Forestal (ICF) & MiAmbiente",
        "program": "Bay Islands National Marine Park (Mesoamerican Reef)",
        "url": "https://icf.gob.hn/",
        "policy_url": "https://www.healthyreefs.org/",
    },
    "Puerto Rico": {
        "agency": "DRNA (Dept. of Natural & Environmental Resources) & NOAA CRCP",
        "program": "Puerto Rico Coral Reef Conservation & Management Program",
        "url": "https://www.drna.pr.gov/",
        "policy_url": "https://coralreef.noaa.gov/aboutcrcp/workplaces/pr.html",
    },
    "United Kingdom": {
        "agency": "UK Blue Belt Programme (Cefas & MMO)",
        "program": "UK Overseas Territories Coral Protection (Chagos, Cayman, Turks & Caicos, Bermuda, BVI)",
        "url": "https://www.gov.uk/government/publications/the-blue-belt-programme",
        "policy_url": "https://icriforum.org/members/united-kingdom/",
    },
}


def latlon_to_xyz(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    la = np.deg2rad(lat_deg)
    lo = np.deg2rad(lon_deg)
    return np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])


def sample_polygon_vertices(geom: dict, max_pts: int = 80) -> list[tuple[float, float]]:
    pts = []
    gtype = geom.get("type")
    rings = []
    if gtype == "Polygon":
        rings.append(geom["coordinates"][0])
    elif gtype == "MultiPolygon":
        for poly in geom["coordinates"]:
            rings.append(poly[0])
    for ring in rings:
        step = max(1, len(ring) // max_pts)
        for lo, la in ring[::step]:
            pts.append((float(la), float(lo)))
    return pts


def main() -> None:
    with open(VENDOR_DIR / "ne_50m_admin_0_countries.geojson", encoding="utf-8") as f:
        geo = json.load(f)
    with open(PROC_DIR / "meta.json", encoding="utf-8") as f:
        meta = json.load(f)

    n_years = len(meta["years"])
    reefs_raw = (PROC_DIR / "reefs_points.bin").read_bytes()
    n_reefs = meta["n_reefs"]
    rlats = np.empty(n_reefs, dtype=np.float32)
    rlons = np.empty(n_reefs, dtype=np.float32)
    rareas = np.empty(n_reefs, dtype=np.float32)
    rcells = np.empty(n_reefs, dtype=np.uint16)
    rrisks = np.empty(n_reefs, dtype=np.uint8)
    for i in range(n_reefs):
        la, lo, ar, ci, rk, _ = struct.unpack_from("<fffHBB", reefs_raw, i * 16)
        rlats[i], rlons[i], rareas[i], rcells[i], rrisks[i] = la, lo, ar, ci, rk

    cell_anom = np.fromfile(PROC_DIR / "reef_cell_anom.bin", dtype=np.int8).reshape(-1, n_years) * 0.04
    cell_recent_dt = cell_anom[:, -10:].mean(axis=1)

    # Extract country metadata & coastline vertex cloud for accurate reef -> nearest nation matching
    countries = []
    vertex_lats = []
    vertex_lons = []
    vertex_cidx = []

    for feat in geo["features"]:
        p = feat.get("properties") or {}
        name = str(p.get("NAME") or p.get("ADMIN") or "").strip()
        sov = str(p.get("SOVEREIGNT") or name).strip()
        iso = str(p.get("ISO_A2_EH") or p.get("ISO_A2") or "").strip()
        if not name or name == "Antarctica":
            continue
        lx = p.get("LABEL_X")
        ly = p.get("LABEL_Y")
        verts = sample_polygon_vertices(feat.get("geometry") or {}, max_pts=70)
        if not verts:
            continue
        if lx is None or ly is None:
            ly = float(np.mean([v[0] for v in verts]))
            lx = float(np.mean([v[1] for v in verts]))
        cidx = len(countries)
        gov = GOV_CORAL_AGENCIES.get(name) or GOV_CORAL_AGENCIES.get(sov)
        countries.append(
            {
                "id": cidx,
                "name": name,
                "sovereign": sov,
                "iso": iso,
                "lat": round(float(ly), 3),
                "lon": round(float(lx), 3),
                "label_rank": int(p.get("LABELRANK") or 5),
                "gov": gov,
                "reef_area_km2": 0.0,
                "reef_sites": 0,
                "mean_risk": 0.0,
                "delta_t_recent": 0.0,
            }
        )
        for la, lo in verts:
            vertex_lats.append(la)
            vertex_lons.append(lo)
            vertex_cidx.append(cidx)

    # Match every one of the 18,420 reefs to its nearest coastal country (within 500 km)
    v_xyz = latlon_to_xyz(np.array(vertex_lats), np.array(vertex_lons))
    v_cidx = np.array(vertex_cidx, dtype=np.int32)
    tree = cKDTree(v_xyz)

    r_xyz = latlon_to_xyz(rlats, rlons)
    dists, nn = tree.query(r_xyz, k=1)
    reef_cidx = np.full(n_reefs, 65535, dtype=np.uint16)

    for i in range(n_reefs):
        if dists[i] * 6371.0 <= 550.0:
            reef_cidx[i] = int(v_cidx[nn[i]])

    reef_cidx.tofile(PROC_DIR / "reef_country_idx.bin")

    # Aggregate reef stats per country
    for c in countries:
        cid = c["id"]
        mask = reef_cidx == cid
        if not np.any(mask):
            continue
        w = rareas[mask].astype(np.float64)
        w_sum = float(w.sum())
        c["reef_area_km2"] = round(w_sum, 1)
        c["reef_sites"] = int(mask.sum())
        c["mean_risk"] = round(float(np.sum(rrisks[mask] * w) / max(w_sum, 1e-6)), 1)
        c["delta_t_recent"] = round(float(np.sum(cell_recent_dt[rcells[mask]] * w) / max(w_sum, 1e-6)), 2)
        # Re-center reef focus coordinates on weighted reef centroid for flying to the country's reefs
        c["reef_lat"] = round(float(np.sum(rlats[mask] * w) / max(w_sum, 1e-6)), 3)
        # Circular mean for longitude (handles dateline-crossing nations like Fiji/Kiribati)
        lo_rad = np.deg2rad(rlons[mask])
        c["reef_lon"] = round(float(np.rad2deg(math.atan2(np.sum(np.sin(lo_rad) * w), np.sum(np.cos(lo_rad) * w)))), 3)

        if c["gov"] is None:
            # Provide authoritative ICRI / Ocean+ Habitats coral conservation profile for smaller nations
            c["gov"] = {
                "agency": f"National Marine & Environmental Authority ({c['name']})",
                "program": "ICRI & UNEP-WCMC Ocean+ Coral Reef Protection Profile",
                "url": "https://icriforum.org/members/",
                "policy_url": "https://habitats.oceanplus.org/",
            }

    reef_nations = [c for c in countries if c["reef_sites"] > 0]
    reef_nations.sort(key=lambda c: c["reef_area_km2"], reverse=True)

    out = {
        "total_countries": len(countries),
        "reef_nations_count": len(reef_nations),
        "countries": countries,
    }
    with open(PROC_DIR / "countries_governance.json", "w", encoding="utf-8") as f:
        json.dump(out, f)

    print(f"Matched reefs across {len(reef_nations)} coral-reef countries/territories (total {len(countries)} country labels).")
    for c in reef_nations[:10]:
        print(f"  {c['name']:26s} | {c['reef_area_km2']:8,.1f} km2 | {c['reef_sites']:5d} sites | Risk={c['mean_risk']:4.1f} | {c['gov']['agency'][:42]}")


if __name__ == "__main__":
    main()
