r"""GEO402: potenzielle Wohnbevoelkerungsexposition aus B-Maske, FLEXTH und Zensus.

# Meine Eingaben vor dem ersten Lauf:
# 1. ZENSUS_CSV: entpackte 100-m-CSV (nicht die Excel-Datensatzbeschreibung).
# 2. AOI_DATEI / AOI_KBS: dieselbe Gebietsgrenze wie in der Hochwasseranalyse.
# 3. EREIGNISSE: Datum und FLEXTH-Ergebnisordner des betreffenden Termins.
#    Im Ordner liegen wassertiefe_FLEXTH_m.tif, tiefen_status.tif und protokoll.json.
#    Der Pfad zur B-Maske wird aus dem Protokoll gelesen. Falls sie verschoben
#    wurde, ergaenze ich im Ereigniseintrag: "b_tif": Path(r"D:\...\..._B.tif").
# 4. Fuer alle vier Termine ergaenze ich EREIGNISSE um die drei weiteren Ordner.
#    Jeder Ordner muss zu seiner eigenen B-Maske und seinem Datum gehoeren.
#
# Installation: python -m pip install -r requirements_bevoelkerung.txt
# Start:        python 07_helmeaue_bevoelkerung.py
# Alternativ:   python 07_helmeaue_bevoelkerung.py --zensus DATEI.csv --aoi AOI.geojson
#               --datum 2024-01-06 --flexth ERGEBNISORDNER
#
# Ich berechne eine raeumliche Exposition, keine tatsaechlichen Schaeden,
# Verletzten, Evakuierten oder anwesenden Personen. Innerhalb jeder 100-m-Zelle
# nehme ich eine gleichmaessige Bevoelkerungsverteilung an. Der Nenner bleibt
# 10.000 m², auch an der AOI-Grenze oder bei fehlenden Beobachtungen.
# Die Rasterpixel werden geometrisch anteilig in EPSG:3035 mit den Zellen
# verschnitten. Die Bevoelkerung wird nicht per Resampling vervielfacht.
# Alle Ausgaben sind auf die in der CSV veroeffentlichten Zellen beschraenkt.
# Fehlende/supprimierte Eintraege werden nicht als nachgewiesen unbewohnt gewertet.
# Tiefenklassen sind Darstellungsgrenzen, keine validierten Schadensklassen.
# Ein Zeitmittel bezeichnet nur den Mittelwert der aufgenommenen Termine.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import sys

# Lokale PROJ-Datenbank statt einer eventuell gesetzten PostGIS-Installation.
_spec = importlib.util.find_spec("rasterio")
if _spec and _spec.origin:
    _proj = Path(_spec.origin).parent / "proj_data"
    if (_proj / "proj.db").is_file():
        os.environ["PROJ_DATA"] = str(_proj)
        os.environ["PROJ_LIB"] = str(_proj)

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.warp import transform, transform_bounds, transform_geom
import shapely
from shapely.geometry import box, mapping, shape
from shapely.geometry.polygon import orient
from shapely.ops import unary_union

# ---------------- Meine Einstellungen ----------------
PROJEKT = Path(__file__).resolve().parent
ZENSUS_CSV = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Inputs\Zensus2022_Bevoelkerungszahl\Zensus2022_Bevoelkerungszahl_100m-Gitter.csv")
AOI_DATEI = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Inputs\Untersuchungsgebiet\untersuchungsgebiet_GEE.geojson")
AOI_KBS = "EPSG:4326"
EREIGNISSE = [
    {"datum": "2024-01-06", "ordner": Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\6_Helmeaue_Wassertiefe_FLEXTH\Wassertiefe_Ergebnisse\Helme_VV_20261122T223336831918Z_20240106_A117_51989_B_DSM_TEST_20261209T163657265004Z")},
    # {"datum": "2023-12-25", "ordner": Path(r"D:\...\Ergebnis_20231225")},
    # {"datum": "2024-01-18", "ordner": Path(r"D:\...\Ergebnis_20240118")},
    # {"datum": "2024-01-30", "ordner": Path(r"D:\...\Ergebnis_20240130")},
]
AUSGABE = PROJEKT / "Bevoelkerung_Ergebnisse"
CSV_ENCODING = "utf-8-sig"
TIEFENGRENZEN_M = (0.5, 1.0)
NAHEZU_VOLLSTAENDIG = 0.95  # Kartenregel: mindestens 95 % der AOI-Zellflaeche.
MAX_RASTERPIXEL = 25_000_000
AREA_TOL = 0.01  # numerische Flaechentoleranz in m², keine Klassifikationsglaettung
LAEA = "EPSG:3035"


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")


def read_aoi(path, crs):
    geo = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    parts = ([f["geometry"] for f in geo.get("features", [])] if geo.get("type") == "FeatureCollection"
             else [geo["geometry"]] if geo.get("type") == "Feature" else [geo])
    source = CRS.from_user_input(crs)
    declared = geo.get("crs", {}).get("properties", {}).get("name")
    if declared:
        d = CRS.from_user_input(declared)
        wgs = (CRS.from_epsg(4326), CRS.from_user_input("OGC:CRS84"))
        if d != source and not (d in wgs and source in wgs):
            raise ValueError("AOI_KBS widerspricht dem KBS im GeoJSON.")
    out = []
    for g in parts:
        p = shape(g)
        if p.geom_type not in ("Polygon", "MultiPolygon") or p.is_empty or not p.is_valid:
            raise ValueError("AOI muss aus gueltigen Polygonen bestehen.")
        if source.is_geographic:
            x1,y1,x2,y2 = p.bounds
            if not (-180 <= x1 <= x2 <= 180 and -90 <= y1 <= y2 <= 90):
                raise ValueError("AOI-Koordinaten passen nicht zu einem geografischen KBS.")
        # Laengere Grenzlinien vor der Projektion unterteilen.
        p = shapely.segmentize(p, 0.001 if source.is_geographic else 100)
        out.append(shape(transform_geom(source, LAEA, mapping(p))))
    aoi = unary_union(out)
    if aoi.is_empty or not aoi.is_valid:
        raise ValueError("Leere/ungueltige AOI.")
    return aoi


def parse_population(value):
    s = str(value).strip().replace("\u00a0", "")
    if s in ("", ".", "..", "...", "-", "/", "x", "X", "NA", "N/A"):
        return None
    s = s.replace(",", ".")
    try:
        v = float(s)
    except ValueError:
        return None
    if not math.isfinite(v) or v < 0:
        return None
    if not v.is_integer():
        raise ValueError(f"Nicht-ganzzahlige Einwohnerzahl {value!r}; CSV-Spalte/Trennzeichen pruefen.")
    return v


def read_census(path, aoi):
    """CSV zeilenweise lesen; ausserhalb der AOI liegende Zellen nicht speichern."""
    path = Path(path)
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    cells, seen, unknown = [], set(), 0
    xmin, ymin, xmax, ymax = aoi.bounds
    with opener(path, "rt", encoding=CSV_ENCODING, newline="") as f:
        sample = f.read(8192); f.seek(0)
        try:
            delimiter = csv.Sniffer().sniff(sample, delimiters=";,\t").delimiter
        except csv.Error:
            delimiter = ";"
        reader = csv.DictReader(f, delimiter=delimiter)
        fields = {n.strip().lower(): n for n in (reader.fieldnames or [])}
        def field(*names):
            for name in names:
                if name.lower() in fields:
                    return fields[name.lower()]
            raise ValueError(f"CSV-Spalte fehlt: {names}. Gefunden: {reader.fieldnames}")
        idf, xf, yf = field("GITTER_ID_100m"), field("x_mp_100m"), field("y_mp_100m")
        pf = field("Einwohner", "Bevoelkerungszahl", "Bevölkerungszahl")
        n = 0
        for n, row in enumerate(reader, 1):
            x, y = float(row[xf].replace(",", ".")), float(row[yf].replace(",", "."))
            if not (math.isfinite(x) and math.isfinite(y)):
                raise ValueError(f"Nicht-endliche Zellkoordinaten, CSV-Zeile {n+1}.")
            if x+50 <= xmin or x-50 >= xmax or y+50 <= ymin or y-50 >= ymax:
                continue
            ident = row[idf].strip()
            match = re.fullmatch(r"CRS3035RES100mN(\d+)E(\d+)", ident)
            if not match or abs(x-(int(match[2])+50)) > 0.01 or abs(y-(int(match[1])+50)) > 0.01:
                raise ValueError(f"Gitter-ID und Mittelpunkt widersprechen sich: {ident}.")
            geom = box(x-50, y-50, x+50, y+50).intersection(aoi)
            if geom.area <= AREA_TOL:
                continue
            if ident in seen:
                raise ValueError(f"Doppelte Gitter-ID: {ident}. Keine Einwohner mehrfach zaehlen.")
            seen.add(ident)
            p = parse_population(row[pf]); unknown += p is None
            cells.append({"id": ident, "x": x, "y": y, "population": p, "geometry": geom})
    if not cells:
        raise ValueError("Keine Zensuszelle schneidet die AOI. CSV-Ausschnitt und Koordinatensystem pruefen.")
    return cells, {"csv_zeilen": n, "aoi_zellen": len(cells), "einwohner_unbekannt_zellen": unknown,
                   "bevoelkerungsspalte": pf, "trennzeichen": delimiter,
                   "hinweis": "Nur veroeffentlichte CSV-Zellen; nicht enthaltene Zellen werden nicht als sicher unbewohnt angenommen."}


def read_band(path):
    with rasterio.open(path) as src:
        if src.count != 1 or not src.crs:
            raise ValueError(f"Einzelbandraster mit KBS erwartet: {path}")
        if src.width * src.height > MAX_RASTERPIXEL:
            raise ValueError("Raster sehr gross; zuerst auf die gemeinsame AOI zuschneiden.")
        a = src.read(1)
        valid = (src.read_masks(1) > 0) & np.isfinite(a)
        return a, valid, {"crs": src.crs, "transform": src.transform,
                          "height": src.height, "width": src.width, "nodata": src.nodata}


def same_grid(a, b):
    return (a["crs"] == b["crs"] and a["width"] == b["width"] and a["height"] == b["height"]
            and np.allclose(tuple(a["transform"]), tuple(b["transform"]), atol=1e-8, rtol=0))


def load_events(config):
    events, grid, warnings, dates, masks = [], None, [], set(), set()
    for c in sorted(config, key=lambda x: x["datum"]):
        date = c["datum"]; datetime.strptime(date, "%Y-%m-%d")
        if date in dates:
            raise ValueError(f"Datum doppelt: {date}")
        dates.add(date)
        if not c.get("ordner"):
            raise ValueError(f"FLEXTH-Ergebnisordner fuer {date} bei EREIGNISSE eintragen.")
        folder = Path(c["ordner"]).resolve()
        protocol_path = folder / "protokoll.json"
        protocol = json.loads(protocol_path.read_text(encoding="utf-8"))
        bpath = Path(c.get("b_tif") or protocol["kandidaten"]).resolve()
        token = date.replace("-", "")
        if token not in bpath.name:
            raise ValueError(f"Datum {date} nicht im Namen der B-Maske: {bpath.name}. Zuordnung pruefen.")
        if bpath in masks:
            raise ValueError("Dieselbe B-Datei wurde mehreren Terminen zugewiesen.")
        masks.add(bpath)
        dpath, spath = folder / "wassertiefe_FLEXTH_m.tif", folder / "tiefen_status.tif"
        b, vb, g = read_band(bpath)
        if not g["crs"].is_projected or g["crs"].linear_units not in ("metre", "meter", "m"):
            raise ValueError("B-Raster in einem projizierten KBS mit Metern erwartet, z.B. EPSG:25832.")
        if g["nodata"] in (0, 1):
            raise ValueError("B-NoData darf nicht 0 oder 1 sein; sonst geht eine Klasse verloren.")
        vb &= b != 255
        if not np.isin(b[vb], (0, 1)).all():
            raise ValueError("B-Maske muss 0/1 mit getrenntem NoData enthalten.")
        b = np.where(vb, b, 255).astype("uint8")
        d, vd, gd = read_band(dpath); s, vs, gs = read_band(spath)
        if not same_grid(g, gd) or not same_grid(g, gs) or (grid and not same_grid(grid, g)):
            raise ValueError("B, Tiefe, Status und alle Termine muessen exakt dasselbe Raster haben.")
        if g["transform"].b or g["transform"].d or g["transform"].a <= 0 or g["transform"].e >= 0:
            raise ValueError("Es wird ein nordorientiertes Raster erwartet.")
        flooded = b == 1
        if np.any(vd & ~flooded) or np.any(vd & (d < 0)):
            raise ValueError("Tiefen ausserhalb der Kandidaten oder negative Tiefen gefunden.")
        if np.any(flooded & (~vs | ~np.isin(s, (1, 2, 3, 4, 5, 6)))):
            raise ValueError("FLEXTH-Status fehlt oder ist ungueltig innerhalb der Kandidaten.")
        if not np.array_equal(vd & flooded, flooded & np.isin(s, (1, 2, 3, 4))):
            raise ValueError("Tiefen und Statuskarte passen nicht zusammen.")
        d = np.where(vd, d, np.nan).astype("float32")
        # Auch eine verschobene B-Datei muss zum dokumentierten Tiefenlauf passen.
        old_hash = (protocol.get("sha256", {}).get(protocol["kandidaten"])
                    or protocol.get("sha256", {}).get(str(bpath)))
        b_hash = sha256(bpath)
        if old_hash and old_hash != b_hash:
            raise ValueError("Die B-Maske wurde seit der FLEXTH-Berechnung veraendert.")
        if protocol.get("hoehenmodell_typ") != "DTM":
            warnings.append(f"{date}: FLEXTH-Protokoll ist nicht als DTM gekennzeichnet. Eingabedatei und Kennzeichnung pruefen.")
        events.append({"date": date, "b": b, "depth": d, "status": s.astype("uint8"),
                       "folder": str(folder), "grid": g, "parameters": protocol.get("parameter", {}),
                       "dem": protocol.get("hoehenmodell", {}),
                       "input_hashes": {str(bpath): b_hash, str(dpath): sha256(dpath),
                                        str(spath): sha256(spath), str(protocol_path): sha256(protocol_path)}})
        grid = g
    if not events:
        raise ValueError("Mindestens einen Ereignistermin eintragen.")
    if any(e["parameters"] != events[0]["parameters"] for e in events[1:]):
        raise ValueError("FLEXTH-Parameter unterscheiden sich zwischen Terminen; zuerst vereinheitlichen.")
    if any(e["dem"] != events[0]["dem"] for e in events[1:]):
        warnings.append("Hoehenmodell-Metadaten unterscheiden sich zwischen Terminen; gleiche DGM-Grundlage sicherstellen.")
    return events, grid, warnings


def pixel_weights(geom, grid):
    """Native Rasterpixel als kleine Polygone nach LAEA transformieren und schneiden."""
    bounds = transform_bounds(LAEA, grid["crs"], *geom.bounds, densify_pts=21)
    tr = grid["transform"]
    x1, y1, x2, y2 = bounds
    c0 = max(0, math.floor((x1-tr.c)/tr.a)-1)
    c1 = min(grid["width"], math.ceil((x2-tr.c)/tr.a)+1)
    r0 = max(0, math.floor((y2-tr.f)/tr.e)-1)
    r1 = min(grid["height"], math.ceil((y1-tr.f)/tr.e)+1)
    if c1 <= c0 or r1 <= r0:
        return np.array([], dtype=int), np.array([], dtype=float)
    rr, cc = np.meshgrid(np.arange(r0, r1), np.arange(c0, c1), indexing="ij")
    rr, cc = rr.ravel(), cc.ravel()
    xs = tr.c + tr.a * np.stack([cc, cc+1, cc+1, cc], axis=1)
    ys = tr.f + tr.e * np.stack([rr, rr, rr+1, rr+1], axis=1)
    tx, ty = transform(grid["crs"], LAEA, xs.ravel(), ys.ravel())
    xy = np.stack([tx, ty], axis=-1).reshape(-1, 4, 2)
    polygons = shapely.polygons(xy)
    area = shapely.area(shapely.intersection(polygons, geom))
    keep = area > 1e-8
    area = np.asarray(area[keep], dtype=float)
    if area.sum() > geom.area + AREA_TOL:
        raise ValueError("Pixelgewichte ueberdecken die Zellflaeche mehrfach.")
    return (rr * grid["width"] + cc)[keep], area


def geometry_class(flood_area, known_area, cell_area):
    if flood_area >= NAHEZU_VOLLSTAENDIG * cell_area:
        return 2  # Nahezu vollstaendige Kandidatenueberlagerung, keine Personenaussage.
    if flood_area > AREA_TOL:
        return 1
    if known_area >= cell_area - AREA_TOL:
        return 0
    return 3  # Fehlende Beobachtung ist keine trockene Flaeche.


def analyse_cell(cell, idx, weights, events):
    area = cell["geometry"].area
    p = cell["population"]
    factor = None if p is None else p / 10000.0
    def people(a): return None if factor is None else float(a * factor)
    b = np.stack([e["b"].ravel()[idx] for e in events])
    common = np.all(b != 255, axis=0)
    common_area = float(weights[common].sum())
    rows = []
    for j, e in enumerate(events):
        vals = b[j]; flood, known = vals == 1, vals != 255
        h, status = e["depth"].ravel()[idx], e["status"].ravel()[idx]
        hd = flood & np.isfinite(h)
        strict = hd & (status == 1)
        farea, karea, darea = (float(weights[m].sum()) for m in (flood, known, hd))
        unknown_area = max(0.0, area - karea)
        r = {"gitter_id": cell["id"], "datum": e["date"], "einwohner_zelle": p,
             "zelle_aoi_m2": area, "einwohner_aoi_gewichtet": people(area),
             "beobachtet_m2": karea, "unbeobachtet_m2": unknown_area,
             "beobachtet_anteil": min(1.0, karea/area), "flut_m2": farea,
             "flutanteil_aoi_zelle": min(1.0, farea/area), "flaechenklasse": geometry_class(farea,karea,area),
             "exponiert_p": people(farea), "unbeobachtet_p": people(unknown_area),
             "einwohner_beruehrter_vollzelle": p if farea > AREA_TOL else (0 if p is not None else None),
             "gemeinsam_beobachtet_m2": common_area,
             "exponiert_gemeinsam_p": people(float(weights[flood & common].sum())) if common_area > AREA_TOL else None,
             "tiefe_berechnet_m2": darea, "tiefe_fehlend_p": people(max(0.0, farea-darea)),
             "tiefe_randgestuetzt_p": people(float(weights[strict].sum())),
             "tiefe_ersatz_mindest_p": people(float(weights[hd & np.isin(status, (2,3,4))].sum())),
             "tiefe_mittel_m": float(np.sum(h[hd]*weights[hd])/darea) if darea > 0 else None,
             "tiefe_max_m": float(np.max(h[hd])) if hd.any() else None}
        conditions = [hd & (h <= TIEFENGRENZEN_M[0]),
                      hd & (h > TIEFENGRENZEN_M[0]) & (h <= TIEFENGRENZEN_M[1]),
                      hd & (h > TIEFENGRENZEN_M[1])]
        for k, condition in enumerate(conditions, 1):
            r[f"h{k}_p"] = people(float(weights[condition].sum()))
            r[f"h{k}_rand_p"] = people(float(weights[condition & strict].sum()))
        rows.append(r)
    union_area = float(weights[np.any(b == 1, axis=0)].sum())
    temporal = {"gitter_id": cell["id"], "einwohner_zelle": p, "termine_gesamt": len(events),
                "termine_mit_kandidaten": sum(r["flut_m2"] > AREA_TOL for r in rows),
                "termine_voll_beobachtet": sum(r["unbeobachtet_m2"] <= AREA_TOL for r in rows),
                "gemeinsam_beobachtet_m2": common_area,
                "mindestens_einmal_exponiert_p": people(union_area),
                "mittel_aufnahmetermine_gemeinsam_p": (float(np.mean([r["exponiert_gemeinsam_p"] for r in rows]))
                      if common_area > AREA_TOL and p is not None else None),
                "max_aufnahmetermin_gemeinsam_p": (max(r["exponiert_gemeinsam_p"] for r in rows)
                      if common_area > AREA_TOL and p is not None else None)}
    return rows, temporal


def write_csv(path, rows):
    with Path(path).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter=";")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if v is None else f"{v:.6f}".replace(".", ",") if isinstance(v, float) else v)
                        for k, v in r.items()})


def write_geojson(path, cells, rows):
    features = [{"type": "Feature", "geometry": transform_geom(LAEA, "EPSG:4326", mapping(c["geometry"])),
                 "properties": r} for c, r in zip(cells, rows)]
    write_json(path, {"type": "FeatureCollection", "features": features})


def summarize(rows, date):
    fields = ["einwohner_aoi_gewichtet", "exponiert_p", "unbeobachtet_p", "einwohner_beruehrter_vollzelle",
              "exponiert_gemeinsam_p", "tiefe_fehlend_p", "tiefe_randgestuetzt_p", "tiefe_ersatz_mindest_p",
              "h1_p", "h2_p", "h3_p", "h1_rand_p", "h2_rand_p", "h3_rand_p"]
    s = {"datum": date, "zensuszellen": len(rows),
         "zellen_ohne_einwohnerwert": sum(r["einwohner_zelle"] is None for r in rows)}
    for f in fields:
        vs = [r[f] for r in rows if r[f] is not None]
        s[f] = float(sum(vs)) if vs else None
    for f in ["zelle_aoi_m2", "beobachtet_m2", "unbeobachtet_m2", "flut_m2", "gemeinsam_beobachtet_m2"]:
        s[f] = float(sum(r[f] for r in rows))
    return s


def geometry_path(geom):
    from matplotlib.path import Path as PlotPath
    parts = list(geom.geoms) if geom.geom_type == "MultiPolygon" else [geom]
    paths = []
    for p in parts:
        if p.geom_type != "Polygon":
            continue
        p = orient(p, sign=1)
        for ring in [p.exterior, *p.interiors]:
            points = np.asarray(ring.coords)/1000.0
            codes = np.full(len(points), PlotPath.LINETO); codes[0] = PlotPath.MOVETO; codes[-1] = PlotPath.CLOSEPOLY
            paths.append(PlotPath(points, codes))
    return PlotPath.make_compound_path(*paths)


def plot_results(output, cells, rows_by_date, summaries, aoi, demo=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import PathPatch, Patch
    from matplotlib.colors import Normalize
    prefix = "SYNTHETISCHER TEST – " if demo else ""
    max_e = max([r["exponiert_p"] or 0 for rows in rows_by_date for r in rows] + [1])
    norm = Normalize(0, max_e)
    for rows, summary in zip(rows_by_date, summaries):
        fig, ax = plt.subplots(figsize=(10, 7))
        patches = [PathPatch(geometry_path(c["geometry"])) for c in cells]
        collection = PatchCollection(patches, cmap="Blues", norm=norm, linewidth=0.1, edgecolor="#8c969f")
        values = np.ma.masked_invalid([np.nan if r["exponiert_p"] is None or
            (r["beobachtet_m2"] <= AREA_TOL and r["flut_m2"] <= AREA_TOL) else r["exponiert_p"] for r in rows])
        collection.cmap = collection.cmap.copy(); collection.cmap.set_bad("#b9b9b9")
        collection.set_array(values); ax.add_collection(collection)
        # Schraffur markiert fehlende B-Beobachtung auch in teilweise gefluteten Zellen.
        for c, r in zip(cells, rows):
            if r["unbeobachtet_m2"] > AREA_TOL:
                ax.add_patch(PathPatch(geometry_path(c["geometry"]), facecolor="none", edgecolor="#777777",
                                       hatch="///", linewidth=0.1))
        ax.add_patch(PathPatch(geometry_path(aoi), facecolor="none", edgecolor="#253649", linewidth=0.8))
        x1,y1,x2,y2 = np.array(aoi.bounds)/1000
        pad = max(x2-x1,y2-y1)*0.03
        ax.set(xlim=(x1-pad,x2+pad), ylim=(y1-pad,y2+pad), aspect="equal", xlabel="Easting [km], EPSG:3035", ylabel="Northing [km]")
        ax.ticklabel_format(style="plain", useOffset=False)
        ax.set_title(prefix+"Potenzielle Wohnbevölkerungsexposition\n"+summary["datum"])
        fig.colorbar(collection, ax=ax, label="Flächengewichtet exponierte Wohnbevölkerung [Personen]")
        ax.legend(handles=[Patch(facecolor="white",edgecolor="#777777",hatch="///",label="B teilweise/gar nicht auswertbar")],loc="lower left", fontsize=8)
        fig.text(.02,.015,"Zensus 2022; Gleichverteilung je 100-m-Zelle. Keine Anwesenheits- oder Schadenszählung.\nWeiße Flächen ohne CSV-Zelle sind nicht als sicher unbewohnt klassifiziert.", fontsize=8)
        fig.tight_layout(rect=(0,.06,1,1)); fig.savefig(output/f"karte_exposition_{summary['datum']}.png", dpi=180); plt.close(fig)
    dates = [s["datum"] for s in summaries]; xx = np.arange(len(dates))
    fig, ax = plt.subplots(figsize=(10,5.5)); bottom = np.zeros(len(xx))
    colors = ["#88c7df", "#3182bd", "#094568"]
    labels = [f"bis {TIEFENGRENZEN_M[0]:g} m", f"> {TIEFENGRENZEN_M[0]:g} bis {TIEFENGRENZEN_M[1]:g} m", f"> {TIEFENGRENZEN_M[1]:g} m"]
    for k,color,label in zip(range(1,4),colors,labels):
        total = np.array([s[f"h{k}_p"] if s[f"h{k}_p"] is not None else np.nan for s in summaries])
        strict = np.array([s[f"h{k}_rand_p"] if s[f"h{k}_rand_p"] is not None else np.nan for s in summaries])
        ax.bar(xx,strict,bottom=bottom,color=color,label=label); bottom += strict
        ax.bar(xx,np.maximum(0,total-strict),bottom=bottom,color=color,hatch="///",edgecolor="#334455",linewidth=.2)
        bottom += np.maximum(0,total-strict)
    unknown=np.array([s["tiefe_fehlend_p"] if s["tiefe_fehlend_p"] is not None else np.nan for s in summaries])
    ax.bar(xx,unknown,bottom=bottom,color="#b5b5b5",label="Kandidat ohne Tiefenschätzung")
    totals = bottom + unknown
    finite_totals = totals[np.isfinite(totals)]
    ax.set_ylim(0, max(1.0, float(finite_totals.max()) * 1.15) if finite_totals.size else 1.0)
    handles,labs=ax.get_legend_handles_labels(); handles.append(Patch(facecolor="white",edgecolor="#334455",hatch="///"));labs.append("Innenhöhen-Ersatz / Mindestwert")
    ax.legend(handles,labs,fontsize=8);ax.set_xticks(xx,dates);ax.set_ylabel("Potenziell exponierte Wohnbevölkerung [Personen]")
    ax.set_title(prefix+"Exposition nach modellierter Wassertiefe"); ax.grid(axis="y",alpha=.2);ax.set_axisbelow(True)
    fig.text(.02,.01,"Tiefenklassen sind Analysegrenzen, keine Schadensklassen. Schraffur: FLEXTH-Status 2–4; Status 1 ebenfalls unvalidiert.",fontsize=8)
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(output/"exposition_tiefenklassen.png",dpi=180);plt.close(fig)
    fig, ax=plt.subplots(figsize=(10,5));
    ax.plot(xx,[s["exponiert_p"] for s in summaries],"o--",label="Je Termin auswertbare Bereiche")
    ax.plot(xx,[s["exponiert_gemeinsam_p"] for s in summaries],"s-",label="An allen Terminen auswertbare Bereiche")
    ax.set_xticks(xx,dates);ax.set_ylabel("Potenziell exponierte Wohnbevölkerung [Personen]")
    ax.set_title(prefix+"Vergleich der aufgenommenen Termine");ax.legend(fontsize=8);ax.grid(axis="y",alpha=.2)
    ax.set_ylim(bottom=0)
    fig.text(.02,.01,"Verbindungslinien dienen der Lesbarkeit. Zwischen den Aufnahmen fehlen Beobachtungen; keine tägliche Zeitreihe.",fontsize=8)
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(output/"exposition_termine.png",dpi=180);plt.close(fig)


def run(zensus, aoi_path, aoi_crs, event_config, output_base, plots=True, demo=False):
    if not zensus:
        raise ValueError("ZENSUS_CSV oben eintragen oder --zensus verwenden.")
    aoi = read_aoi(aoi_path, aoi_crs)
    events, grid, warnings = load_events(event_config)
    for warning in warnings:
        print("HINWEIS:", warning, flush=True)
    cells, census_info = read_census(zensus, aoi)
    print(f"{len(cells)} Zensuszellen in der AOI, {len(events)} Ereignistermin(e).",flush=True)
    all_rows=[[] for _ in events]; temporal=[]
    for i, cell in enumerate(cells,1):
        idx, weights = pixel_weights(cell["geometry"],grid)
        rows,t=analyse_cell(cell,idx,weights,events)
        for group,row in zip(all_rows,rows):group.append(row)
        temporal.append(t)
        if i%250==0:print(f"{i}/{len(cells)} Zellen verschnitten ...",flush=True)
    summaries=[summarize(rows,e["date"]) for rows,e in zip(all_rows,events)]
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    output=Path(output_base)/("SYNTHETISCH_" if demo else "Exposition_")/stamp
    output.mkdir(parents=True,exist_ok=False)
    for rows,e in zip(all_rows,events):
        write_csv(output/f"zensus_exposition_{e['date']}.csv",rows)
        write_geojson(output/f"zensus_exposition_{e['date']}.geojson",cells,rows)
    write_csv(output/"kennzahlen_termine.csv",summaries)
    write_csv(output/"zeitvergleich_zellen.csv",temporal)
    write_geojson(output/"zeitvergleich_zellen.geojson",cells,temporal)
    def total(field):
        vs=[r[field] for r in temporal if r[field] is not None]
        return float(sum(vs)) if vs else None
    combined={f:total(f) for f in ("mindestens_einmal_exponiert_p", "mittel_aufnahmetermine_gemeinsam_p")}
    common_values=[s["exponiert_gemeinsam_p"] for s in summaries if s["exponiert_gemeinsam_p"] is not None]
    combined["max_eines_aufnahmetermins_gemeinsam_p"]=max(common_values) if common_values else None
    warnings += ["Modellierte Exposition, keine Anwesenheit, Evakuierung, Personenschaeden oder Euro-Schaeden.",
                 "Gleichverteilung innerhalb der urspruenglichen 100-m-Zelle; keine Wohngebaeudezuordnung.",
                 "Zensus-Stichtag 15.05.2022; Ereignisse 2023/2024. Geheimhaltung veraendert einzelne Zahlen.",
                 "Ergebnisse gelten fuer veroeffentlichte CSV-Zellen und gueltige Einwohnerwerte; keine amtliche AOI-Einwohnerzahl.",
                 "NoData wird nicht als trocken gewertet. Tiefenstatus 2–4 separat ausgewiesen; auch Status 1 ist nicht validiert.",
                 "FLEXTH-Zuschlag/Mindestwert bleibt in den Tiefen. Tiefenklassen sind keine validierten Schadensgrenzen.",
                 "Zeitmittel nur ueber ausgewaehlte Aufnahmetermine auf gemeinsamer B-Auswerteflaeche; keine Dauer oder Spitzen zwischen Terminen.",
                 "Mindestens einmal exponiert basiert auf der Vereinigung der erkannten Pixel; dieselbe Modellbevoelkerung nicht je Termin addieren."]
    protocol={"erstellt_utc":stamp,"synthetischer_test":demo,"methode":"Flaechengewichtete Bevoelkerungsexposition, EPSG:3035",
              "formel":"Einwohner_zelle * Flaeche(Kandidat UND Zelle UND AOI) / 10000 m2",
              "rasterpixel_m":list(grid["transform"])[0:1]+[abs(grid["transform"].e)],
              "raster_crs":str(grid["crs"]),"aoi_km2":aoi.area/1e6,"zensus":census_info,
              "einwohnerwerte_summe_vollzellen":sum(c["population"] for c in cells if c["population"] is not None),
              "tiefengrenzen_m":list(TIEFENGRENZEN_M),"nahezu_vollstaendig_ab":NAHEZU_VOLLSTAENDIG,
              "flaechenklassen":{"0":"Keine Kandidaten bei vollstaendiger B-Auswertung",
                 "1":"Teilweise Kandidaten erkannt","2":"Mindestens 95 Prozent Kandidatenueberlagerung der AOI-Zellflaeche",
                 "3":"Keine Kandidaten erkannt, aber unvollstaendige B-Auswertung"},
              "termine": [{k:v for k,v in e.items() if k not in ('b','depth','status','grid')} for e in events],
              "zusammenfassung":combined,"hinweise":warnings,
              "sha256":{str(Path(zensus).resolve()):sha256(zensus),str(Path(aoi_path).resolve()):sha256(aoi_path),str(Path(__file__).resolve()):sha256(__file__)},
              "software":{"python":sys.version,"numpy":np.__version__,"rasterio":rasterio.__version__,"shapely":shapely.__version__}}
    write_json(output/"protokoll.json",protocol)
    if plots:plot_results(output,cells,all_rows,summaries,aoi,demo=demo)
    for s in summaries:
        print(f"{s['datum']}: Exposition={s['exponiert_p']} Personen (Flaechenmodell); "
              f"unbeobachteter Bevoelkerungsanteil={s['unbeobachtet_p']} Personen.")
    print("Ergebnisse:",output.resolve())
    return output


def main(argv=None):
    parser=argparse.ArgumentParser(description="Zensus-Exposition aus B-Kandidaten und FLEXTH-Tiefen")
    parser.add_argument("--zensus",type=Path,default=ZENSUS_CSV)
    parser.add_argument("--aoi",type=Path,default=AOI_DATEI)
    parser.add_argument("--aoi-crs",default=AOI_KBS)
    parser.add_argument("--datum")
    parser.add_argument("--flexth",type=Path)
    parser.add_argument("--ereignisse",type=Path,help="JSON-Liste mit datum, ordner und optional b_tif")
    parser.add_argument("--ausgabe",type=Path,default=AUSGABE)
    parser.add_argument("--ohne-grafiken",action="store_true")
    args=parser.parse_args(argv)
    config=EREIGNISSE
    if args.ereignisse and (args.datum or args.flexth):parser.error("Ereignisliste oder einzelner Termin, nicht beides.")
    if args.ereignisse:config=json.loads(args.ereignisse.read_text(encoding="utf-8-sig"))
    if bool(args.datum) != bool(args.flexth):parser.error("--datum und --flexth gemeinsam angeben.")
    if args.flexth:config=[{"datum":args.datum,"ordner":args.flexth}]
    run(args.zensus,args.aoi,args.aoi_crs,config,args.ausgabe,plots=not args.ohne_grafiken)


if __name__ == "__main__":
    try:main()
    except (ValueError, KeyError, OSError, rasterio.errors.RasterioError) as exc:
        raise SystemExit(f"FEHLER: {exc}")
