# -*- coding: utf-8 -*-
# GEO402 | Helmeaue | Kandidatenzeitreihe in Anlehnung an Clement et al.
#
# START IN VS CODE
# 1. Vorhandene .venv wählen. Paket bei Bedarf installieren:
#       python -m pip install earthengine-api
# 2. EE_PROJECT und AOI_GEOJSON unten prüfen. Polygon-GeoJSON in EPSG:4326.
# 3. Mit ▶ starten oder: python helmeaue_clement_zeitreihe.py
#    Standardlauf: alle Ereignisüberflüge, lokale CSV und JSON.
#    EXPORT_DRIVE = True startet zusätzlich die unten aufgeführten GeoTIFFs.
# 4. Einzeltermin prüfen: python helmeaue_clement_zeitreihe.py --diagnose
#    DIAGNOSE_TAG bestimmt den Tag. Die Histogramme nutzen weiterhin das gesamte
#    Ereignisfenster. Dieser Modus führt ausschließlich lokale Ausgaben aus.
#    Szenenliste: python helmeaue_clement_zeitreihe.py --inventar
#
# EINSTELLUNGEN ZUM ÄNDERN
#    EE_PROJECT = "geo402-helmeaue"
#    AOI_GEOJSON = Path(r"D:\GEO402\Untersuchungsgebiet.geojson")
#    EXPORT_DRIVE = False       # zuerst Kennzahlen prüfen, dann ggf. True
#    POL = "VV"                 # alternativ separater VH-Lauf
#    TRACKS = [("ASCENDING", 117)]
#    REF_START, REF_END = "2023-10-01", "2023-12-16"
#    EVENT_START, EVENT_END = "2023-12-20", "2024-02-01"
#    Alle Zeitfenster in UTC, Ende exklusiv. Vorzustand anhand Pegeln prüfen.
#
# AUSGABEN
# - Lokal im Unterordner Helme_Ergebnisse/<Laufkennung>:
#     zeitreihe.csv (Semikolon, UTF-8-BOM), protokoll.json.
# - Drive bei EXPORT_DRIVE = True, im Standard bei vier Überflügen:
#     4 * _B.tif              Hauptvariante mit JRC-Dauerwasserausschluss.
#     4 * _ohneJRC.tif        Vergleich, identische Radarschwellen.
#     1 * _B_haeufigkeit.tif  Vier Bänder je Spur, unten beschrieben.
#     1 * _diagnostik.tif     Referenz/Ereignis/Differenz für den 6. Januar.
# - Einzelmasken: 1 = Kandidat, 0 = ausgewertet ohne Treffer, 255 = NoData.
# - Häufigkeits-TIFF (Float32, NoData -9999):
#     n_beobachtet, n_kandidat, anteil_kandidat, mindestens_einmal.
#     Bei n_beobachtet=0 bleibt nur das erste Band mit Wert 0 gültig.
#     Der Anteil berücksichtigt ausschließlich gültige Beobachtungen je Pixel.
# - Diagnostik (Float32, NoData -9999):
#     referenz_dB, ereignis_dB, differenz_dB, vor Gelände-/JRC-Ausschluss.
# - Exporte laufen asynchron. Task-IDs stehen im Protokoll.
#   Abschluss prüfen: https://code.earthengine.google.com/tasks
#
# METHODIK
# Zeitlicher Referenzmedian je Spur, danach räumlicher 5×5-Median.
# Differenz D = Ereignis - Referenz (GEE liefert bereits dB).
# Geländefilter: Hang <=3° ODER HAND <=20 m; fehlende Eingangsdaten bleiben maskiert.
# Kandidat bei D < min(Mittelwert(D)-1.5*Standardabweichung(D), 0)
# UND Ereignis < Wasserschwelle. Die D-Statistik nutzt die gültige Geländefläche.
# Eigene Übertragungen: SRTM/MERIT statt britischem 5-m-DGM, 10-m-Auswerteraster,
# mindestens 3 Referenzüberflüge je Pixel, gepooltes Otsu für die SAR-Wasserschwelle.
# JRC-Variante B ergänzt Clement: Klasse 3 von 2021 ausschließen; bei Klasse 0
# oder fehlendem JRC-Wert weiter anhand SAR auswerten. Historischer Status unbekannt.
# Ein 10-m-Rasterabstand beschreibt das Ausgabegitter. Filter und Eingangsdaten
# bestimmen, welche räumlichen Details tatsächlich erkennbar sind.
# Ergebnis sind unvalidierte Hochwasserkandidaten. Dauer, Tiefe, Personen und
# Schäden erfordern eigene Auswertungen. Eine Häufigkeit zählt Überflüge.
#
# QUELLEN
# Clement et al. (2018), https://doi.org/10.1111/jfr3.12303
# https://developers.google.com/earth-engine/guides/sentinel1
# https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S1_GRD
# https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003
# https://developers.google.com/earth-engine/datasets/catalog/MERIT_Hydro_v1_0_1
# https://global-hydrodynamics.github.io/MERIT_Hydro/
# https://developers.google.com/earth-engine/datasets/catalog/JRC_GSW1_4_YearlyHistory

import argparse
from collections import defaultdict
import csv
from datetime import date, datetime, timezone
import hashlib
from importlib.metadata import version
import json
import math
from pathlib import Path

import ee

EE_PROJECT = "geo402-helmeaue"
AOI_GEOJSON = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Inputs\Untersuchungsgebiet\untersuchungsgebiet_GEE.geojson")
REF_START, REF_END = "2023-10-01", "2023-12-16"
EVENT_START, EVENT_END = "2023-12-20", "2024-02-01"
REF_DATES = None
TRACKS = [("ASCENDING", 117)]
POL = "VV"
EXPORT_DRIVE = True
EXPORT_OHNE_JRC = True
EXPORT_HAEUFIGKEIT = True
DIAGNOSE_TAG = "2024-01-06"  # auch Datum des zusätzlichen 3-Band-Diagnostik-TIFFs
DRIVE_FOLDER = "GEO402_Helmeaue"
OUTPUT_ROOT = Path(__file__).resolve().parent / "Helme_Ergebnisse"

MIN_REF = 3
FC = 1.5
WATER_DB = None  # None: Otsu je Spur/POL; feste dB-Schwelle optional
SLOPE_MAX, HAND_MAX = 3.0, 20.0
GSW_YEAR = 2021
S1 = "COPERNICUS/S1_GRD"
DEM = "USGS/SRTMGL1_003"
HAND = "MERIT/Hydro/v1_0_1"
GSW = "JRC/GSW1_4/YearlyHistory"
CRS = "EPSG:25832"
GRID = [10, 0, 0, 0, -10, 0]
HIST_GRID = [50, 0, 0, 0, -50, 0]
HIST_MIN, HIST_MAX, BINS = -60, 10, 280
NODATA = 255
FLOAT_NODATA = -9999
TASKS_URL = "https://code.earthengine.google.com/tasks"


def check_settings(diagnose):
    start, end, event_start, event_end = map(
        date.fromisoformat, (REF_START, REF_END, EVENT_START, EVENT_END)
    )
    if not start < end <= event_start < event_end:
        raise ValueError("Zeiträume müssen sich in aufsteigender Reihenfolge anschließen.")
    if diagnose and not event_start <= date.fromisoformat(DIAGNOSE_TAG) < event_end:
        raise ValueError("DIAGNOSE_TAG muss im Ereignisfenster liegen.")
    if not EE_PROJECT or POL not in ("VV", "VH") or not isinstance(MIN_REF, int) or MIN_REF < 2:
        raise ValueError("Projekt-ID, POL und MIN_REF prüfen.")
    if not all(isinstance(v, bool) for v in (EXPORT_DRIVE, EXPORT_OHNE_JRC, EXPORT_HAEUFIGKEIT)):
        raise ValueError("Exportschalter als True oder False ohne Anführungszeichen setzen.")
    if not all(math.isfinite(v) and v > 0 for v in (FC, SLOPE_MAX, HAND_MAX)):
        raise ValueError("FC und Geländeschwellen müssen positive, endliche Zahlen sein.")
    if WATER_DB is not None and not math.isfinite(WATER_DB):
        raise ValueError("WATER_DB muss None oder ein endlicher dB-Wert sein.")
    if TRACKS is not None and (not TRACKS or any(
        p not in ("ASCENDING", "DESCENDING") or not 1 <= n <= 175 for p, n in TRACKS
    )):
        raise ValueError("TRACKS prüfen.")
    if REF_DATES is not None and any(not start <= date.fromisoformat(d) < end for d in REF_DATES):
        raise ValueError("REF_DATES müssen im Referenzzeitraum liegen.")


def read_aoi():
    if not AOI_GEOJSON.is_file():
        raise ValueError(f"GeoJSON fehlt. AOI_GEOJSON oben anpassen:\n{AOI_GEOJSON}")
    raw = AOI_GEOJSON.read_bytes()
    doc = json.loads(raw.decode("utf-8-sig"))
    crs_name = (doc.get("crs") or {}).get("properties", {}).get("name", "").upper()
    if crs_name and not crs_name.endswith(("4326", "CRS84")):
        raise ValueError("Grenze in QGIS nach EPSG:4326 (Länge, Breite) exportieren.")
    if doc["type"] == "FeatureCollection":
        geometries = [f["geometry"] for f in doc["features"]]
    elif doc["type"] == "Feature":
        geometries = [doc["geometry"]]
    else:
        geometries = [doc]
    if not geometries:
        raise ValueError("Das GeoJSON enthält keine Flächen.")
    for g in geometries:
        if not g or g["type"] not in ("Polygon", "MultiPolygon"):
            raise ValueError("Als Untersuchungsgebiet Polygon oder MultiPolygon verwenden.")
        polygons = [g["coordinates"]] if g["type"] == "Polygon" else g["coordinates"]
        if not polygons or any(not p or any(len(ring) < 4 for ring in p) for p in polygons):
            raise ValueError("Leere oder unvollständige Polygonringe im GeoJSON.")
        for polygon in polygons:
            for ring in polygon:
                for point in ring:
                    if len(point) != 2 or not (-180 <= point[0] <= 180 and -90 <= point[1] <= 90):
                        raise ValueError("Zweidimensionale Koordinaten in EPSG:4326 erforderlich.")
    return geometries, hashlib.sha256(raw).hexdigest()


def inventory(collection, start, end):
    # Eine Tabellenabfrage. Teilbilder desselben absoluten S1A-Orbits gehören
    # zu einem Überflug und zählen im zeitlichen Median nur einmal.
    keys = ["system:time_start", "orbitProperties_pass", "relativeOrbitNumber_start",
            "orbitNumber_start", "system:index"]
    rows = (collection.filterDate(start, end)
            .reduceColumns(ee.Reducer.toList(len(keys)), keys).get("list").getInfo())
    grouped = {}
    for ms, direction, track, orbit, index in sorted(rows or []):
        if TRACKS is not None and (direction, track) not in TRACKS:
            continue
        utc = datetime.fromtimestamp(ms / 1000, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        key = (direction, track, orbit)
        entry = grouped.setdefault(key, dict(utc=utc, day=utc[:10], direction=direction,
                                             track=track, orbit=orbit, scenes=[]))
        entry["scenes"].append(dict(id=f"{S1}/{index}", utc=utc))
    return list(grouped.values())


def mosaic_of_pass(entry):
    bands = [ee.Image(s["id"]).select(POL).rename("sar") for s in entry["scenes"]]
    return ee.ImageCollection.fromImages(bands).mosaic().setDefaultProjection(CRS, GRID)


def smooth(image):
    # 5×5 Nachbarn im 10-m-Auswerteraster. Der Mittelpunkt muss beobachtet sein.
    image = image.setDefaultProjection(CRS, GRID)
    return (image.focalMedian(radius=2, kernelType="square", units="pixels")
            .updateMask(image.mask()).reproject(crs=CRS, crsTransform=GRID))


def make_reference(passes):
    stack = ee.ImageCollection.fromImages([mosaic_of_pass(p) for p in passes])
    # Zuerst zeitlicher Median pro Pixel, dann einmal räumlicher Median.
    median = stack.median()
    ausreichend = median.updateMask(stack.count().gte(MIN_REF))
    reference = smooth(ausreichend).rename("ref")
    return median, ausreichend, reference


def otsu_db(counts):
    """Grenze zwischen Histogrammklassen mit maximaler Zwischenklassenvarianz."""
    total = sum(counts)
    moment = sum(i * n for i, n in enumerate(counts))
    left_n = left_sum = 0
    candidates = []
    for i, n in enumerate(counts[:-1]):
        left_n += n
        left_sum += i * n
        if 0 < left_n < total:
            score = (moment * left_n - left_sum * total) ** 2 / (left_n * (total - left_n))
            candidates.append((i + 1, score))
    if not candidates:
        raise ValueError("Wasserhistogramm leer oder konstant. AOI, Termine und Histogramm prüfen.")
    best = max(s for _, s in candidates)
    ties = [k for k, s in candidates if math.isclose(s, best, rel_tol=1e-12)]
    edge = ties[len(ties) // 2]  # Mitte eines möglichen Plateaus zwischen den Klassen
    return HIST_MIN + edge * (HIST_MAX - HIST_MIN) / len(counts)


def water_threshold(events, terrain, aoi):
    if WATER_DB is not None:
        return float(WATER_DB), None
    # Die Publikation verwendet eine globale histogrammbasierte Land-Wasser-Grenze.
    # Hier: Otsu auf zusammengezählten Histogrammen je Spur/POL; die Grenze gilt
    # für alle Ereignisüberflüge dieser Spur. Dauerwasser bleibt zur Bestimmung
    # des Wasser-Signals enthalten. Schwelle anhand von Karte/Histogramm prüfen.
    # Das Ändern des Ereignisfensters kann die gemeinsame Schwelle verändern.
    counts = [0] * BINS
    reducer = ee.Reducer.fixedHistogram(HIST_MIN, HIST_MAX, BINS).unweighted()
    for _, event in events:
        data = event.updateMask(terrain).clamp(HIST_MIN, HIST_MAX - 1e-4)
        hist = data.reduceRegion(reducer=reducer, geometry=aoi, crs=CRS,
                                 crsTransform=HIST_GRID, maxPixels=100_000_000,
                                 tileScale=4).getInfo().get("sar")
        if hist:
            for i, (_, count) in enumerate(hist):
                counts[i] += int(count)
    return otsu_db(counts), counts


def grid_region(aoi):
    return dict(geometry=aoi, crs=CRS, crsTransform=GRID, maxPixels=500_000_000, tileScale=4)


def save_log(path, data):
    # Diagnose und Aufgabenstand jeweils als vollständiges lokales JSON sichern.
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    tmp.replace(path)

def analysis_masks():
    slope = ee.Terrain.slope(ee.Image(DEM).select("elevation"))
    hand = ee.Image(HAND).select("hnd")
    terrain = slope.lte(SLOPE_MAX).Or(hand.lte(HAND_MAX))
    annual = ee.ImageCollection(GSW).filter(ee.Filter.eq("year", GSW_YEAR))
    water_class = ee.Image(annual.first()).select("waterClass")
    # Nur das Hilfskriterium für kartiertes Dauerwasser wird vervollständigt.
    # Die Masken von SAR, Referenz und Gelände gelten weiterhin.
    permanent_water = water_class.eq(3).unmask(0, sameFootprint=False)
    return terrain, permanent_water.Not()


def classify(entry, event, reference, terrain, eligible, aoi, water_db, n_ref):
    common = event.subtract(reference)
    delta = common.updateMask(terrain).rename("d")
    reducer = ee.Reducer.mean().combine(reducer2=ee.Reducer.stdDev(), sharedInputs=True)
    stats = delta.reduceRegion(reducer=reducer, **grid_region(aoi))
    mean = ee.Number(ee.Algorithms.If(stats.get("d_mean"), stats.get("d_mean"), 0))
    sd = ee.Number(ee.Algorithms.If(stats.get("d_stdDev"), stats.get("d_stdDev"), 0))
    cut = mean.subtract(sd.multiply(FC)).min(0)
    raw = (delta.lt(cut).And(event.lt(water_db))
           .updateMask(ee.Image.constant(sd.gt(0))).rename("kandidat").toUint8())
    candidate = raw.updateMask(eligible)
    area = ee.Image.pixelArea().divide(1e6)
    measures = ee.Image.cat(
        area.rename("aoi_km2"),
        area.updateMask(common.mask()).rename("gemeinsam_beobachtet_km2"),
        area.updateMask(delta.mask()).rename("gelaende_auswertbar_km2"),
        area.updateMask(candidate.mask()).rename("auswertbar_km2"),
        area.multiply(candidate).rename("kandidaten_km2"),
        area.updateMask(raw.mask()).rename("ohneJRC_auswertbar_km2"),
        area.multiply(raw).rename("ohneJRC_kandidaten_km2"),
    ).reduceRegion(reducer=ee.Reducer.sum(), **grid_region(aoi))
    result = ee.Dictionary({
        "zeit_utc": entry["utc"], "pass": entry["direction"], "rel_orbit": entry["track"],
        "abs_orbit": entry["orbit"], "pol": POL, "n_ref_ueberfluege": n_ref,
        "delta_mittel_db": stats.get("d_mean"), "delta_sd_db": stats.get("d_stdDev"),
        "delta_grenze_db": ee.Algorithms.If(sd.gt(0), cut, None),
        "wasser_grenze_db": water_db,
    }).combine(measures).getInfo()
    total = result.get("aoi_km2") or 0
    valid = result.get("auswertbar_km2") or 0
    result["auswertbar_km2"] = valid
    result["auswertbar_prozent"] = 100 * valid / total if total else None
    if not valid:
        result["kandidaten_km2"] = None
    if not result.get("ohneJRC_auswertbar_km2"):
        result["ohneJRC_kandidaten_km2"] = None
    result["durch_JRC_entfernte_kandidaten_km2"] = None
    if valid and result.get("ohneJRC_kandidaten_km2") is not None:
        result["durch_JRC_entfernte_kandidaten_km2"] = (
            result["ohneJRC_kandidaten_km2"] - result["kandidaten_km2"]
        )
    result["status"] = "unvalidierte_Kandidaten" if valid else "keine_auswertbaren_Pixel"
    diagnostic = reference.rename("referenz_dB").addBands(
        event.rename("ereignis_dB")
    ).addBands(common.rename("differenz_dB"))
    return candidate, raw, diagnostic, result


def temporal_summary(images):
    collection = ee.ImageCollection.fromImages(images)
    observed = collection.count().unmask(0, sameFootprint=False).rename("n_beobachtet")
    hits = collection.sum().updateMask(observed.gt(0)).rename("n_kandidat")
    frequency = hits.divide(observed.max(1)).rename("anteil_kandidat")
    union = hits.gt(0).rename("mindestens_einmal")
    return observed.addBands(hits).addBands(frequency).addBands(union).toFloat()


def save_csv(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter=";")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def start_export(image, name, aoi, nodata, log, log_path):
    raster = image.clip(aoi).unmask(nodata, sameFootprint=False)
    task = ee.batch.Export.image.toDrive(
        image=raster, description=name, folder=DRIVE_FOLDER, fileNamePrefix=name,
        region=aoi, crs=CRS, crsTransform=GRID, maxPixels=500_000_000,
        fileFormat="GeoTIFF", formatOptions={"noData": nodata, "cloudOptimized": True}
    )
    record = dict(name=name, id=None, status="wird_gestartet")
    log["aufgaben"].append(record)
    save_log(log_path, log)
    try:
        task.start()
    except Exception as exc:
        record.update(id=task.id, status="Start_pruefen", fehler=str(exc))
        save_log(log_path, log)
        raise
    record.update(id=task.id, status="gestartet")
    save_log(log_path, log)
    print("Drive-Aufgabe gestartet", name, task.id, flush=True)


def main(inventory_only=False, diagnose=False):
    check_settings(diagnose)
    geometries, aoi_hash = read_aoi()
    ee.Authenticate()
    ee.Initialize(project=EE_PROJECT)
    aoi = ee.FeatureCollection([
        ee.Feature(ee.Geometry(g, proj="EPSG:4326", geodesic=False)) for g in geometries
    ]).geometry(maxError=1)
    collection = (ee.ImageCollection(S1).filterBounds(aoi)
                  .filter(ee.Filter.eq("platform_number", "A"))
                  .filter(ee.Filter.eq("instrumentMode", "IW"))
                  .filter(ee.Filter.eq("resolution_meters", 10))
                  .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
                  .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH")))
    refs = inventory(collection, REF_START, REF_END)
    events = inventory(collection, EVENT_START, EVENT_END)
    for title, passes in (("Vorfenster", refs), ("Ereignisfenster", events)):
        print(f"\n{title} ({len(passes)} Überflüge)")
        for p in passes:
            print(f"  {p['utc']} {p['direction']} {p['track']}, Orbit {p['orbit']}, "
                  f"{len(p['scenes'])} Teilbild(er)")
    selected = [p for p in refs if REF_DATES is None or p["day"] in REF_DATES]
    run = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix = f"Helme_{POL}_{run}"
    output = OUTPUT_ROOT / prefix
    output.mkdir(parents=True, exist_ok=False)
    log_path, csv_path = output / "protokoll.json", output / "zeitreihe.csv"
    do_export = EXPORT_DRIVE and not (inventory_only or diagnose)
    log = dict(
        lauf=prefix, status="gestartet", api_version=version("earthengine-api"),
        skript_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        aoi_datei=str(AOI_GEOJSON), aoi_sha256=aoi_hash, aoi_geometrien=geometries,
        projekt=EE_PROJECT, plattform="S1A", polarisation=POL, spuren=TRACKS,
        quelle=S1, crs=CRS, raster=GRID, ref_fenster=[REF_START, REF_END],
        ereignis_fenster=[EVENT_START, EVENT_END], enddatum="exklusiv UTC",
        min_ref=MIN_REF, fc=FC, wasser_db_vorgabe=WATER_DB, medianfenster_pixel=5,
        dem=DEM, hand=HAND, hang_max_grad=SLOPE_MAX, hand_max_m=HAND_MAX,
        gsw=GSW, gsw_jahr=GSW_YEAR, hauptvariante="B", vergleich="ohne JRC",
        jrc_regel="Nur Klasse 3 ausschließen; Klasse 0/fehlend wird anhand SAR geprüft.",
        nodata=NODATA, float_nodata=FLOAT_NODATA, inventar_modus=inventory_only,
        diagnose_tag=DIAGNOSE_TAG if diagnose else None, drive_export=do_export,
        drive_ordner=DRIVE_FOLDER, export_ohne_JRC=EXPORT_OHNE_JRC,
        export_haeufigkeit=EXPORT_HAEUFIGKEIT, vorinventar=refs,
        verwendbare_voraufnahmen=selected, ereignisinventar=events,
        spurergebnisse=[], zeitergebnisse=[], aufgaben=[],
        quellen={"clement": "https://doi.org/10.1111/jfr3.12303",
                 "gee_s1": "https://developers.google.com/earth-engine/guides/sentinel1"},
    )
    save_log(log_path, log)
    try:
        if inventory_only:
            log["status"] = "Inventar_abgeschlossen"
            return
        if not events:
            raise ValueError("Keine Ereignisaufnahme. Gebiet, Zeitraum und TRACKS prüfen.")
        if diagnose and not any(p["day"] == DIAGNOSE_TAG for p in events):
            raise ValueError(f"Kein Ereignisüberflug am {DIAGNOSE_TAG}. Siehe Inventar.")
        terrain, eligible = analysis_masks()
        by_track = defaultdict(list)
        for p in events:
            by_track[(p["direction"], p["track"])].append(p)
        print(f"\nAuswertung {'Diagnosetag' if diagnose else 'aller Ereignisüberflüge'}. "
              f"Drive-Export {'aktiv' if do_export else 'ausgeschaltet'}.", flush=True)

        for (direction, track), passes in by_track.items():
            if diagnose and not any(p["day"] == DIAGNOSE_TAG for p in passes):
                continue
            ref_passes = [p for p in selected if (p["direction"], p["track"]) == (direction, track)]
            outcome = dict(richtung=direction, rel_orbit=track, n_ref=len(ref_passes))
            log["spurergebnisse"].append(outcome)
            if len(ref_passes) < MIN_REF:
                outcome["status"] = "zu_wenige_Referenzen"
                print(f"{direction} {track} übersprungen, {len(ref_passes)} Referenzen.")
                continue
            _, _, reference = make_reference(ref_passes)
            pairs = [(p, smooth(mosaic_of_pass(p))) for p in passes]
            print(f"\n{direction} {track}. Histogramme für {len(pairs)} Ereignistermine.", flush=True)
            water_db, counts = water_threshold(pairs, terrain, aoi)
            outcome.update(status="berechnet", wasser_db=water_db,
                           wasser_methode="Vorgabe" if counts is None else "Otsu_gepoolt",
                           hist_min=HIST_MIN, hist_max=HIST_MAX, hist_bins=BINS,
                           hist_raster=HIST_GRID, hist_counts=counts)
            save_log(log_path, log)
            candidates = []
            processed_dates = []
            for p, event in pairs:
                if diagnose and p["day"] != DIAGNOSE_TAG:
                    continue
                print(f"Berechne {p['utc']} ...", flush=True)
                candidate, raw, diagnostic, row = classify(
                    p, event, reference, terrain, eligible, aoi, water_db, len(ref_passes)
                )
                name = f"{prefix}_{p['day'].replace('-', '')}_{direction[0]}{track}_{p['orbit']}"
                row.update(
                    datei_B=name + "_B.tif" if do_export else "",
                    datei_ohneJRC=name + "_ohneJRC.tif" if do_export and EXPORT_OHNE_JRC else "",
                )
                log["zeitergebnisse"].append(row)
                save_csv(csv_path, log["zeitergebnisse"])
                save_log(log_path, log)
                if row["kandidaten_km2"] is None:
                    print(f"  {row['status']}. Abdeckung/Referenzstreuung prüfen.")
                else:
                    print(f"  B {row['kandidaten_km2']:.3f} km² | "
                          f"ohne JRC {row['ohneJRC_kandidaten_km2']:.3f} km² | "
                          f"auswertbar B {row['auswertbar_km2']:.3f} km² "
                          f"({row['auswertbar_prozent']:.2f} % AOI)")
                candidates.append(candidate)
                processed_dates.append(p["utc"])
                if do_export:
                    start_export(candidate, name + "_B", aoi, NODATA, log, log_path)
                    if EXPORT_OHNE_JRC:
                        start_export(raw, name + "_ohneJRC", aoi, NODATA, log, log_path)
                    if p["day"] == DIAGNOSE_TAG:
                        start_export(diagnostic.toFloat(), name + "_diagnostik", aoi,
                                     FLOAT_NODATA, log, log_path)
            outcome["ausgewertete_zeitpunkte"] = processed_dates
            if do_export and EXPORT_HAEUFIGKEIT and candidates:
                summary = temporal_summary(candidates)
                start_export(summary, f"{prefix}_{direction[0]}{track}_B_haeufigkeit",
                             aoi, FLOAT_NODATA, log, log_path)
        if not log["zeitergebnisse"]:
            raise ValueError("Keine Spur mit genügend Referenzüberflügen.")
        log["status"] = "Berechnung_abgeschlossen_Exportstatus_separat_pruefen" if do_export else "Berechnung_abgeschlossen"
    except Exception as exc:
        log.update(status="abgebrochen", fehler=str(exc))
        raise
    finally:
        save_log(log_path, log)
        print(f"\nLokales Protokoll {log_path}")
    print(f"Lokale Zeitreihe {csv_path}")
    print(f"Drive-Aufgaben gestartet {len(log['aufgaben'])}")
    if do_export:
        print(f"Exportabschluss und mögliche Fehler prüfen {TASKS_URL}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="GEO402 – Hochwasserkandidatenzeitreihe")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--inventar", action="store_true", help="Szenenliste und lokales Protokoll")
    modes.add_argument("--diagnose", action="store_true", help="Einzeltermin, lokale Ausgaben")
    args = parser.parse_args()
    try:
        main(inventory_only=args.inventar, diagnose=args.diagnose)
    except (ValueError, OSError, ee.EEException) as exc:
        raise SystemExit(f"Abbruch: {exc}") from exc
