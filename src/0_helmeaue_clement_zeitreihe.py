# -*- coding: utf-8 -*-
# GEO402 | Helmeaue | Hochwasserkandidaten je Sentinel-1-Überflug
#
# VOR DEM START IN PYCHARM
# 1. Im Terminal des gewählten Projektinterpreters: python -m pip install earthengine-api
# 2. EE_PROJECT und AOI_GEOJSON unten prüfen. Den Windows-Pfad als r"..." schreiben.
#    Die Grenze aus QGIS als zweidimensionales Polygon-GeoJSON in EPSG:4326 exportieren.
# 3. REF_START / REF_END und EVENT_START / EVENT_END prüfen. Alle Zeiten sind UTC,
#    Start inklusive, Ende EXKLUSIVE. Für den einzelnen 06.01. wäre das Ereignisfenster
#    "2024-01-06" bis "2024-01-07". Für die Zeitreihe die Voreinstellung verwenden.
# 4. Der Referenzzeitraum ist ein Vorschlag. Mit Pegelverlauf und Voraufnahmen prüfen,
#    welche Überflüge hochwasserfrei sind. Diese ggf. in REF_DATES eintragen.
#    Nur die Szenenliste anzeigen: python helmeaue_clement_zeitreihe.py --inventar
# 5. Mit Run in PyCharm oder python helmeaue_clement_zeitreihe.py starten.
#    Anmeldung wie bisher. Aufgaben: https://code.earthengine.google.com/tasks
#    Die aktiven Einstellungszeilen stehen direkt unter den Imports. Beispiele:
#    EE_PROJECT = "geo402-helmeaue"
#    AOI_GEOJSON = Path(r"D:\GEO402\Untersuchungsgebiet.geojson")
#    REF_START, REF_END = "2023-10-01", "2023-12-16"
#    EVENT_START, EVENT_END = "2023-12-20", "2024-02-01"
#    TRACKS = [("ASCENDING", 117)]
#    POL = "VV"
#
# ERGEBNIS nach erfolgreichem Abschluss der Aufgaben im Google-Drive-Ordner:
#   * je Überflug ein 1-Band-GeoTIFF im gemeinsamen 10-m-Raster (EPSG:25832)
#     1 = Kandidat, 0 = ausgewertet, beide Kriterien nicht gemeinsam erfüllt,
#     255 = NoData (außerhalb der Auswertung, fehlende Beobachtung/Referenz,
#     Gelände ausgeschlossen, Dauerwasser oder unbekannter Dauerwasserstatus).
#   * eine CSV für die Zeitreihe mit Flächen in km² und Schwellen in dB.
#     Zur Interpretation je Termin auswertbare Fläche und Abdeckung mitlesen.
#   * lokal neben dem Skript: Laufprotokoll mit Szenen-IDs, Zeiten und Parametern.
# Quellen und Entscheidungen zur Methodenübertragung stehen bei den Arbeitsschritten.

import argparse
from collections import defaultdict
from datetime import date, datetime, timezone
import hashlib
from importlib.metadata import version
import json
import math
from pathlib import Path

import ee

# ---- Diese Einstellungen vor dem Start prüfen ---------------------------------
EE_PROJECT = "geo402-helmeaue"
AOI_GEOJSON = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Inputs\Untersuchungsgebiet\untersuchungsgebiet_GEE.geojson")
REF_START, REF_END = "2023-10-01", "2023-12-16"
EVENT_START, EVENT_END = "2023-12-20", "2024-02-01"
REF_DATES = None  # oder eine Menge geprüfter Datumsstrings ("JJJJ-MM-TT"), mindestens MIN_REF je Spur
TRACKS = [("ASCENDING", 117)]  # erprobte Spur; None = alle gefundenen Spuren mit eigener Referenz
POL = "VV"  # für einen getrennten Durchlauf auf "VH" ändern
DRIVE_FOLDER = "GEO402_Helmeaue"

# ---- Methodische Parameter ---------------------------------------------------
MIN_REF = 3  # eigene Mindestzahl unterschiedlicher Überflüge, auch pro Pixel
FC = 1.5  # Faktor für den Änderungsschwellenwert nach Clement / Long
WATER_DB = None  # None: gemeinsames Otsu-Ereignishistogramm je Spur/POL.
# Alternativ hier einen fachlich begründeten absoluten dB-Wert für POL eintragen.
SLOPE_MAX, HAND_MAX = 3.0, 20.0  # Grad, Meter
GSW_YEAR = 2021  # Jahr vor dem Ereignis: Klasse 3 = Dauerwasser
S1 = "COPERNICUS/S1_GRD"
DEM = "USGS/SRTMGL1_003"              # Geländehöhe ~30 m für die Hangneigung
HAND = "MERIT/Hydro/v1_0_1"           # Band hnd, ~90 m
GSW = "JRC/GSW1_4/YearlyHistory"      # waterClass, 30 m
CRS = "EPSG:25832"
GRID = [10, 0, 0, 0, -10, 0]          # identischer Rasterursprung für alle Exporte
HIST_GRID = [50, 0, 0, 0, -50, 0]     # Stichprobenraster nur für den absoluten Grenzwert
HIST_MIN, HIST_MAX, BINS = -60, 10, 280  # 0,25-dB-Klassen
NODATA = 255
TASKS_URL = "https://code.earthengine.google.com/tasks"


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


def check_settings():
    dates = [date.fromisoformat(x) for x in (REF_START, REF_END, EVENT_START, EVENT_END)]
    if not dates[0] < dates[1] <= dates[2] < dates[3]:
        raise ValueError("Erwartet: REF_START < REF_END <= EVENT_START < EVENT_END.")
    if not EE_PROJECT or POL not in ("VV", "VH") or MIN_REF < 2 or FC <= 0:
        raise ValueError("Projekt-ID, POL, MIN_REF und FC prüfen.")
    if WATER_DB is not None and not math.isfinite(WATER_DB):
        raise ValueError("WATER_DB muss None oder ein endlicher dB-Wert sein.")
    if TRACKS is not None and (not TRACKS or any(
            p not in ("ASCENDING", "DESCENDING") or not 1 <= n <= 175 for p, n in TRACKS)):
        raise ValueError("TRACKS prüfen. Für alle Spuren None verwenden.")
    if REF_DATES is not None and any(
            not dates[0] <= date.fromisoformat(d) < dates[1] for d in REF_DATES):
        raise ValueError("Alle REF_DATES müssen im Referenzfenster liegen.")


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
    return smooth(stack.median().updateMask(stack.count().gte(MIN_REF))).rename("ref")


def analysis_masks():
    # Lokale Übertragung des Geländefilters: flach ODER gewässernah/niedrig.
    # Ausgeschlossen wird Gelände, das BEIDE Grenzwerte überschreitet.
    slope = ee.Terrain.slope(ee.Image(DEM).select("elevation"))
    hand = ee.Image(HAND).select("hnd")
    terrain = slope.lte(SLOPE_MAX).Or(hand.lte(HAND_MAX))
    # Ergänzung zur Originalmethode; historischer Stellvertreter für Dauerwasser.
    # Klassen 1 = Land, 2 = saisonales Wasser bleiben auswertbar. Klasse 0/fehlend
    # und 3 werden im Ausgabe-TIFF als 255 geführt, auch am Stausee Kelbra.
    annual = ee.ImageCollection(GSW).filter(ee.Filter.eq("year", GSW_YEAR))
    water_class = ee.Image(annual.first()).select("waterClass")
    return terrain, water_class.eq(1).Or(water_class.eq(2))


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


def classify(entry, event, reference, terrain, eligible_land, aoi, water_db, n_ref):
    # COPERNICUS/S1_GRD liegt in dB vor. Ereignis minus Referenz ist eine dB-Differenz.
    grid = dict(geometry=aoi, crs=CRS, crsTransform=GRID, maxPixels=500_000_000, tileScale=4)
    delta = event.subtract(reference).updateMask(terrain).rename("d")
    both = ee.Reducer.mean().combine(reducer2=ee.Reducer.stdDev(), sharedInputs=True)
    stats = delta.reduceRegion(reducer=both, **grid)
    # Neutrale Rechenwerte dienen nur bei null/leeren Statistiken; sd > 0
    # sperrt in diesem Fall das ganze Ergebnis als NoData.
    mean_raw, sd_raw = stats.get("d_mean", 0), stats.get("d_stdDev", 0)
    mean = ee.Number(ee.Algorithms.If(mean_raw, mean_raw, 0))
    sd = ee.Number(ee.Algorithms.If(sd_raw, sd_raw, 0))
    cut = mean.subtract(sd.multiply(FC)).min(0)  # nur Abnahmen zulassen
    candidate = (delta.lt(cut).And(event.lt(water_db)).updateMask(eligible_land)
                 .updateMask(ee.Image.constant(sd.gt(0))).rename("kandidat").toUint8())

    area = ee.Image.pixelArea().divide(1e6)
    areas = (area.rename("aoi").addBands(area.updateMask(candidate.mask()).rename("gueltig"))
             .addBands(area.multiply(candidate).rename("kandidat"))
             .reduceRegion(reducer=ee.Reducer.sum(), **grid))
    valid_raw = areas.get("gueltig", 0)
    valid = ee.Number(ee.Algorithms.If(valid_raw, valid_raw, 0))
    aoi_raw = areas.get("aoi", 0)
    total = ee.Number(ee.Algorithms.If(aoi_raw, aoi_raw, 0))
    feature = ee.Feature(None, {
        "zeit_utc": entry["utc"], "pass": entry["direction"], "rel_orbit": entry["track"],
        "abs_orbit": entry["orbit"], "pol": POL, "n_ref_ueberfluege": n_ref,
        "delta_mittel_db": ee.Algorithms.If(stats.contains("d_mean"), mean_raw, None),
        "delta_sd_db": ee.Algorithms.If(stats.contains("d_stdDev"), sd_raw, None),
        "delta_grenze_db": ee.Algorithms.If(sd.gt(0), cut, None), "wasser_grenze_db": water_db,
        "aoi_km2": total, "auswertbar_km2": valid,
        "auswertbar_prozent": ee.Algorithms.If(total.gt(0), valid.divide(total).multiply(100), None),
        "kandidaten_km2": ee.Algorithms.If(valid.gt(0), areas.get("kandidat", 0), None),
        "status": ee.Algorithms.If(valid.gt(0), "ausgewertet", "keine_auswertbaren_Pixel"),
    })
    raster = candidate.clip(aoi).unmask(NODATA, sameFootprint=False).toUint8()
    return raster, feature


def save_log(path, data):
    # Nach jeder gestarteten Aufgabe aktualisieren.
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    tmp.replace(path)


def main(inventory_only=False):
    check_settings()
    geometries, aoi_hash = read_aoi()
    ee.Authenticate()
    ee.Initialize(project=EE_PROJECT)
    aoi = ee.FeatureCollection([ee.Feature(ee.Geometry(g, proj="EPSG:4326", geodesic=False))
                                for g in geometries]).geometry(maxError=1)
    s1 = (ee.ImageCollection(S1).filterBounds(aoi)
          .filter(ee.Filter.eq("platform_number", "A"))
          .filter(ee.Filter.eq("instrumentMode", "IW"))
          .filter(ee.Filter.eq("resolution_meters", 10))
          .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
          .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH")))
    refs = inventory(s1, REF_START, REF_END)
    events = inventory(s1, EVENT_START, EVENT_END)
    selected = [p for p in refs if REF_DATES is None or p["day"] in REF_DATES]
    for title, entries in [("Vorfenster", refs), ("Ereignisfenster", events)]:
        print(f"\n{title} ({len(entries)} Überflüge)")
        for p in entries:
            print(f"  {p['utc']}  {p['direction']} {p['track']}, Orbit {p['orbit']}, "
                  f"{len(p['scenes'])} Teilbild(er)")

    run = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix = f"Helme_{POL}_{run}"
    log_path = Path(__file__).resolve().with_name(prefix + "_protokoll.json")
    log = dict(aoi_datei=str(AOI_GEOJSON), aoi_sha256=aoi_hash, aoi_geometrien=geometries,
               projekt=EE_PROJECT, api_version=version("earthengine-api"), plattform="S1A",
               modus="IW", polarisation=POL, spuren=TRACKS, quelle=S1, crs=CRS, raster=GRID,
               referenz=[REF_START, REF_END], ereignis=[EVENT_START, EVENT_END], ende="exklusive (UTC)",
               mindestzahl_ref=MIN_REF, fc=FC, medianfenster_px=5, dgm=DEM, hand=HAND,
               hand_max_m=HAND_MAX, hang_max_grad=SLOPE_MAX, gsw=GSW, gsw_jahr=GSW_YEAR,
               nodata=NODATA, drive_ordner=DRIVE_FOLDER, inventar_modus=inventory_only,
               vorinventar=refs, verwendbare_voraufnahmen=selected, ereignisinventar=events,
               spurergebnisse=[], aufgaben=[])
    save_log(log_path, log)
    print("\nProtokoll:", log_path)
    if inventory_only:
        return
    if not events:
        raise ValueError("Keine Ereignisaufnahme. Gebiet, Zeitraum und TRACKS prüfen.")

    terrain, eligible_land = analysis_masks()
    by_track = defaultdict(list)
    for p in events:
        by_track[(p["direction"], p["track"])].append(p)
    features = []
    for (direction, orbit), series in by_track.items():
        ref_passes = [p for p in selected if (p["direction"], p["track"]) == (direction, orbit)]
        outcome = dict(richtung=direction, rel_orbit=orbit, n_ref=len(ref_passes))
        log["spurergebnisse"].append(outcome)
        if len(ref_passes) < MIN_REF:
            outcome["status"] = f"übersprungen: weniger als {MIN_REF} Referenzüberflüge"
            print(direction, orbit, outcome["status"])
            save_log(log_path, log)
            continue
        reference = make_reference(ref_passes)
        pairs = [(p, smooth(mosaic_of_pass(p))) for p in series]
        print(f"\n{direction} {orbit}: {len(ref_passes)} Referenzen, {len(pairs)} Ereignistermine")
        threshold, counts = water_threshold(pairs, terrain, aoi)
        outcome.update(status="bearbeitet", wasser_db=threshold,
                       wasser_methode="vorgegeben" if counts is None else "Otsu, gepoolt je Spur/POL",
                       hist_min_db=HIST_MIN, hist_max_db=HIST_MAX, hist_raster=HIST_GRID,
                       hist_anzahl_pro_klasse=counts)
        save_log(log_path, log)
        print(f"Absolute Wasserschwelle {threshold:.2f} dB")
        for p, event in pairs:
            raster, row = classify(p, event, reference, terrain, eligible_land,
                                   aoi, threshold, len(ref_passes))
            name = f"{prefix}_{p['day'].replace('-', '')}_{direction[0]}{orbit}_{p['orbit']}"
            task = ee.batch.Export.image.toDrive(
                image=raster, description=name, folder=DRIVE_FOLDER, fileNamePrefix=name,
                region=aoi, crs=CRS, crsTransform=GRID, maxPixels=500_000_000,
                fileFormat="GeoTIFF", formatOptions={"noData": NODATA, "cloudOptimized": True})
            task.start()
            log["aufgaben"].append(dict(name=name, id=task.id, typ="GeoTIFF", datum=p["day"]))
            save_log(log_path, log)
            features.append(row.set("datei", name + ".tif"))
            print("TIFF-Aufgabe gestartet:", p["day"], task.id)
    if not features:
        raise ValueError("Keine Spur mit genügend Referenzüberflügen; siehe Protokoll.")

    fields = ["zeit_utc", "pass", "rel_orbit", "abs_orbit", "pol", "n_ref_ueberfluege",
              "delta_mittel_db", "delta_sd_db", "delta_grenze_db", "wasser_grenze_db",
              "aoi_km2", "auswertbar_km2", "auswertbar_prozent", "kandidaten_km2", "status", "datei"]
    name = prefix + "_zeitreihe"
    task = ee.batch.Export.table.toDrive(
        collection=ee.FeatureCollection(features).sort("zeit_utc"), description=name,
        folder=DRIVE_FOLDER, fileNamePrefix=name, fileFormat="CSV", selectors=fields)
    task.start()
    log["aufgaben"].append(dict(name=name, id=task.id, typ="CSV"))
    save_log(log_path, log)
    print(f"\n{len(features)} TIFF-Aufgaben und 1 CSV-Aufgabe gestartet. Status: {TASKS_URL}"
          f"\nNach COMPLETED in Google Drive → {DRIVE_FOLDER}. In QGIS Band 1 als Palettenraster öffnen.")


# Methodik: Clement et al., Processing steps & Fig. 2: https://doi.org/10.1111/jfr3.12303
# Otsu für SAR-Histogramme im überarbeiteten Kapitel 4 der Dissertation:
# https://theses.ncl.ac.uk/jspui/handle/10443/4929
# GEE Sentinel-1: https://developers.google.com/earth-engine/guides/sentinel1
# SAR-Katalog: https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S1_GRD
# Hang: https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003
# HAND: https://developers.google.com/earth-engine/datasets/catalog/MERIT_Hydro_v1_0_1
# Dauerwasser: https://developers.google.com/earth-engine/datasets/catalog/JRC_GSW1_4_YearlyHistory
# Export: https://developers.google.com/earth-engine/apidocs/export-image-todrive
# Lokal festgelegt: Zeitraum, Mindestabdeckung der Referenz, 10-m-Gitter, Geländedaten,
# JRC-Ausschluss und Histogrammaggregation. Das Produkt beschreibt unvalidierte Kandidaten.

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="GEO402 – Kandidatenzeitreihe für die Helmeaue")
    parser.add_argument("--inventar", action="store_true", help="Szenen auflisten und lokal protokollieren")
    try:
        main(parser.parse_args().inventar)
    except (ValueError, OSError, ee.EEException) as exc:
        raise SystemExit(f"Abbruch: {exc}") from exc
