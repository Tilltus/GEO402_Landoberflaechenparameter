# -*- coding: utf-8 -*-
# GEO402 | Helmeaue | Hochwasserkandidaten je Sentinel-1-Überflug
#
# START IN VS CODE
# 1. Im Projekt die vorhandene .venv als Python-Interpreter auswählen.
#    Falls das Paket fehlt: python -m pip install earthengine-api
# 2. EE_PROJECT und AOI_GEOJSON unten prüfen. Die Gebietsgrenze muss ein
#    Polygon oder MultiPolygon in EPSG:4326 sein (Windows-Pfad als r"...").
# 3. Zum Testen EXPORT_DRIVE = False lassen und oben rechts auf ▶ klicken.
#    Alternativ im Terminal: python helmeaue_clement_zeitreihe_test.py
#    DIAGNOSE_TAG wählt den zu prüfenden Überflug. Standard: 6. Januar 2024.
#    Der Test vergleicht zwei Regeln für die JRC-Jahreskarte bei identischen
#    SAR-Daten, Geländekriterien und dB-Schwellen. A lässt die Klassen 1/2 zu.
#    B schließt die kartierte Klasse 3 aus. Bei Klasse 0 und bei fehlendem
#    JRC-Wert entscheidet in B der SAR-Test. Der historische Status bleibt unbekannt.
#    Der Test schreibt die Maskendiagnose ins Terminal und in ein lokales
#    JSON-Protokoll neben diesem Skript. Earth Engine berechnet die Werte online.
# 4. Das ganze Ereignisfenster beibehalten, wenn die Wasserschwelle mit dem
#    bisherigen Vier-Termine-Lauf vergleichbar sein soll. Bei WATER_DB = None
#    nutzt Otsu alle Termine derselben Spur und Polarisation in diesem Fenster.
# 5. Für die vollständige Zeitreihe JRC_EXPORT_VARIANTE wählen und EXPORT_DRIVE = True setzen. Erst dann werden
#    je Termin ein GeoTIFF und je Lauf eine CSV als Drive-Aufgaben gestartet.
#    Für eine reine Szenenliste: python helmeaue_clement_zeitreihe_test.py --inventar
#
# GeoTIFF: 10-m-Gitter (EPSG:25832). 1 = Kandidat, 0 = gültig ohne Treffer,
# 255 = NoData. Die CSV gibt die auswertbare Fläche und die Kandidatenfläche
# in km² sowie die Schwellenwerte in dB an. Alle Fenster sind in UTC angegeben,
# Start inklusive, Ende exklusive. Den Vorzustand mit Voraufnahmen/Pegeln prüfen.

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
EXPORT_DRIVE = False            # False: Diagnose | True: Export für das ganze Ereignisfenster
JRC_EXPORT_VARIANTE = "A"       # nur für Exporte; der Test berechnet immer A und B
DIAGNOSE_TAG = "2024-01-06"     # nur bei EXPORT_DRIVE = False ausgewertet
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
GSW_YEAR = 2021  # historisches Vergleichsjahr: Klasse 3 = Dauerwasser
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


def check_settings(inventory_only=False):
    dates = [date.fromisoformat(x) for x in (REF_START, REF_END, EVENT_START, EVENT_END)]
    if not dates[0] < dates[1] <= dates[2] < dates[3]:
        raise ValueError("Erwartet: REF_START < REF_END <= EVENT_START < EVENT_END.")
    if not isinstance(EXPORT_DRIVE, bool):
        raise ValueError("EXPORT_DRIVE als False oder True ohne Anführungszeichen setzen.")
    if EXPORT_DRIVE and JRC_EXPORT_VARIANTE not in ("A", "B"):
        raise ValueError('JRC_EXPORT_VARIANTE als "A" oder "B" setzen.')
    if not inventory_only and not EXPORT_DRIVE and not dates[2] <= date.fromisoformat(DIAGNOSE_TAG) < dates[3]:
        raise ValueError("DIAGNOSE_TAG muss im Ereignisfenster liegen.")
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
    median = stack.median()
    ausreichend = median.updateMask(stack.count().gte(MIN_REF))
    reference = smooth(ausreichend).rename("ref")
    return median, ausreichend, reference


def analysis_masks():
    # Bei vorhandenen Eingangswerten reicht Hang <= SLOPE_MAX oder HAND <= HAND_MAX.
    # Eine fehlende Hang- oder HAND-Beobachtung kann die gemeinsame Maske einschränken.
    slope = ee.Terrain.slope(ee.Image(DEM).select("elevation"))
    hand = ee.Image(HAND).select("hnd")
    terrain = slope.lte(SLOPE_MAX).Or(hand.lte(HAND_MAX))
    # Historische JRC-Jahreskarte. Variante A verlangt Klasse 1 oder 2.
    annual = ee.ImageCollection(GSW).filter(ee.Filter.eq("year", GSW_YEAR))
    water_class = ee.Image(annual.first()).select("waterClass")
    eligible_land = water_class.eq(1).Or(water_class.eq(2))
    return terrain, water_class, eligible_land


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


def diagnose_masken(entry, event, ref_stufen, gemeinsam, delta, terrain, water_class, eligible_land, aoi):
    # count() zählt unmaskierte Pixel einschließlich echter Nullwerte. Auf jedem
    # Band dasselbe 10-m-Gitter wie bei der CSV verwenden (Pixelmitte in der AOI).
    # Zwischenstufen vor dem Otsu-Histogramm ausgeben: So ist der Verlust auch
    # sichtbar, wenn nach einer Maske kein verwendbares Histogramm übrig bleibt.
    median, mit_mindestzahl, reference = ref_stufen
    stufen = [
        ("gebiet", "Untersuchungsgebiet", ee.Image.constant(1)),
        ("ereignis_roh", "Ereignis vor eigenen Filtern", mosaic_of_pass(entry)),
        ("ereignis_glatt", "Ereignis nach 5×5-Median", event),
        ("ref_roh", "Referenzmedian, mind. 1 Beobachtung", median),
        ("ref_min", f"Referenz mit mind. {MIN_REF} Beobachtungen", mit_mindestzahl),
        ("ref_glatt", "Referenz nach 5×5-Median", reference),
        ("gemeinsam", "Differenz vor Zusatzmasken", gemeinsam),
        ("gelaende", "Nach Geländemaske (Hang/HAND)", delta),
        ("jrc_land", "Danach mit JRC-Klasse 1 oder 2", delta.updateMask(eligible_land)),
    ]
    baender = [bild.rename(key) for key, _, bild in stufen]
    # terrain hat gültige Zahlen 0/1. Hier zählt seine Datenmaske unabhängig
    # davon, ob ein gültiger Pixel die beiden Geländeschwellen überschreitet.
    baender.append(gemeinsam.updateMask(terrain.mask()).rename("gelaende_daten"))
    # JRC-Klassen nur dort zählen, wo die Differenz nach dem Geländefilter gilt.
    for klasse in range(4):
        baender.append(delta.updateMask(water_class.eq(klasse)).rename(f"jrc_{klasse}"))
    print(f"\nMaskendiagnose {entry['utc']} | {POL} | {entry['direction']} {entry['track']}", flush=True)
    stats = ee.Image.cat(*baender).reduceRegion(reducer=ee.Reducer.count(), **grid_region(aoi)).getInfo()
    keys = [key for key, _, _ in stufen] + ["gelaende_daten"] + [f"jrc_{k}" for k in range(4)]
    n = {key: int(stats.get(key) or 0) for key in keys}
    gesamt = n["gebiet"]
    if not gesamt:
        raise ValueError("Keine Pixelmitte im Untersuchungsgebiet. GeoJSON und Raster prüfen.")
    print("01–02 prüfen das Ereignisbild, 03–05 separat die Referenz. Ab 06 überlagern sich beide.")
    print(f"{'Auswertbarer Bereich':43} {'Pixel':>10} {'km² (ca.)':>11} {'% Gebiet':>10}")
    for i, (key, label, _) in enumerate(stufen):
        anzahl = n[key]
        print(f"{i:02d} {label:40} {anzahl:10d} {anzahl / 10000:11.3f} {100 * anzahl / gesamt:10.3f}")
    print(f"Verlust gültiger Fläche am 10-m-Raster: "
          f"Gelände {(n['gemeinsam'] - n['gelaende']) / 10000:.3f} km² | "
          f"JRC (A) {(n['gelaende'] - n['jrc_land']) / 10000:.3f} km²")
    n["gelaende_ohne_daten"] = n["gemeinsam"] - n["gelaende_daten"]
    n["gelaende_ueber_grenzen"] = n["gelaende_daten"] - n["gelaende"]
    print(f"Schritt 07: Hang über {SLOPE_MAX:g}° UND HAND über {HAND_MAX:g} m: "
          f"{n['gelaende_ueber_grenzen'] / 10000:.3f} km². "
          f"Fehlende Geländedaten: {n['gelaende_ohne_daten'] / 10000:.3f} km².")
    belegt = sum(n[f"jrc_{k}"] for k in range(4))
    n["jrc_maskiert"] = n["gelaende"] - belegt
    print(f"JRC {GSW_YEAR} nach Gelände, in Pixeln: "
          f"1 Land = {n['jrc_1']}, 2 saisonal = {n['jrc_2']}, "
          f"3 dauerhaft = {n['jrc_3']}, 0 ohne Daten = {n['jrc_0']}, "
          f"ohne gültigen Klassenwert = {n['jrc_maskiert']}.")
    return n


def diagnose_ergebnis(candidate, row, aoi, stufen):
    # Das fachliche Ergebnis vor clip/unmask(255) prüfen: 0 zählt als ausgewertet.
    baender = ee.Image.cat(
        candidate.rename("gueltig"),
        candidate.updateMask(candidate.eq(0)).rename("klasse_0"),
        candidate.updateMask(candidate.eq(1)).rename("klasse_1"),
    )
    stats = baender.reduceRegion(reducer=ee.Reducer.count(), **grid_region(aoi))
    daten = ee.Dictionary({"pixel": stats, "csv_werte": row.toDictionary()}).getInfo()
    n = {key: int(daten["pixel"].get(key) or 0) for key in ("gueltig", "klasse_0", "klasse_1")}
    daten["pixel"] = n
    werte = daten["csv_werte"]
    print(f"09 Gültig vor Export: {n['gueltig']} Pixel | ca. {n['gueltig'] / 10000:.3f} km² "
          f"| {100 * n['gueltig'] / stufen['gebiet']:.3f} % des Gebiets")
    print(f"   Klasse 0 = {n['klasse_0']} | Klasse 1 = {n['klasse_1']} | "
          f"NoData innerhalb der AOI = {stufen['gebiet'] - n['gueltig']} Pixel")
    print(f"Flächen nach CSV-Berechnung: AOI {werte['aoi_km2']:.3f} km², "
          f"auswertbar {werte['auswertbar_km2']:.3f} km².")
    if werte.get("kandidaten_km2") is not None:
        print(f"Kandidaten {werte['kandidaten_km2']:.3f} km² | "
              f"Δ-Grenze {werte['delta_grenze_db']:.3f} dB | "
              f"Wassergrenze {werte['wasser_grenze_db']:.2f} dB")
    else:
        print("Keine auswertbare Kandidatenfläche. Abdeckung und Streuung der Differenz prüfen.")
    return daten


def classify(entry, event, delta, eligible_land, aoi, water_db, n_ref):
    grid = grid_region(aoi)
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
    return candidate, feature


def save_log(path, data):
    # Diagnose und Aufgabenstand jeweils als vollständiges lokales JSON sichern.
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    tmp.replace(path)


def main(inventory_only=False):
    check_settings(inventory_only)
    geometries, aoi_hash = read_aoi()
    if not inventory_only:
        if EXPORT_DRIVE:
            print(f"Exportlauf für {EVENT_START} bis {EVENT_END} (Ende exklusiv).")
        else:
            print(f"Diagnoselauf für {DIAGNOSE_TAG}. Drive-Export ist ausgeschaltet.")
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
    if not inventory_only:
        prefix += f"_JRC{JRC_EXPORT_VARIANTE}" if EXPORT_DRIVE else "_diagnose"
    log_path = Path(__file__).resolve().with_name(prefix + "_protokoll.json")
    log = dict(aoi_datei=str(AOI_GEOJSON), aoi_sha256=aoi_hash, aoi_geometrien=geometries,
               projekt=EE_PROJECT, api_version=version("earthengine-api"), plattform="S1A",
               modus="IW", polarisation=POL, spuren=TRACKS, quelle=S1, crs=CRS, raster=GRID,
               referenz=[REF_START, REF_END], ereignis=[EVENT_START, EVENT_END], ende="exklusive (UTC)",
               mindestzahl_ref=MIN_REF, fc=FC, medianfenster_px=5, dgm=DEM, hand=HAND,
               hand_max_m=HAND_MAX, hang_max_grad=SLOPE_MAX, gsw=GSW, gsw_jahr=GSW_YEAR,
               nodata=NODATA, drive_ordner=DRIVE_FOLDER, inventar_modus=inventory_only,
               drive_export=EXPORT_DRIVE and not inventory_only,
               jrc_export_variante=JRC_EXPORT_VARIANTE if EXPORT_DRIVE and not inventory_only else None,
               jrc_regeln={"A": "Klassen 1 und 2 zulassen",
                           "B": "Klasse 3 ausschließen; JRC-Status bei Klasse 0/fehlend unbekannt"},
               diagnose_tag=DIAGNOSE_TAG if not (EXPORT_DRIVE or inventory_only) else None,
               vorinventar=refs, verwendbare_voraufnahmen=selected, ereignisinventar=events,
               spurergebnisse=[], aufgaben=[])
    save_log(log_path, log)
    print("\nProtokoll:", log_path)
    if inventory_only:
        return
    if not events:
        raise ValueError("Keine Ereignisaufnahme. Gebiet, Zeitraum und TRACKS prüfen.")
    if not EXPORT_DRIVE and not any(p["day"] == DIAGNOSE_TAG for p in events):
        raise ValueError(f"Kein Überflug am {DIAGNOSE_TAG} in den gewählten Spuren. Siehe Inventar.")

    terrain, water_class, eligible_land = analysis_masks()
    # Die Null füllt ausschließlich das Ausschlusskriterium "kartiertes Dauerwasser".
    # Fehlende SAR-, Referenz- und Geländedaten bleiben durch delta maskiert.
    dauerwasser = water_class.eq(3).unmask(0, sameFootprint=False)
    jrc_masken = {"A": eligible_land, "B": dauerwasser.Not()}
    by_track = defaultdict(list)
    for p in events:
        by_track[(p["direction"], p["track"])].append(p)
    features = []
    for (direction, orbit), series in by_track.items():
        if not EXPORT_DRIVE and not any(p["day"] == DIAGNOSE_TAG for p in series):
            continue
        ref_passes = [p for p in selected if (p["direction"], p["track"]) == (direction, orbit)]
        outcome = dict(richtung=direction, rel_orbit=orbit, n_ref=len(ref_passes))
        log["spurergebnisse"].append(outcome)
        if len(ref_passes) < MIN_REF:
            outcome["status"] = f"übersprungen: weniger als {MIN_REF} Referenzüberflüge"
            print(direction, orbit, outcome["status"])
            save_log(log_path, log)
            continue
        ref_stufen = make_reference(ref_passes)
        reference = ref_stufen[-1]
        pairs = [(p, smooth(mosaic_of_pass(p))) for p in series]
        print(f"\n{direction} {orbit}: {len(ref_passes)} Referenzen, {len(pairs)} Ereignistermine")
        auswertung = []
        outcome["diagnose"] = []
        for p, event in pairs:
            if not EXPORT_DRIVE and p["day"] != DIAGNOSE_TAG:
                continue
            # Ereignis minus Referenz in dB; Gelände vor der Änderungsschwelle anwenden.
            gemeinsam = event.subtract(reference)
            delta = gemeinsam.updateMask(terrain).rename("d")
            bericht = None
            if not EXPORT_DRIVE:
                stufen = diagnose_masken(p, event, ref_stufen, gemeinsam, delta, terrain,
                                        water_class, eligible_land, aoi)
                bericht = dict(zeit_utc=p["utc"], abs_orbit=p["orbit"], gueltige_pixel=stufen)
                outcome["diagnose"].append(bericht)
                save_log(log_path, log)
            auswertung.append((p, event, delta, bericht))

        # Alle Termine der Spur für die gepoolte Otsu-Schwelle beibehalten,
        # auch wenn die Klassifikation im Test nur für einen Termin erfolgt.
        threshold, counts = water_threshold(pairs, terrain, aoi)
        outcome.update(status="bearbeitet", wasser_db=threshold,
                       wasser_methode="vorgegeben" if counts is None else "Otsu, gepoolt je Spur/POL",
                       hist_min_db=HIST_MIN, hist_max_db=HIST_MAX, hist_raster=HIST_GRID,
                       hist_anzahl_pro_klasse=counts)
        save_log(log_path, log)
        print(f"Absolute Wasserschwelle {threshold:.2f} dB")
        for p, event, delta, bericht in auswertung:
            if not EXPORT_DRIVE:
                for variante, key in (("A", "ergebnis"), ("B", "ergebnis_b")):
                    print(f"\nVariante {variante} | {log['jrc_regeln'][variante]}")
                    candidate, row = classify(p, event, delta, jrc_masken[variante], aoi,
                                              threshold, len(ref_passes))
                    bericht[key] = diagnose_ergebnis(candidate, row, aoi, bericht["gueltige_pixel"])
                a = bericht["ergebnis"]["pixel"]
                b = bericht["ergebnis_b"]["pixel"]
                mehr_flaeche = (b["gueltig"] - a["gueltig"]) / 10000
                mehr_kandidaten = (b["klasse_1"] - a["klasse_1"]) / 10000
                print(f"\nA/B-Vergleich im 10-m-Raster: Bei unbekanntem JRC-Status "
                      f"wertet B zusätzlich {mehr_flaeche:.3f} km² aus. "
                      f"Davon sind {mehr_kandidaten:.3f} km² Hochwasserkandidaten.")
                save_log(log_path, log)
                continue

            candidate, row = classify(p, event, delta, jrc_masken[JRC_EXPORT_VARIANTE], aoi,
                                      threshold, len(ref_passes))
            raster = candidate.clip(aoi).unmask(NODATA, sameFootprint=False).toUint8()
            name = f"{prefix}_{p['day'].replace('-', '')}_{direction[0]}{orbit}_{p['orbit']}"
            task = ee.batch.Export.image.toDrive(
                image=raster, description=name, folder=DRIVE_FOLDER, fileNamePrefix=name,
                region=aoi, crs=CRS, crsTransform=GRID, maxPixels=500_000_000,
                fileFormat="GeoTIFF", formatOptions={"noData": NODATA, "cloudOptimized": True})
            task.start()
            log["aufgaben"].append(dict(name=name, id=task.id, typ="GeoTIFF", datum=p["day"]))
            save_log(log_path, log)
            features.append(row.set({"datei": name + ".tif", "jrc_variante": JRC_EXPORT_VARIANTE}))
            print("TIFF-Aufgabe gestartet:", p["day"], task.id)
    if not EXPORT_DRIVE:
        if not any(spur.get("diagnose") for spur in log["spurergebnisse"]):
            raise ValueError("Für den Diagnosetag gibt es keine Spur mit genügend Referenzüberflügen.")
        print(f"\nDiagnose abgeschlossen. Drive-Aufgaben: 0. Lokales Protokoll: {log_path.name}")
        return
    if not features:
        raise ValueError("Keine Spur mit genügend Referenzüberflügen; siehe Protokoll.")

    fields = ["zeit_utc", "pass", "rel_orbit", "abs_orbit", "pol", "n_ref_ueberfluege",
              "delta_mittel_db", "delta_sd_db", "delta_grenze_db", "wasser_grenze_db",
              "aoi_km2", "auswertbar_km2", "auswertbar_prozent", "kandidaten_km2", "status", "datei", "jrc_variante"]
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
