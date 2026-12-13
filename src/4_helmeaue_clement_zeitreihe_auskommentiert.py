# -*- coding: utf-8 -*-
# GEO402 | Hochwasserkandidaten in der Helmeaue | Winter 2023/2024
#
# ZIEL UND AUFBAU
# Für meine Untersuchung vergleiche ich einzelne Sentinel-1-Ereignisaufnahmen
# mit einem gemeinsamen Vorzustand. Die Veränderungsanalyse orientiert sich
# am CDAT-Ansatz von Clement et al. (2018). Die Umsetzung ist eine Anpassung
# für die Helmeaue und keine unveränderte Übernahme des Originalverfahrens.
# Python steuert den Ablauf über die Earth-Engine-API; die Rasterberechnungen
# und GeoTIFF-Exporte werden in Google Earth Engine ausgeführt.
#
# VERARBEITUNG
# 1. Überflüge nach Zeitraum und Satellitenspur auswählen; Teilbilder desselben
#    Überflugs zu einem Mosaik zusammenführen.
# 2. Je Spur einen zeitlichen Referenzmedian bilden. Anschließend Referenz und
#    Ereignisbilder jeweils mit einem räumlichen 5×5-Medianfilter glätten.
# 3. Je Ereignistermin die Differenz Ereignis minus Referenz in dB berechnen.
#    Die Geländemaske lässt Hangneigung <= 3° ODER HAND <= 20 m zu.
# 4. Zwei Bedingungen verknüpfen: deutliche Abnahme der Rückstreuung UND eine
#    niedrige Rückstreuung am Ereignistag. Die Änderungsschwelle wird je Termin,
#    die absolute Wasserschwelle gemeinsam je Spur und Polarisation bestimmt.
# 5. Für die Hauptvariante B historisch kartiertes Dauerwasser ausschließen.
#    Zusätzlich bleiben die Ergebnisse ohne JRC-Ausschluss zum Vergleich erhalten.
# 6. Flächen je Termin, Beobachtungshäufigkeiten und Diagnostik ausgeben.
#
# ANPASSUNGEN UND GRENZEN
# Ich verwende SRTM/MERIT als Geländedaten, ein gemeinsames 10-m-Auswerteraster,
# mindestens drei Referenzüberflüge je Pixel und Otsu auf zusammengefassten
# Ereignishistogrammen für die absolute SAR-Wasserschwelle. Die Begrenzung der
# Änderungsschwelle auf höchstens 0 dB und der JRC-Ausschluss sind ebenfalls
# Festlegungen dieser Umsetzung. JRC Global Surface Water beschreibt hier
# den Wasserstatus von 2021; der Datensatz enthält keine Hochwassertiefen.
# Die Referenz ist ein Vorzustand und nicht automatisch ein belegter Trockenstand.
# Die Ausgaben sind unvalidierte Hochwasserkandidaten. Die Häufigkeit zählt
# Erkennungen bei Überflügen und beschreibt keine durchgehende Überflutungsdauer.
# Wassertiefe, Bevölkerungsexposition und Schäden sind nachfolgende Analysen.
# Der Rasterabstand von 10 m ist nicht mit der tatsächlichen Detailerkennbarkeit
# gleichzusetzen; diese hängt auch von Eingangsdaten und räumlicher Glättung ab.
#
# ERGEBNISDATEIEN
# Lokal: zeitreihe.csv mit Flächen/Schwellen und protokoll.json mit Datenquellen,
# Parametern, Szenen und Exportaufgaben, jeweils unter Helme_Ergebnisse/<Laufkennung>.
# Bei vier Ereignisüberflügen einer Spur und den unten aktiven Exportschaltern:
#   4 × _B.tif             Hauptkarten mit JRC-Dauerwasserausschluss.
#   4 × _ohneJRC.tif       Vergleichskarten mit denselben Radarschwellen.
#   1 × _B_haeufigkeit.tif Vier Bänder zur Beobachtungs- und Trefferhäufigkeit.
#   1 × _diagnostik.tif    Referenz, Ereignis und Differenz am DIAGNOSE_TAG.
# Einzelmasken: 1 = Kandidat, 0 = ausgewertet ohne Treffer, 255 = NoData.
# Häufigkeit und Diagnostik: Float32, NoData = -9999; Bandinhalte sind bei den
# jeweiligen Funktionen erläutert. Die Exporte nach Google Drive laufen asynchron.
# Die Modi --inventar und --diagnose starten keine Drive-Exporte; --diagnose
# wertet nur DIAGNOSE_TAG aus, nutzt aber alle Ereignisse für die Wasserschwelle.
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

# Untersuchungsgebiet, Zeitfenster und Satellitenspur.
# Die Gebietsgrenze liegt als Polygon-GeoJSON in EPSG:4326 vor.
# Zeitangaben beziehen sich auf UTC; das Enddatum ist jeweils ausgeschlossen.
EE_PROJECT = "geo402-helmeaue"
AOI_GEOJSON = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Inputs\Untersuchungsgebiet\untersuchungsgebiet_GEE.geojson")
REF_START, REF_END = "2023-10-01", "2023-12-16"
EVENT_START, EVENT_END = "2023-12-20", "2024-02-01"
REF_DATES = None  # Alle passenden Voraufnahmen im Referenzfenster werden verwendet.
TRACKS = [("ASCENDING", 117)]
POL = "VV"
# Exportsteuerung: B ist die Hauptvariante; die weiteren Ausgaben ergänzen sie.
EXPORT_DRIVE = True
EXPORT_OHNE_JRC = True
EXPORT_HAEUFIGKEIT = True
DIAGNOSE_TAG = "2024-01-06"  # Datum der Einzeltermin-Diagnose und des Diagnostik-TIFFs.
DRIVE_FOLDER = "GEO402_Helmeaue"
OUTPUT_ROOT = Path(__file__).resolve().parent / "Helme_Ergebnisse"

MIN_REF = 3  # Mindestzahl gültiger Referenzbeobachtungen je Pixel.
FC = 1.5  # Faktor der Standardabweichung für die Änderungsschwelle.
WATER_DB = None  # None aktiviert Otsu; ein Zahlenwert wäre eine feste dB-Schwelle.
SLOPE_MAX, HAND_MAX = 3.0, 20.0  # Hangneigung in Grad und HAND in Metern.
GSW_YEAR = 2021
# Die Raster werden direkt aus dem Earth-Engine-Datenkatalog geladen.
S1 = "COPERNICUS/S1_GRD"
DEM = "USGS/SRTMGL1_003"
HAND = "MERIT/Hydro/v1_0_1"
GSW = "JRC/GSW1_4/YearlyHistory"
CRS = "EPSG:25832"
# Einheitliches UTM-Gitter mit 10 m Zellabstand und festem Ursprung.
GRID = [10, 0, 0, 0, -10, 0]
# Die Histogramme werden auf einem gröberen 50-m-Gitter gebildet; Karten und
# Flächen auf dem 10-m-Gitter. Die 280 Histogrammklassen sind jeweils 0,25 dB breit.
HIST_GRID = [50, 0, 0, 0, -50, 0]
HIST_MIN, HIST_MAX, BINS = -60, 10, 280
NODATA = 255
FLOAT_NODATA = -9999
TASKS_URL = "https://code.earthengine.google.com/tasks"


def check_settings(diagnose):
    # Formale Prüfungen fangen ungültige Einstellungen vor der Cloud-Abfrage ab.
    # Sie ersetzen keine fachliche Bewertung der Zeiträume oder Schwellenwerte.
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
    # Die lokale Gebietsgrenze wird eingelesen und auf Geometrietyp sowie
    # Koordinatenbereich geprüft. Der Hash dokumentiert den verwendeten Dateistand.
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
    # Ich frage zunächst nur Szenenmetadaten ab und gruppiere nach Überflug.
    # Teilbilder desselben absoluten S1A-Orbits zählen dadurch im zeitlichen
    # Median und in der späteren Häufigkeitsauswertung nicht mehrfach.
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
    # Angrenzende Teilbilder eines Überflugs werden zu einer Aufnahme verbunden.
    # Die ausgewählte Polarisation erhält den einheitlichen Bandnamen "sar".
    bands = [ee.Image(s["id"]).select(POL).rename("sar") for s in entry["scenes"]]
    return ee.ImageCollection.fromImages(bands).mosaic().setDefaultProjection(CRS, GRID)


def smooth(image):
    # Räumlicher Median: Ein Pixel erhält den Median seiner 5×5-Nachbarschaft.
    # Das reduziert Speckle, kann aber auch schmale Wasserflächen glätten.
    # Die ursprüngliche Maske verhindert, dass unbeobachtete Mittelpixel allein
    # durch gültige Nachbarn zu gültigen Beobachtungen werden.
    image = image.setDefaultProjection(CRS, GRID)
    return (image.focalMedian(radius=2, kernelType="square", units="pixels")
            .updateMask(image.mask()).reproject(crs=CRS, crsTransform=GRID))


def make_reference(passes):
    stack = ee.ImageCollection.fromImages([mosaic_of_pass(p) for p in passes])
    # Zeitlicher Median: An derselben Position werden die Werte verschiedener
    # Voraufnahmen zusammengefasst. Erst danach folgt die räumliche Glättung.
    # Pixel mit weniger als MIN_REF Beobachtungen bleiben ausgeschlossen.
    median = stack.median()
    ausreichend = median.updateMask(stack.count().gte(MIN_REF))
    reference = smooth(ausreichend).rename("ref")
    return median, ausreichend, reference


def otsu_db(counts):
    """Grenze zwischen Histogrammklassen mit maximaler Zwischenklassenvarianz."""
    # Otsu sucht die Histogrammtrennung, bei der sich die beiden Wertgruppen
    # möglichst deutlich unterscheiden. Hier dient sie als absolute Wasserschwelle.
    # Die Gruppen entsprechen nicht zwangsläufig vollständig Wasser und Land.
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
    edge = ties[len(ties) // 2]  # Mittlere Klassengrenze bei mehreren gleich guten Trennungen.
    return HIST_MIN + edge * (HIST_MAX - HIST_MIN) / len(counts)


def water_threshold(events, terrain, aoi):
    if WATER_DB is not None:
        return float(WATER_DB), None
    # Ich bestimme eine gemeinsame absolute Schwelle aus den addierten Histogrammen
    # aller Ereignisaufnahmen einer Spur/Polarisation. Dieses gepoolte Otsu ist
    # eine Anpassung der Umsetzung und keine unveränderte Clement-Vorgabe.
    # Der Geländefilter gilt bereits, der JRC-Ausschluss dagegen noch nicht:
    # Dauerwasser trägt damit zur Verteilung niedriger Rückstreuwerte bei.
    # Ein anderes Ereignisfenster kann auch die gemeinsame Schwelle verändern.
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
    # Flächen- und Differenzstatistiken verwenden dieselbe Gebietsgrenze und
    # dieselbe Rasterausrichtung wie die exportierten Karten.
    return dict(geometry=aoi, crs=CRS, crsTransform=GRID, maxPixels=500_000_000, tileScale=4)


def save_log(path, data):
    # Der neue Protokollstand ersetzt die bisherige Datei erst nach dem Schreiben.
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    tmp.replace(path)

def analysis_masks():
    # Die Hangneigung wird aus SRTM abgeleitet, HAND aus MERIT Hydro geladen.
    # HAND (Height Above Nearest Drainage) beschreibt die relative Höhe über
    # dem zugeordneten Entwässerungsniveau und ist keine Hochwassertiefe.
    slope = ee.Terrain.slope(ee.Image(DEM).select("elevation"))
    hand = ee.Image(HAND).select("hnd")
    # Bei gültigen Geländedaten genügt EINE Bedingung: flach ODER niedriger HAND.
    # Ausgeschlossen sind somit Bereiche, in denen beide Grenzwerte überschritten
    # werden. Fehlende Geländedaten bleiben maskiert.
    terrain = slope.lte(SLOPE_MAX).Or(hand.lte(HAND_MAX))
    annual = ee.ImageCollection(GSW).filter(ee.Filter.eq("year", GSW_YEAR))
    water_class = ee.Image(annual.first()).select("waterClass")
    # Variante B: Nur JRC-Klasse 3 (Dauerwasser im gewählten Jahr) wird ausgeschlossen.
    # Klasse 0 oder ein fehlender JRC-Wert belegen weder Land noch Dauerwasser;
    # solche Pixel bleiben für die SAR-Auswertung zugelassen. unmask(0) ergänzt
    # nur dieses Hilfskriterium, nicht fehlende Radar- oder Geländebeobachtungen.
    permanent_water = water_class.eq(3).unmask(0, sameFootprint=False)
    return terrain, permanent_water.Not()


def classify(entry, event, reference, terrain, eligible, aoi, water_db, n_ref):
    # 1. Rückstreuungsänderung je Ereignistermin gegenüber derselben Referenz.
    # Sentinel-1 GRD in GEE liegt bereits in dB (Dezibel) vor; keine weitere
    # Logarithmierung. Negative Differenzen bedeuten abnehmende Rückstreuung.
    common = event.subtract(reference)
    delta = common.updateMask(terrain).rename("d")
    reducer = ee.Reducer.mean().combine(reducer2=ee.Reducer.stdDev(), sharedInputs=True)
    # 2. Adaptive Änderungsschwelle aus den gültigen Differenzpixeln nach Gelände-
    # filter, noch vor JRC: Mittelwert minus FC × Standardabweichung, maximal 0 dB.
    stats = delta.reduceRegion(reducer=reducer, **grid_region(aoi))
    mean = ee.Number(ee.Algorithms.If(stats.get("d_mean"), stats.get("d_mean"), 0))
    sd = ee.Number(ee.Algorithms.If(stats.get("d_stdDev"), stats.get("d_stdDev"), 0))
    cut = mean.subtract(sd.multiply(FC)).min(0)
    # 3. Beide SAR-Bedingungen müssen erfüllt sein: starke Abnahme UND niedriger
    # Ereigniswert. Ohne Streuung der Differenz ist hier keine Auswertung definiert.
    raw = (delta.lt(cut).And(event.lt(water_db))
           .updateMask(ee.Image.constant(sd.gt(0))).rename("kandidat").toUint8())
    # 4. Die Hauptvariante B entfernt zusätzlich historisches Dauerwasser.
    # Ausgeschlossene Pixel werden NoData; sie sind keine bestätigten Nulltreffer.
    candidate = raw.updateMask(eligible)
    # 5. Pixel-Flächen in km² summieren: Gesamtgebiet, auswertbare Bereiche und
    # Kandidaten getrennt. So bleibt der Verlust durch Masken nachvollziehbar.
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
    # Das Diagnostikbild enthält drei kontinuierliche Bänder in dB vor Gelände-
    # und JRC-Ausschluss. Es erklärt die Rückstreuung hinter der Klassifikation.
    diagnostic = reference.rename("referenz_dB").addBands(
        event.rename("ereignis_dB")
    ).addBands(common.rename("differenz_dB"))
    return candidate, raw, diagnostic, result


def temporal_summary(images):
    # Vier Bänder fassen die B-Karten einer Spur zusammen:
    # n_beobachtet = Anzahl gültiger Klassifikationen (einschließlich Klasse 0),
    # n_kandidat = Anzahl der Treffer, anteil_kandidat = Treffer / Beobachtungen,
    # mindestens_einmal = mindestens ein Treffer im ausgewerteten Zeitraum.
    # Ohne gültige Beobachtung ist nur n_beobachtet=0 gültig, der Rest bleibt NoData.
    # Ein Anteil von 1 bedeutet Treffer bei jeder gültigen Beobachtung, nicht
    # durchgehende Überflutung zwischen den Aufnahmezeitpunkten.
    collection = ee.ImageCollection.fromImages(images)
    observed = collection.count().unmask(0, sameFootprint=False).rename("n_beobachtet")
    hits = collection.sum().updateMask(observed.gt(0)).rename("n_kandidat")
    frequency = hits.divide(observed.max(1)).rename("anteil_kandidat")
    union = hits.gt(0).rename("mindestens_einmal")
    return observed.addBands(hits).addBands(frequency).addBands(union).toFloat()


def save_csv(path, rows):
    # Eine Zeile je ausgewertetem Ereignistermin; Semikolon und UTF-8-BOM erleichtern
    # die Weiterverwendung der Kennzahlen in Tabellenprogrammen.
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
    # Der Export begrenzt das Raster auf die AOI und schreibt NoData ausdrücklich
    # in die GeoTIFF-Metadaten. Dadurch bleiben Nulltreffer von Ausschlüssen trennbar.
    raster = image.clip(aoi).unmask(nodata, sameFootprint=False)
    task = ee.batch.Export.image.toDrive(
        image=raster, description=name, folder=DRIVE_FOLDER, fileNamePrefix=name,
        region=aoi, crs=CRS, crsTransform=GRID, maxPixels=500_000_000,
        fileFormat="GeoTIFF", formatOptions={"noData": nodata, "cloudOptimized": True}
    )
    record = dict(name=name, id=None, status="wird_gestartet")
    # Der Aufgabenstand wird lokal protokolliert. task.start() startet die
    # Cloud-Aufgabe; die fertige GeoTIFF liegt erst nach deren Abschluss in Drive.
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
    # 1. Einstellungen und Gebiet einlesen, dann mit Earth Engine verbinden.
    check_settings(diagnose)
    geometries, aoi_hash = read_aoi()
    ee.Authenticate()
    ee.Initialize(project=EE_PROJECT)
    aoi = ee.FeatureCollection([
        ee.Feature(ee.Geometry(g, proj="EPSG:4326", geodesic=False)) for g in geometries
    ]).geometry(maxError=1)
    # 2. Sentinel-1A/IW-Szenen mit VV und VH auswählen. Analysiert wird nur POL;
    # die Verfügbarkeit beider Polarisationen erzeugt keine zusätzlichen Termine.
    # Die Spurauswahl erfolgt anschließend in inventory().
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
    # 3. Ein eigener Laufordner hält Parameter, Dateihashes, Szenen und Ergebnisse
    # zusammen. Die lokale CSV/JSON-Ausgabe ist unabhängig vom Drive-Export.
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
        # 4. Jede Flugrichtung/relative Spur wird separat ausgewertet, damit sich
        # Referenz und Ereignisse auf dieselbe Aufnahmegeometrie beziehen.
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
            # Ereignisse bleiben einzelne Aufnahmen; nur die Voraufnahmen werden
            # zum zeitlichen Referenzmedian zusammengefasst.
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
            # 5. Je Ereignis eine Kandidatenkarte und eine Tabellenzeile erzeugen.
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
                    # B ist stets die Hauptausgabe; Vergleich und Diagnostik
                    # ergänzen die Karten entsprechend den Einstellungen.
                    start_export(candidate, name + "_B", aoi, NODATA, log, log_path)
                    if EXPORT_OHNE_JRC:
                        start_export(raw, name + "_ohneJRC", aoi, NODATA, log, log_path)
                    if p["day"] == DIAGNOSE_TAG:
                        start_export(diagnostic.toFloat(), name + "_diagnostik", aoi,
                                     FLOAT_NODATA, log, log_path)
            outcome["ausgewertete_zeitpunkte"] = processed_dates
            # 6. Zusätzlich zu den Einzelkarten entsteht eine Zusammenfassung
            # der B-Erkennungen. Die einzelnen Beobachtungstermine bleiben erhalten.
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
    # Ohne Zusatzargument läuft die gesamte Ereignisauswertung. Die beiden
    # alternativen Modi dienen dem Szenenüberblick bzw. einer Einzeltermin-Diagnose.
    parser = argparse.ArgumentParser(description="GEO402 – Hochwasserkandidatenzeitreihe")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--inventar", action="store_true", help="Szenenliste und lokales Protokoll")
    modes.add_argument("--diagnose", action="store_true", help="Einzeltermin, lokale Ausgaben")
    args = parser.parse_args()
    try:
        main(inventory_only=args.inventar, diagnose=args.diagnose)
    except (ValueError, OSError, ee.EEException) as exc:
        raise SystemExit(f"Abbruch: {exc}") from exc
