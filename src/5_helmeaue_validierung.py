# GEO402 – räumlicher Vergleich meiner Hochwasserkandidaten mit CEMS
#
# START IN VSC
# Im Terminal der aktivierten .venv einmal installieren:
# python -m pip install "numpy>=1.26,<3" "rasterio>=1.4,<2" "shapely>=2,<3" "pyproj>=3.6,<4" "pyshp>=2.3,<4"
# Danach: python 02_helmeaue_validierung.py
#
# VOR DEM START
# 1. Ich speichere dieses Skript im Ordner VSC_Skripte.
# 2. KANDIDAT_TIF: Pfad zur heruntergeladenen B-GeoTIFF vom 06.01.2024.
#    Bei None suche ich im Projekt nach genau einer passenden VV/A117/B-Datei.
# 3. AOI_DATEI: dieselbe Gebietsgrenze wie im Kandidatenskript prüfen.
# 4. EMS_ORDNER: die beiden entpackten ZIP-Ordner liegen unter Inputs/Validierung.
#    Die zusammengehörenden .shp/.shx/.dbf/.prj-Dateien bleiben zusammen.
#
# ZIEL UND GRENZEN
# Ich vergleiche meine B-Kandidaten vom 06.01.2024, 17:08:38 UTC, mit:
#   MONIT03 v2: 07.01.2024 – Hauptreferenz, etwa 12 Stunden später;
#   MONIT01 v3: 05.01.2024 – zusätzlicher Vergleich, etwa 36 Stunden früher.
# Die exakten EMS-Aufnahmezeiten lese ich aus der jeweiligen source.dbf.
# Das ist eine Prüfung der Übereinstimmung mit zeitversetzten Referenzkarten.
# Abweichungen können Klassifikationsfehler UND tatsächliche Änderungen sein.
# Die Ergebnisse gelten nur für die gemeinsam auswertbare Fläche.
#
# METHODE
# - observedEventA / "Flooded area" ist die positive EMS-Referenz.
# - Ich verwende die passende Ereignis-Bildabdeckung aus imageFootprintA.
#   "Not Analysed" wird ausgeschlossen; Quellen-ID und Datum werden geprüft.
# - waterExtentA (einschließlich gewöhnlicher Gewässer), maximumWaterExtentA
#   (kumulatives Maximum) und waterDepthA sind keine Ersatz-Flutreferenzen.
# - B: 1 = Kandidat; 0 = ausgewertet ohne Kandidat; 255/NoData = unbekannt.
#   Geländeausschlüsse und JRC-Masken bleiben unbekannt, niemals Klasse 0.
# - EMS wird auf dem ORIGINALRASTER der B-Datei rasterisiert: Pixelmittelpunkt,
#   gleiche Projektion, Pixelgröße, Ausdehnung und Rasterlage. B bleibt unverändert.
# - Der Vergleich auf einem 10-m-Raster macht die 30-m-EMS-Quelldaten nicht genauer.
# - EMS-Flut außerhalb meiner gültigen B-Pixel wird zusätzlich ausgewiesen.
# - Eine Zusatzanalyse nutzt nur Orte, an denen beide EMS-Termine übereinstimmen.
#   Diese eingeschränkten Kennzahlen ersetzen nicht die beiden Hauptvergleiche.
#
# AUSGABEN: neuer Unterordner in Validierung_Ergebnisse, ausschließlich lokal.
# kennzahlen.csv: TP, FP, FN, TN, Precision, Recall, IoU, F1 und Flächen.
# *_vergleich.tif: 0 TN, 1 TP, 2 FP, 3 FN; 255 nicht bewertet.
# *_abdeckung.tif: 1 beide gültig, 2 nur EMS gültig, 3 nur B gültig,
#                  4 beide ungültig; 255 außerhalb des Untersuchungsgebiets.
# *_ems_referenz.tif: 0 keine kartierte Überflutung, 1 Überflutung, 255 unbekannt.
# EMS_zeitvergleich.tif: 0 beide trocken, 1 beide überflutet,
#                       2 nur 05.01. überflutet, 3 nur 07.01. überflutet.
# protokoll.json und ergebnis.txt: Eingaben, Prüfschritte, Kennzahlen und Legenden.
# Es werden keine GEE-Aufgaben gestartet und keine Dateien in Drive geschrieben.
#
# Quellen / Datendokumentation:
# https://mapping.emergency.copernicus.eu/activations/EMSR712/download
# https://storymaps.arcgis.com/stories/d0ff63b9ec6f40b4b0cab4226ccae941
# https://rasterio.readthedocs.io/en/stable/topics/features.html
# https://rasterio.readthedocs.io/en/stable/topics/masks.html

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import re
import sys
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path


# Meine projektspezifischen Einstellungen
PROJEKT = Path(__file__).resolve().parent
KANDIDAT_TIF = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Output\22.11.26_fin\Helme_VV_20261122T223336831918Z_20240106_A117_51989_B.tif")
AOI_DATEI = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Inputs\Untersuchungsgebiet\untersuchungsgebiet_GEE.geojson")
EMS_ORDNER = {
    "MONIT03_v2": PROJEKT / "Inputs/Validierung/EMSR712_AOI10_DEL_MONIT03_v2",
    "MONIT01_v3": PROJEKT / "Inputs/Validierung/EMSR712_AOI10_DEL_MONIT01_v3",
}
AUSGABE_ORDNER = PROJEKT / "Validierung_Ergebnisse"
KANDIDAT_ZEIT_UTC = "2024-01-06T17:08:38+00:00"
ERWARTETE_EMS_TAGE = {"MONIT03_v2": "2024-01-07", "MONIT01_v3": "2024-01-05"}
NODATA = 255


# Rasterio bringt bei einer pip-Installation eine passende PROJ-Datenbank mit.
# Diese Auswahl gilt nur für diesen Python-Prozess und umgeht beispielsweise
# eine fremde PostgreSQL/POSTGIS-PROJ-Datenbank aus Windows-Umgebungsvariablen.
def proj_fuer_diesen_prozess():
    spec = importlib.util.find_spec("rasterio")
    if spec and spec.origin:
        root = Path(spec.origin).parent
        for variable, directory, check in [
            ("PROJ_DATA", root / "proj_data", "proj.db"),
            ("PROJ_LIB", root / "proj_data", "proj.db"),
            ("GDAL_DATA", root / "gdal_data", "gdalvrt.xsd"),
        ]:
            if (directory / check).is_file():
                os.environ[variable] = str(directory)


proj_fuer_diesen_prozess()
try:
    import numpy as np
    import pyproj
    import rasterio
    import shapefile
    import shapely
    from rasterio.features import rasterize
    from shapely.geometry import GeometryCollection, box, mapping, shape
    from shapely.ops import unary_union
except ImportError as exc:
    raise SystemExit("Fehlendes Paket. Installationszeile im Skriptkopf ausführen.\n" + str(exc))

pyproj_data = Path(pyproj.__file__).parent / "proj_dir/share/proj"
if (pyproj_data / "proj.db").is_file():
    pyproj.datadir.set_data_dir(str(pyproj_data))


def clean_polygon(geom):
    """Ungültige Polygone reparieren; keine Linien als Flächen übernehmen."""
    if geom.is_empty:
        return geom
    if not geom.is_valid:
        geom = shapely.make_valid(geom)
    if geom.geom_type in ("Polygon", "MultiPolygon"):
        return geom
    if geom.geom_type != "GeometryCollection":
        return GeometryCollection()
    return unary_union([clean_polygon(g) for g in geom.geoms
                        if g.geom_type in ("Polygon", "MultiPolygon", "GeometryCollection")])


def union_geoms(items):
    items = [g for g in items if not g.is_empty]
    return clean_polygon(unary_union(items)) if items else GeometryCollection()


def find_layer(folder, token):
    if not folder.is_dir():
        raise FileNotFoundError(f"EMS-Ordner fehlt: {folder}")
    suffix = ".dbf" if token == "source" else ".shp"
    hits = sorted(p for p in folder.rglob("*") if p.is_file()
                  and p.suffix.lower() == suffix and f"_{token.lower()}_" in p.name.lower())
    if len(hits) != 1:
        raise ValueError(f"Erwartet: genau eine {token}{suffix} in {folder}; gefunden: {hits}")
    return hits[0]


def read_dbf(path, with_shapes=False):
    # Die EMS-Attribute sind in diesen Produkten ASCII-kompatibel; ein Fallback
    # berücksichtigt auch ältere Shapefiles mit Windows-Zeichencodierung.
    for encoding in ("utf-8", "cp1252"):
        try:
            kwargs = {"encoding": encoding}
            reader = (shapefile.Reader(str(path), **kwargs) if with_shapes
                      else shapefile.Reader(dbf=str(path), **kwargs))
            with reader:
                rows = [r.as_dict() for r in reader.records()]
                geoms = [shape(s.__geo_interface__) for s in reader.shapes()] if with_shapes else []
            return rows, geoms
        except UnicodeDecodeError:
            if encoding == "cp1252":
                raise


def read_vector(path, target_crs):
    if path.suffix.lower() == ".shp":
        prj = path.with_suffix(".prj")
        if not prj.is_file():
            raise ValueError(f"Projektionsdatei fehlt: {prj}")
        source_crs = pyproj.CRS.from_wkt(prj.read_text(encoding="utf-8-sig"))
        rows, geoms = read_dbf(path, with_shapes=True)
    else:
        data = json.loads(path.read_text(encoding="utf-8-sig"))
        source_crs = pyproj.CRS.from_user_input(
            data.get("crs", {}).get("properties", {}).get("name", "EPSG:4326"))
        features = (data["features"] if data["type"] == "FeatureCollection"
                    else [data] if data["type"] == "Feature"
                    else [{"geometry": data, "properties": {}}])
        if any(not f.get("geometry") for f in features):
            raise ValueError(f"Leere Geometrie in {path}")
        rows = [f.get("properties") or {} for f in features]
        geoms = [shape(f["geometry"]) for f in features]
    transformer = pyproj.Transformer.from_crs(source_crs, target_crs, always_xy=True)
    def coordinates_xy(coordinates):
        x, y = transformer.transform(coordinates[:, 0], coordinates[:, 1])
        return np.column_stack((x, y))
    projected = [clean_polygon(shapely.transform(g, coordinates_xy)) for g in geoms]
    if any(g.is_empty for g in projected):
        raise ValueError(f"Leere/nicht polygonale Geometrie in {path}")
    return list(zip(rows, projected))


def id_string(value):
    return str(value).strip().removesuffix(".0")


def norm(value):
    return str(value).strip().lower()


def burn(geom, profile):
    if geom.is_empty:
        return np.zeros((profile["height"], profile["width"]), dtype=bool)
    return rasterize([(mapping(geom), 1)], out_shape=(profile["height"], profile["width"]),
                     transform=profile["transform"], all_touched=False,
                     fill=0, dtype="uint8").astype(bool)


def load_reference(folder, label, target_crs, aoi, profile):
    files = {name: find_layer(folder, name) for name in
             ("source", "areaOfInterestA", "imageFootprintA", "observedEventA")}
    sources, _ = read_dbf(files["source"])
    observed = read_vector(files["observedEventA"], target_crs)
    notations = sorted({norm(p.get("notation")) for p, _ in observed})
    if not observed or notations != ["flooded area"]:
        raise ValueError(f"{label}: Unerwartete Ereignisklassen {notations}; Auswahl fachlich prüfen.")
    if any("flood" not in norm(p.get("event_type")) for p, _ in observed):
        raise ValueError(f"{label}: observedEventA enthält andere Ereignistypen.")
    source_ids = {id_string(p.get("dmg_src_id")) for p, _ in observed}
    selected_sources = [s for s in sources if id_string(s.get("src_id")) in source_ids]
    if {id_string(s.get("src_id")) for s in selected_sources} != source_ids:
        raise ValueError(f"{label}: Nicht alle Ereignisquellen sind in source.dbf beschrieben.")
    times = []
    for source in selected_sources:
        if norm(source.get("eventphase")) != "post-event":
            raise ValueError(f"{label}: Die ausgewählte Bildquelle ist keine Ereignisaufnahme.")
        date = datetime.strptime(str(source["src_date"]), "%d/%m/%Y").date()
        if date.isoformat() != ERWARTETE_EMS_TAGE[label]:
            raise ValueError(f"{label}: Unerwartetes EMS-Datum {date}; Produktversion prüfen.")
        time = str(source["source_tm"]).strip().removeprefix("T").removesuffix("Z")
        times.append(datetime.fromisoformat(f"{date.isoformat()}T{time}+00:00"))
    if len(set(times)) != 1:
        raise ValueError(f"{label}: Mehrere Aufnahmezeiten; keine eindeutige Tagesreferenz.")
    footprints = read_vector(files["imageFootprintA"], target_crs)
    selected = [(p, g) for p, g in footprints if id_string(p.get("or_src_id")) in source_ids]
    image_geoms, exclusions = [], []
    for props, geom in selected:
        kind = norm(props.get("obj_type"))
        if kind == "image footprint":
            image_geoms.append(geom)
        elif kind.startswith("not analysed") or kind.startswith("not analyzed"):
            exclusions.append(geom)
        else:
            raise ValueError(f"{label}: Unbekannte Abdeckungsklasse {props.get('obj_type')!r}.")
    if not image_geoms:
        raise ValueError(f"{label}: Keine zur Ereignisquelle passende Bildabdeckung gefunden.")
    ems_aoi = union_geoms([g for _, g in read_vector(files["areaOfInterestA"], target_crs)])
    domain = clean_polygon(aoi.intersection(ems_aoi).intersection(union_geoms(image_geoms))
                           .difference(union_geoms(exclusions)))
    if domain.is_empty:
        raise ValueError(f"{label}: Keine gemeinsame räumliche Abdeckung; CRS/AOI prüfen.")
    flood = union_geoms([g for _, g in observed])
    valid = burn(domain, profile)
    positive = burn(flood, profile) & valid
    info = {
        "produkt": label, "dateien": {k: str(v) for k, v in files.items()},
        "ereignisquellen": selected_sources, "aufgenommen_utc": times[0].isoformat(),
        "zeitversatz_stunden_ems_minus_b":
            (times[0] - datetime.fromisoformat(KANDIDAT_ZEIT_UTC)).total_seconds() / 3600,
        "flooded_area_objekte": len(observed), "ausschlussgeometrien": len(exclusions),
        "gesamtes_ems_produkt_flooded_area_km2": flood.area / 1e6,
        "ems_flooded_area_innerhalb_aoi_km2": flood.intersection(aoi).area / 1e6,
        "ems_analysierter_bereich_innerhalb_aoi_vektor_km2": domain.area / 1e6,
        "hinweis_ems_null": "0 = innerhalb analysierter Abdeckung keine Überflutung kartiert; keine unabhängige Bodenbeobachtung.",
    }
    return {"positive": positive, "valid": valid, "info": info, "files": files}


def divide(a, b):
    return float(a / b) if b else None


def compare(prediction, reference, valid, pixel_km2):
    tp = int(np.count_nonzero(valid & prediction & reference))
    fp = int(np.count_nonzero(valid & prediction & ~reference))
    fn = int(np.count_nonzero(valid & ~prediction & reference))
    tn = int(np.count_nonzero(valid & ~prediction & ~reference))
    return {
        "TP_pixel": tp, "FP_pixel": fp, "FN_pixel": fn, "TN_pixel": tn,
        "gemeinsam_bewertet_km2": (tp + fp + fn + tn) * pixel_km2,
        "B_kandidaten_bewertet_km2": (tp + fp) * pixel_km2,
        "EMS_flut_bewertet_km2": (tp + fn) * pixel_km2,
        "TP_km2": tp * pixel_km2, "FP_km2": fp * pixel_km2, "FN_km2": fn * pixel_km2,
        "precision": divide(tp, tp + fp), "recall": divide(tp, tp + fn),
        "iou": divide(tp, tp + fp + fn), "f1": divide(2 * tp, 2 * tp + fp + fn),
    }


def coverage(aoi_mask, own_valid, pred, ref, pixel_km2):
    rv, rp = ref["valid"], ref["positive"]
    count = lambda m: int(np.count_nonzero(m))
    return {
        "aoi_raster_km2": count(aoi_mask) * pixel_km2,
        "B_gueltig_aoi_km2": count(aoi_mask & own_valid) * pixel_km2,
        "EMS_gueltig_aoi_km2": count(aoi_mask & rv) * pixel_km2,
        "EMS_flut_ohne_B_beurteilung_km2": count(aoi_mask & rv & rp & ~own_valid) * pixel_km2,
        "EMS_flut_mit_B_beurteilung_anteil": divide(count(rp & own_valid), count(rp)),
        "B_kandidaten_ohne_EMS_beurteilung_km2": count(aoi_mask & own_valid & pred & ~rv) * pixel_km2,
        "aoi_gemeinsam_bewertet_anteil": divide(count(aoi_mask & own_valid & rv), count(aoi_mask)),
    }


def write_tif(path, data, profile, description, colors, legend):
    p = {k: profile[k] for k in ("width", "height", "crs", "transform")}
    p.update(driver="GTiff", dtype="uint8", count=1, nodata=NODATA,
             compress="DEFLATE", tiled=True, blockxsize=256, blockysize=256,
             BIGTIFF="IF_SAFER")
    with rasterio.open(path, "w", **p) as dst:
        dst.write(data.astype("uint8"), 1)
        dst.set_band_description(1, description)
        dst.write_colormap(1, {**colors, NODATA: (0, 0, 0, 0)})
        dst.update_tags(legende=json.dumps(legend, ensure_ascii=False),
                        rasterisierung="Pixelmittelpunkt; all_touched=False")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def candidate_path(path):
    if path:
        return Path(path)
    hits = []
    for root, directories, files in os.walk(PROJEKT):
        directories[:] = [d for d in directories if not d.startswith(".")
                          and d not in {"venv", "__pycache__", "Validierung_Ergebnisse"}]
        for name in files:
            n = name.lower()
            if (n.endswith("_b.tif") and "20240106" in n and "_vv_" in n and "_a117_" in n):
                hits.append(Path(root) / name)
    if len(hits) != 1:
        choices = "\n".join(str(p) for p in hits[:20]) or "Keine passende Datei gefunden."
        raise ValueError("KANDIDAT_TIF oben im Skript auf die B-Datei vom 06.01.2024 setzen.\n"
                         f"Automatische Suche fand {len(hits)} Dateien:\n{choices}")
    return hits[0]


def score_text(value):
    return "nicht definiert" if value is None else f"{value:.3f}"


def main():
    parser = argparse.ArgumentParser(description="Helmeaue B-Kandidaten gegen EMSR712 validieren")
    parser.add_argument("--kandidaten", type=Path, default=KANDIDAT_TIF)
    parser.add_argument("--aoi", type=Path, default=AOI_DATEI)
    parser.add_argument("--ems03", type=Path, default=EMS_ORDNER["MONIT03_v2"])
    parser.add_argument("--ems01", type=Path, default=EMS_ORDNER["MONIT01_v3"])
    parser.add_argument("--ausgabe", type=Path, default=AUSGABE_ORDNER)
    args = parser.parse_args()
    candidate = candidate_path(args.kandidaten).resolve()
    dated_name = re.search(r"_(20\d{6})_[AD]\d+_\d+_B(?: \(\d+\))?\.tif$", candidate.name, re.I)
    if dated_name and dated_name.group(1) != "20240106":
        raise ValueError("Der Dateiname bezeichnet einen anderen Ereignistag. Für diesen Vergleich die B-Maske vom 06.01.2024 wählen.")
    for p in (candidate, args.aoi):
        if not p.is_file():
            raise FileNotFoundError(f"Eingabedatei fehlt: {p}")
    print(f"B-Kandidaten: {candidate}")
    with rasterio.open(candidate) as src:
        if src.count != 1:
            raise ValueError("Erwartet wird die einzelne B-Maske, nicht Häufigkeit oder Diagnostik.")
        if src.nodata in (0, 1):
            raise ValueError("0/1 ist als NoData eingetragen. Export prüfen: 0 und 1 müssen Klassen bleiben.")
        profile = src.profile.copy()
        crs = pyproj.CRS.from_user_input(src.crs) if src.crs else None
        if not crs or crs.to_epsg() != 25832:
            raise ValueError("Dieses Skript erwartet den unveränderten B-Export in EPSG:25832.")
        if abs(src.transform.b) > 1e-9 or abs(src.transform.d) > 1e-9:
            raise ValueError("Gedrehtes Raster: bitte den ursprünglichen nordorientierten B-Export verwenden.")
        values = src.read(1)
        own_valid = (src.read_masks(1) > 0) & np.isfinite(values) & (values != NODATA)
        if not np.all(np.isin(values[own_valid], [0, 1])):
            raise ValueError(f"Unerwartete Klassen: {np.unique(values[own_valid])[:20]}; B-Maske auswählen.")
        if not own_valid.any():
            raise ValueError("Die B-Datei enthält keine gültigen Pixel.")
        pixel_km2 = abs(src.transform.a * src.transform.e) / 1e6
        extent = box(*src.bounds)
    aoi = union_geoms([g for _, g in read_vector(args.aoi, crs)])
    if aoi.is_empty or aoi.area <= 0:
        raise ValueError("Das Untersuchungsgebiet hat keine gültige Fläche.")
    if aoi.intersection(extent).area / aoi.area < 0.999:
        raise ValueError("Die TIFF-Ausdehnung umfasst nicht das gesamte Untersuchungsgebiet. "
                         "Passende AOI wählen bzw. alle Exportkacheln zusammenfügen.")
    aoi_mask = burn(aoi, profile)
    own_valid &= aoi_mask
    prediction = values == 1
    if not np.any(own_valid):
        raise ValueError("Keine gültigen B-Pixel innerhalb der angegebenen AOI.")
    refs = {}
    for label, folder in (("MONIT03_v2", args.ems03), ("MONIT01_v3", args.ems01)):
        refs[label] = load_reference(folder, label, crs, aoi, profile)
        refs[label]["valid"] &= aoi_mask
        refs[label]["positive"] &= aoi_mask
        if not np.any(own_valid & refs[label]["valid"]):
            raise ValueError(f"{label}: Keine gemeinsam gültigen Pixel.")
    run = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    output = args.ausgabe / f"B_20240106_EMS_{run}"
    output.mkdir(parents=True, exist_ok=False)
    rows, report = [], [
        "HELMEAUE: ZEITVERSETZTER REFERENZVERGLEICH", "",
        f"B-Aufnahme: {KANDIDAT_ZEIT_UTC}",
        f"AOI-Geometrie: {aoi.area / 1e6:.3f} km²",
        f"B gültig in AOI: {np.count_nonzero(own_valid) * pixel_km2:.3f} km²", "",
        "Die folgenden Ergebnisse gelten nur auf der jeweils gemeinsam gültigen Fläche.",
        "EMS bildet keine fehlerfreie, zeitgleiche Bodenwahrheit ab.",
        "0 bei EMS bedeutet: innerhalb der analysierten Abdeckung keine Flut kartiert.", "",
    ]
    for label, ref in refs.items():
        valid = own_valid & ref["valid"]
        rp = ref["positive"]
        row = {"referenz": label, "auswertung": "hauptvergleich",
               "ems_aufnahme_utc": ref["info"]["aufgenommen_utc"],
               "zeitversatz_stunden": ref["info"]["zeitversatz_stunden_ems_minus_b"],
               **compare(prediction, rp, valid, pixel_km2),
               **coverage(aoi_mask, own_valid, prediction, ref, pixel_km2)}
        rows.append(row)
        result = np.full(values.shape, NODATA, dtype="uint8")
        result[valid] = 0
        result[valid & prediction & rp] = 1
        result[valid & prediction & ~rp] = 2
        result[valid & ~prediction & rp] = 3
        write_tif(output / f"{label}_vergleich.tif", result, profile, "Vergleich B mit EMS",
                  {0: (235, 235, 235, 255), 1: (0, 145, 90, 255),
                   2: (238, 130, 35, 255), 3: (35, 105, 210, 255)},
                  {0: "TN: beide ohne Flut", 1: "TP: beide Flut", 2: "FP: nur B Flut",
                   3: "FN: nur EMS Flut", 255: "nicht bewertet"})
        availability = np.full(values.shape, NODATA, dtype="uint8")
        availability[aoi_mask] = 4
        availability[valid] = 1
        availability[aoi_mask & ref["valid"] & ~own_valid] = 2
        availability[aoi_mask & own_valid & ~ref["valid"]] = 3
        write_tif(output / f"{label}_abdeckung.tif", availability, profile, "Bewertungsabdeckung",
                  {1: (70, 160, 95, 255), 2: (170, 80, 180, 255),
                   3: (245, 190, 45, 255), 4: (160, 160, 160, 255)},
                  {1: "B und EMS gültig", 2: "nur EMS gültig", 3: "nur B gültig",
                   4: "beide ungültig", 255: "außerhalb AOI"})
        reference_map = np.full(values.shape, NODATA, dtype="uint8")
        reference_map[ref["valid"]] = 0
        reference_map[rp] = 1
        write_tif(output / f"{label}_ems_referenz.tif", reference_map, profile, "EMS Flooded area",
                  {0: (240, 240, 240, 255), 1: (30, 130, 220, 255)},
                  {0: "keine Überflutung kartiert", 1: "Flooded area", 255: "nicht analysiert"})
        text = (f"{label}, EMS {row['ems_aufnahme_utc']}, Zeitversatz {row['zeitversatz_stunden']:+.2f} h\n"
                f"  Gemeinsam bewertet: {row['gemeinsam_bewertet_km2']:.3f} km²\n"
                f"  Precision {score_text(row['precision'])} | Recall {score_text(row['recall'])} | "
                f"IoU {score_text(row['iou'])} | F1 {score_text(row['f1'])}\n"
                f"  EMS-Flut ohne B-Beurteilung: {row['EMS_flut_ohne_B_beurteilung_km2']:.3f} km²")
        print(text)
        report.extend([text, ""])

    # Beide EMS-Termine bilden zusammen eine zeitliche Sensitivitätsprüfung.
    # Auch unveränderte Referenzklassen beweisen keinen konstanten Zustand dazwischen.
    earlier, later = refs["MONIT01_v3"], refs["MONIT03_v2"]
    common = earlier["valid"] & later["valid"]
    wet_early, wet_late = earlier["positive"], later["positive"]
    stable = common & (wet_early == wet_late)
    stable_valid = stable & own_valid
    temporal = np.full(values.shape, NODATA, dtype="uint8")
    temporal[common] = 0
    temporal[common & wet_early & wet_late] = 1
    temporal[common & wet_early & ~wet_late] = 2
    temporal[common & ~wet_early & wet_late] = 3
    write_tif(output / "EMS_zeitvergleich.tif", temporal, profile, "EMS 05.01. gegen 07.01.",
              {0: (235, 235, 235, 255), 1: (0, 110, 175, 255),
               2: (245, 155, 50, 255), 3: (135, 80, 190, 255)},
              {0: "beide ohne Flut", 1: "beide Flut", 2: "nur 05.01. Flut", 3: "nur 07.01. Flut"})
    stable_metrics = compare(prediction, wet_late, stable_valid, pixel_km2)
    rows.append({"referenz": "MONIT01_und_MONIT03", "auswertung": "ems_uebereinstimmende_teilflaeche",
                 **stable_metrics})
    temporal_info = {
        "ems_gemeinsam_analysiert_km2": int(np.count_nonzero(common)) * pixel_km2,
        "ems_abweichende_klassen_km2": int(np.count_nonzero(common & ~stable)) * pixel_km2,
        "ems_uebereinstimmende_klassen_km2": int(np.count_nonzero(stable)) * pixel_km2,
        "teilflaeche_mit_B_beurteilung_km2": int(np.count_nonzero(stable_valid)) * pixel_km2,
        "kennzahlen_teilflaeche": stable_metrics,
    }
    all_files = {candidate, args.aoi.resolve(), Path(__file__).resolve()}
    for ref in refs.values():
        for p in ref["files"].values():
            all_files.add(p.resolve())
            if p.suffix.lower() == ".shp":
                all_files.update(p.with_suffix(ext).resolve() for ext in (".dbf", ".shx", ".prj"))
    protocol = {
        "lauf_utc": run, "kandidaten_zeit_utc": KANDIDAT_ZEIT_UTC,
        "kandidat_tif": str(candidate), "aoi_datei": str(args.aoi.resolve()),
        "aoi_vektor_km2": aoi.area / 1e6, "crs": crs.to_string(),
        "rastertransform": list(profile["transform"]),
        "rasterbreite": profile["width"], "rasterhoehe": profile["height"],
        "pixel_flaeche_km2": pixel_km2, "rasterisierung": "Pixelmittelpunkt; all_touched=False",
        "referenzen": {k: r["info"] for k, r in refs.items()}, "kennzahlen": rows,
        "zeitliche_sensitivitaet": temporal_info,
        "software": {p: version(p) for p in ("numpy", "rasterio", "shapely", "pyproj", "pyshp")},
        "python": sys.version, "dateien_sha256": {str(p): sha256(p) for p in sorted(all_files)},
        "interpretation": [
            "Zeitversetzter Referenzvergleich, keine zeitgleiche absolute Genauigkeitsmessung.",
            "EMS und B nutzen verschiedene Radaraufnahmen; gemeinsame Fehlerarten sind dennoch möglich.",
            "Keine Aussagen zur Wassertiefe oder zu Schäden; keine Validierung der anderen drei B-Termine.",
            "Flächen sind projizierte Raster-/Vektorflächen in EPSG:25832, keine geodätische pixelArea-Summe.",
            "Keine Konfidenzintervalle: benachbarte Rasterpixel sind räumlich abhängig.",
        ],
    }
    (output / "protokoll.json").write_text(json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8")
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (output / "kennzahlen.csv").open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter=";")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.6f}".replace(".", ",") if isinstance(v, float) else v)
                             for k, v in row.items()})
    report.extend([
        "ZUSATZ: ZEITLICHE SENSITIVITÄT",
        f"EMS-Klassen unterscheiden sich auf {temporal_info['ems_abweichende_klassen_km2']:.3f} km².",
        "Die dritte CSV-Zeile gilt ausschließlich für die in EMS übereinstimmende Teilfläche.", "",
        "KENNZAHLEN (0 bis 1; höher bedeutet mehr Übereinstimmung)",
        "Precision = TP/(TP+FP): Anteil der B-Kandidaten mit positiver EMS-Referenz.",
        "Recall = TP/(TP+FN): Anteil der EMS-Flut, den B im gemeinsamen Bereich erkennt.",
        "IoU = TP/(TP+FP+FN): Schnittfläche geteilt durch Vereinigungsfläche.",
        "F1 = 2TP/(2TP+FP+FN). Ein leerer Nenner ergibt 'nicht definiert'.", "",
        "QGIS: *_vergleich.tif als Paletten-/Eindeutige-Werte-Raster anzeigen.",
        "0 grau = beide ohne Flut; 1 grün = TP; 2 orange = nur B / FP; 3 blau = nur EMS / FN.",
        "255 bleibt NoData. FP/FN sind hier Bezeichnungen relativ zur zeitversetzten EMS-Karte.",
        "Abdeckung: 1 grün beide gültig; 2 violett nur EMS; 3 gelb nur B; 4 grau beide ungültig.",
        "EMS-Zeitvergleich: 0 beide ohne Flut; 1 beide Flut; 2 nur 05.01.; 3 nur 07.01.", "",
        "EMPFOHLENE AUSWERTUNG",
        "Hauptvergleich MONIT03: IoU, F1, Precision, Recall UND bewertete Fläche nennen.",
        "EMS-Flut ohne B-Beurteilung separat nennen, da Maskierungen die Kennzahlen beeinflussen.",
        "MONIT01 und EMS-Zeitvergleich zeigen die Empfindlichkeit gegenüber dem Referenztermin.",
        "Referenzdaten zur Prüfung nutzen; bei nachträglicher Optimierung ist derselbe Vergleich keine unabhängige Endvalidierung.",
    ])
    (output / "ergebnis.txt").write_text("\n".join(report), encoding="utf-8")
    print(f"\nFertig. Lokale Ergebnisse: {output.resolve()}")
    print("Es wurden keine GEE-/Drive-Aufgaben gestartet.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError, rasterio.errors.RasterioError, shapefile.ShapefileException) as error:
        raise SystemExit(f"\nValidierung abgebrochen: {error}")
