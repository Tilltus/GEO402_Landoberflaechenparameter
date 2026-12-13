# GEO402 – Wassertiefen der Helmeaue mit FLEXTH ergänzen
# SPDX-License-Identifier: EUPL-1.2
# Projektadapter, erstellt am 29.11.2026. FLEXTH: Betterle & Salamon / EU.
#
# START
# Ich entpacke das gesamte Paket in VSC_Skripte. Die beiden Python-Dateien und
# der Ordner flexth_original bleiben zusammen. Anschließend in meiner .venv:
#   python -m pip install -r requirements_wassertiefe.txt
#   python 03_helmeaue_wassertiefe.py
#
# DIESE EINSTELLUNGEN PRÜFE ICH ZUERST
#   KANDIDAT_TIF       = Path(r"D:\...\..._20240106_A117_51989_B.tif")
#   HOEHENMODELL_TIF   = Path(r"D:\...\mein_DGM.tif")
#   HOEHENMODELL_TYP   = "DTM"       # echtes DGM oder "DSM_TEST" für GEE-Demo
#   HOEHENMODELL_INFO  = "Quelle, Jahr, ursprüngliche Auflösung"
#   VERTIKALBEZUG     = "z.B. DHHN2016 / NHN; aus den Metadaten übernehmen"
#   FLUT_VALIDIERUNG  = "Stand der eigenen Flächenvalidierung"
#
# WENN ICH NOCH KEIN DGM HABE
# Für einen technischen Test kann ich Copernicus GLO-30 aus GEE exportieren:
#   python -m pip install earthengine-api
#   python 03_helmeaue_wassertiefe.py --export-gee-testdem
# EE_PROJECT muss dafür meine registrierte Projekt-ID enthalten.
# Danach den fertigen Export aus Google Drive herunterladen und seinen Pfad
# in HOEHENMODELL_TIF eintragen; HOEHENMODELL_TYP bleibt "DSM_TEST".
# GLO-30 ist ein Oberflächenmodell: Gebäude und Vegetation sind enthalten.
# Ein 10-m-Export macht daraus kein 10-m-DGM. Für die Schadensanalyse benötige
# ich ein geeignetes, möglichst genaueres DGM und eine Prüfung der Tiefen.
#
# WAS DAS SKRIPT MACHT
# 1. B-Maske lesen: 1 Kandidat, 0 ohne Kandidat, 255/NoData unbekannt.
# 2. Höhenmodell auf dasselbe Raster bringen; fehlende Höhen bleiben unbekannt.
# 3. NoData separat an FLEXTH übergeben, damit unbekannte Ränder nicht als
#    trockene Ufer zur Wasserstandsschätzung verwendet werden.
# 4. Die veröffentlichte FLEXTH-Implementierung ausführen: Methode A = IDW.
#    Diese "Methode A" ist nicht die frühere A/B-Auswahl der JRC-Maskierung.
# 5. Wasserstand und Wassertiefe mit Statusinformationen als GeoTIFF ausgeben.
#
# METHODISCHE FESTLEGUNGEN DIESER BASISVARIANTE
# - Grundlage ist ein festgehaltener Originalcode-Stand vom 14.07.2025.
# - Der Rechenkern ist nur um eine Rückgabe vorhandener Diagnosearrays ergänzt.
#   Die Änderung ist vollständig in FLEXTH_Aenderungen.diff dokumentiert.
# - Keine topografische Flutausweitung: D_max = 0 km. Die unbekannten Bereiche
#   bleiben trotzdem als Ausschlussmaske für die Randpunktauswahl erhalten.
# - Das zusätzliche Auffüllen größerer Löcher ist deaktiviert (A_g = 0).
#   Das eingebaute zweimalige morphologische Closing bleibt aktiv und wird
#   als interne Bearbeitungsmaske exportiert. Es beeinflusst die Schätzung.
# - Die Haupt-Tiefenkarte enthält ausschließlich meine ursprünglichen B-Pixel=1.
# - FLEXTHs 10-cm-Zuschlag bleibt als dokumentierter Modellparameter aktiv.
#   Ersatzwerte und Tiefen mit Roh-Wasserstand <= Gelände werden gekennzeichnet.
# - Meine JRC-Dauerwasserflächen sind bereits NoData in B. Damit dienen ihre
#   Grenzen nicht als beobachtete Trockenränder. Es wird keine Fluss-/Seetiefe
#   bis zum Gewässergrund und kein Stauseevolumen bestimmt.
# - EMS waterDepthA geht nicht als Eingabe in die eigene Tiefenschätzung ein.
#   Ein späterer Vergleich damit ist ein zeitversetzter Modellvergleich.
#
# ERGEBNISSE
# wassertiefe_FLEXTH_m.tif: Schätzung inkl. dokumentierter Ersatz-/Mindestwerte.
# wassertiefe_randgestuetzt_m.tif: nur Status 1, ohne die markierten Ersatzfälle;
#   auch diese Auswahl ist noch keine validierte Wassertiefenkarte.
# wasserstand_vor_zuschlag_m.tif: Wasseroberfläche im Höhenbezug des DGM.
# tiefen_status.tif: 0 kein Kandidat; 1 randgestützt; 2 Ersatz aus Innenhöhen;
#   3 Mindestwert wegen nichtpositiver Rohtiefe; 4 Kombination aus 2 und 3;
#   5 Höhe fehlt; 6 keine endliche Modellschätzung; 255 keine B-Beobachtung.
# FLEXTH_interne_maske.tif: interne Kandidatenbearbeitung sichtbar machen.
# randpunkte_FLEXTH.tif: tatsächlich für die Interpolation verwendete Ränder.
# kennzahlen.csv, teilflaechen.csv, protokoll.json und ergebnis.txt.
# Unter arbeitsdaten/ und flexth_rohausgabe/ liegen nachvollziehbare Zwischenstände.
# Die Originalausgabe WD_*.tif enthält Zentimeter; meine Hauptausgaben enthalten Meter.
#
# Quellen:
# Betterle & Salamon (2024), https://doi.org/10.5194/nhess-24-2817-2024
# https://code.europa.eu/floods/floods-river/flexth
# https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_DEM_GLO30_2024_1

from __future__ import annotations

import argparse
import contextlib
import csv
import hashlib
import importlib.util
import json
import math
import os
import sys
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

PROJEKT = Path(__file__).resolve().parent
KANDIDAT_TIF = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Output\22.11.26_fin\Helme_VV_20261122T223336831918Z_20240106_A117_51989_B.tif")
HOEHENMODELL_TIF = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Inputs\Geländemodell\DGM_TH_ST_AOI_1m.tif") 
HOEHENMODELL_TYP = "DSM_TEST"  # "DTM" nur bei einem tatsächlichen Geländemodell.
HOEHENMODELL_INFO = "Quelle, Aufnahmejahr und ursprüngliche Auflösung noch einzutragen"
VERTIKALBEZUG = "noch zu dokumentieren"
FLUT_VALIDIERUNG = "noch nicht abschließend bewertet"
HOEHENFAKTOR_NACH_M = 1.0  # Bereits Meter: 1.0. Keine automatische Höhenbezugsänderung.
DEM_RESAMPLING = "bilinear"  # Alternativen: "average", "nearest"; fachlich begründen.
AUSGABE_ORDNER = PROJEKT / "Wassertiefe_Ergebnisse"

# FLEXTH-Parameter: explizite Festlegungen für diesen ersten Durchlauf.
METHOD = "method_A"
S_MAX = 0.1       # Gefälle dz/dx = 10 %, NICHT 0.1 Grad; etwa 5.71 Grad.
N_MAX = 200       # Höchstens 200 benachbarte geeignete Randpixel.
N_MIN = 10        # Darunter Ersatzschätzung anhand der Innenhöhen.
ALPHA = 1.0       # Inverse Distanzgewichtung 1/d**ALPHA.
INNER_QUANTILE = 0.98
WD_STAR_CM = 10.0  # Originalparameter; 0.10 m Zuschlag / Mindesttiefe.
GAPS_KM2 = 0.0     # Kein zusätzliches Auffüllen größerer Löcher.

# Nur für den optionalen, ausdrücklich gestarteten GEE-Export.
EE_PROJECT = "geo402-helmeaue"
GEE_DEM = "COPERNICUS/DEM/GLO30_2024_1"
DRIVE_FOLDER = "GEO402_Helmeaue"
GEE_EXPORT_NAME = "Helme_GLO30_DSM_TEST_10m_2024_1"
NODATA_FLOAT = -9999.0
NODATA_BYTE = 255


def configure_proj():
    """Die mit Rasterio ausgelieferte PROJ-Datenbank nur im Prozess verwenden."""
    spec = importlib.util.find_spec("rasterio")
    if spec and spec.origin:
        root = Path(spec.origin).parent
        for key, folder, check in (("PROJ_DATA", "proj_data", "proj.db"),
                                   ("PROJ_LIB", "proj_data", "proj.db"),
                                   ("GDAL_DATA", "gdal_data", "gdalvrt.xsd")):
            if (root / folder / check).is_file():
                os.environ[key] = str(root / folder)


configure_proj()
try:
    import numpy as np
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.vrt import WarpedVRT
except ImportError as exc:
    raise SystemExit("Pakete fehlen: python -m pip install -r requirements_wassertiefe.txt\n" + str(exc))


def digest(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as f:
        for part in iter(lambda: f.read(1024 * 1024), b""):
            result.update(part)
    return result.hexdigest()


def candidate_file(path):
    if path:
        return Path(path).resolve()
    found = []
    for root, folders, names in os.walk(PROJEKT):
        folders[:] = [n for n in folders if not n.startswith(".") and n not in
                      {"venv", "__pycache__", "Wassertiefe_Ergebnisse", "Validierung_Ergebnisse"}]
        for name in names:
            n = name.lower()
            if n.endswith("_b.tif") and "20240106" in n and "_vv_" in n and "_a117_" in n:
                found.append(Path(root) / name)
    if len(found) != 1:
        raise ValueError(f"KANDIDAT_TIF eintragen: {len(found)} passende Dateien automatisch gefunden.\n"
                         + "\n".join(str(p) for p in found[:10]))
    return found[0].resolve()


def read_candidates(path):
    with rasterio.open(path) as src:
        if src.count != 1 or src.crs is None or src.crs.to_epsg() != 25832:
            raise ValueError("Eine einzelne B-Maske in EPSG:25832 auswählen.")
        tr = src.transform
        if (tr.b != 0 or tr.d != 0 or tr.a <= 1 or tr.e >= 0
                or not math.isclose(tr.a, -tr.e, rel_tol=1e-6)):
            raise ValueError("FLEXTH benötigt quadratische, nordorientierte Meterpixel > 1 m; hier den 10-m-B-Export verwenden.")
        if src.nodata in (0, 1):
            raise ValueError("0 oder 1 ist fälschlich als NoData deklariert. B-Export prüfen.")
        data = src.read(1)
        valid = (src.read_masks(1) > 0) & np.isfinite(data) & (data != NODATA_BYTE)
        if not np.all(np.isin(data[valid], (0, 1))):
            raise ValueError("Die gültigen Klassen müssen 0/1 sein; keine Diagnostik- oder Häufigkeitsdatei verwenden.")
        flooded = valid & (data == 1)
        if not flooded.any():
            raise ValueError("Die Eingabemaske enthält keine gültigen Kandidaten.")
        return flooded, valid, src.profile.copy(), tuple(src.bounds)


def align_dem(path, profile, factor):
    """Das DGM am Originalraster der B-Maske ausrichten; keine Lücken auffüllen."""
    if factor <= 0 or not math.isfinite(factor):
        raise ValueError("HOEHENFAKTOR_NACH_M muss positiv und endlich sein.")
    if DEM_RESAMPLING not in {"bilinear", "average", "nearest"}:
        raise ValueError("DEM_RESAMPLING muss bilinear, average oder nearest sein.")
    with rasterio.open(path) as src:
        if src.crs is None or src.count != 1:
            raise ValueError("Das Höhenmodell muss ein Einzelband mit bekanntem CRS sein.")
        unit = (src.units[0] or "").strip().lower()
        if ("feet" in unit or unit in {"ft", "foot", "us_survey_foot"}) and factor == 1:
            raise ValueError("Die Höhen sind in Fuß. HOEHENFAKTOR_NACH_M korrekt einstellen.")
        info = {"pfad": str(path), "crs": str(src.crs), "quellpixelgroesse_in_crs_einheit": list(src.res),
                "quell_nodata": str(src.nodata), "bandeinheit": src.units[0],
                "band_scale": src.scales[0], "band_offset": src.offsets[0],
                "resampling": DEM_RESAMPLING, "hoehenfaktor_nach_m": factor}
        with WarpedVRT(src, crs=profile["crs"], transform=profile["transform"],
                       width=profile["width"], height=profile["height"], dtype="float32",
                       nodata=np.nan, resampling=getattr(Resampling, DEM_RESAMPLING)) as vrt:
            dem = vrt.read(1, masked=True).filled(np.nan).astype("float32")
        dem = (dem * src.scales[0] + src.offsets[0]) * factor
    if not np.isfinite(dem).any():
        raise ValueError("Höhenmodell und B-Maske überlappen nicht mit gültigen Höhen.")
    return dem.astype("float32"), info


def write_raster(path, array, profile, description, categorical=False, legend=None):
    options = {k: profile[k] for k in ("width", "height", "crs", "transform")}
    dtype, nodata = ("uint8", NODATA_BYTE) if categorical else ("float32", NODATA_FLOAT)
    data = array.astype(dtype) if categorical else np.where(np.isfinite(array), array, nodata).astype(dtype)
    with rasterio.open(path, "w", driver="GTiff", count=1, dtype=dtype, nodata=nodata,
                       compress="DEFLATE", tiled=True, blockxsize=256, blockysize=256,
                       BIGTIFF="IF_SAFER", **options) as dst:
        dst.write(data, 1)
        dst.set_band_description(1, description)
        dst.update_tags(einheit="Klasse" if categorical else "m",
                        legende=json.dumps(legend or {}, ensure_ascii=False))
        if categorical:
            colors = {0: (235,235,235,255), 1: (25,135,90,255), 2: (240,180,55,255),
                      3: (225,90,35,255), 4: (160,45,150,255), 5: (75,75,75,255),
                      6: (220,20,30,255), 255: (0,0,0,0)}
            dst.write_colormap(1, colors)


def write_csv(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter=";")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.6f}".replace(".", ",") if isinstance(v, float) else v
                             for k, v in row.items()})


def load_flexth():
    """Festgehaltenen Originalcode-Stand mit reiner Diagnoserückgabe laden."""
    meta = json.loads((PROJEKT / "FLEXTH_quelle.json").read_text(encoding="utf-8"))
    path = PROJEKT / "flexth_mit_diagnostik.py"
    original = PROJEKT / "flexth_original/FLEXTH.py"
    if digest(path) != meta["instrumented_sha256"] or digest(original) != meta["original_sha256"]:
        raise ValueError("Der FLEXTH-Quellcode wurde gegenüber dem dokumentierten Stand verändert. Änderung und Prüfsummen bewusst dokumentieren.")
    spec = importlib.util.spec_from_file_location("helmeaue_flexth", path)
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
    except ImportError as exc:
        raise ValueError("FLEXTH-Abhängigkeit fehlt. requirements_wassertiefe.txt installieren.\n" + str(exc))
    return module, meta


def model_parameters():
    if METHOD not in {"method_A", "method_B"}:
        raise ValueError("METHOD muss method_A oder method_B sein.")
    if N_MAX < 1 or N_MIN < 1 or not 0 <= INNER_QUANTILE <= 1 or S_MAX <= 0 or ALPHA < 0:
        raise ValueError("Ungültige FLEXTH-Parameter.")
    if not 0 <= WD_STAR_CM <= 100 or GAPS_KM2 < 0:
        raise ValueError("Ungültiger Tiefenzuschlag oder Lückenschlussparameter.")
    return {
        "param_WL_estimation_method": METHOD, "param_threshold_slope": S_MAX,
        "param_max_number_neighbors": N_MAX, "param_min_flood_border_size": N_MIN,
        "param_inverse_dist_exp": ALPHA, "param_inner_quantile": INNER_QUANTILE,
        "param_border_quantile": 0.5, "param_border_subsampling": 0,
        "param_WD_star": WD_STAR_CM, "param_size_gaps_close": GAPS_KM2,
        "param_max_propagation_distance": 0.0, "param_distance_range": 10.0,
        "param_spread_outside_exclusion_mask": False, "param_output_map": "WL_WD",
        "param_tiling": False,
    }


def interpret_result(result, flooded, valid, dem, profile):
    """Modellwerte auf ursprüngliche B-Pixel begrenzen und Ersatzfälle kennzeichnen."""
    labels = result["component_labels"]
    border = result["valid_border"] > 0
    label_count = len(result["component_stats"])
    border_counts = np.bincount(labels[border], minlength=label_count)
    fallback_per_label = border_counts < N_MIN
    fallback_per_label[0] = False
    fallback = fallback_per_label[labels]
    wl = result["initial_water_level_m"]
    raw_depth = wl - dem
    finite = flooded & np.isfinite(dem) & np.isfinite(wl) & np.isfinite(result["water_depth_cm"])
    minimum = finite & (raw_depth <= 0)
    status = np.full(flooded.shape, NODATA_BYTE, dtype="uint8")
    status[valid & ~flooded] = 0
    status[flooded] = 6
    status[finite] = 1
    status[finite & fallback] = 2
    status[minimum & ~fallback] = 3
    status[minimum & fallback] = 4
    status[flooded & ~np.isfinite(dem)] = 5
    depth = np.full(dem.shape, np.nan, dtype="float32")
    depth[finite] = result["water_depth_cm"][finite] / 100.0
    water_level = np.where(finite, wl, np.nan).astype("float32")
    strict = np.where(status == 1, depth, np.nan).astype("float32")
    internal = np.full(flooded.shape, NODATA_BYTE, dtype="uint8")
    internal[valid] = 0
    internal[flooded] = 1
    internal[valid & ~flooded & (result["internal_flood"] == 1)] = 2
    internal[~valid & (result["internal_flood"] == 1)] = 3
    internal[flooded & ~np.isfinite(dem)] = 4
    pixel_km2 = abs(profile["transform"].a * profile["transform"].e) / 1e6
    rows = []
    # Gruppierung über Labels; keine mehrfache vollständige Rasterabtastung.
    idx = np.flatnonzero(flooded)
    order = np.argsort(labels.ravel()[idx], kind="stable")
    idx = idx[order]
    ordered_labels = labels.ravel()[idx]
    starts = np.r_[0, np.flatnonzero(np.diff(ordered_labels)) + 1, len(idx)]
    for start, stop in zip(starts[:-1], starts[1:]):
        selected = idx[start:stop]
        lab = int(ordered_labels[start])
        vals = depth.ravel()[selected]
        vals = vals[np.isfinite(vals)]
        rows.append({"interne_teilflaeche": lab, "B_kandidaten_pixel": len(selected),
                     "B_kandidaten_km2": len(selected) * pixel_km2,
                     "geeignete_randpixel": int(border_counts[lab]) if lab else 0,
                     "innenhoehen_ersatz": bool(fallback_per_label[lab]) if lab else None,
                     "tiefen_pixel": int(vals.size),
                     "tiefe_median_m": float(np.median(vals)) if vals.size else None,
                     "tiefe_p95_m": float(np.quantile(vals, .95)) if vals.size else None})
    return depth, water_level, strict, status, internal, border, rows


def run_depth(candidate, dem_path, output_base, model_type):
    if model_type not in {"DTM", "DSM_TEST"}:
        raise ValueError("HOEHENMODELL_TYP muss DTM oder DSM_TEST sein.")
    # Metadaten des optionalen GEE-Exports verhindern eine versehentliche DGM-Bezeichnung.
    metadata_path = Path(dem_path).with_suffix(".json")
    source_metadata = {}
    if metadata_path.is_file():
        source_metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if source_metadata.get("hoehenmodell_typ") == "DSM_TEST":
            model_type = "DSM_TEST"
    if "DSM_TEST" in Path(dem_path).name.upper():
        model_type = "DSM_TEST"
    flooded, valid, profile, _ = read_candidates(candidate)
    dem, dem_info = align_dem(dem_path, profile, HOEHENFAKTOR_NACH_M)
    usable_flood = flooded & np.isfinite(dem)
    if not usable_flood.any():
        raise ValueError("Für keinen Kandidaten liegt eine gültige Geländehöhe vor.")
    module, source = load_flexth()
    parameters = model_parameters()
    run = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    output = output_base / f"{Path(candidate).stem}_{model_type}_{run}"
    work, raw = output / "arbeitsdaten", output / "flexth_rohausgabe"
    work.mkdir(parents=True, exist_ok=False)
    raw.mkdir()
    # Unbekannte B-Pixel und fehlende Höhen sind keine trockenen Ufer.
    exclusion = (~valid | ~np.isfinite(dem)).astype("uint8")
    exclusion[[0,-1], :] = 1
    exclusion[:, [0,-1]] = 1
    write_raster(work / "flood.tif", usable_flood.astype("uint8"), profile, "B-Kandidaten mit Höhe", True)
    write_raster(work / "exclusion.tif", exclusion, profile, "Unbekannter Flutzustand oder Höhe", True)
    write_raster(work / "dtm.tif", dem, profile, "Höhenmodell auf B-Raster")
    module.input_dir, module.output_dir = work, raw
    for key, value in parameters.items():
        setattr(module, key, value)
    print(f"FLEXTH startet: {np.count_nonzero(usable_flood):,} Kandidatenpixel mit Höhe; {model_type}.")
    print("Methode A = IDW; Ausweitung ausgeschaltet. Der Lauf kann einige Zeit benötigen.")
    # Ein eigenes Laufprotokoll hält auch die Statusausgaben des Originalcodes fest.
    with (output / "flexth_lauf.txt").open("w", encoding="utf-8") as stream:
        with contextlib.redirect_stdout(stream):
            result = module.flood_processing(work / "flood.tif", work / "dtm.tif",
                                              work / "exclusion.tif", work / "obswater.tif",
                                              work / "permanent_water.tif")
    depth, wl, strict, status, internal, border, rows = interpret_result(
        result, flooded, valid, dem, profile)
    # Bei D_max=0 und 10-m-Pixeln darf kein Pixel durch die Propagation dazukommen.
    added_by_propagation = ((result["water_depth_cm"] > 0) & (result["internal_flood"] == 0))
    if added_by_propagation.any():
        raise ValueError("Unerwartete Flutausweitung trotz D_max=0. Originalausgabe und Parameter prüfen.")
    write_raster(output / "wassertiefe_FLEXTH_m.tif", depth, profile, "FLEXTH-Wassertiefe einschließlich Ersatzwerte [m]")
    write_raster(output / "wassertiefe_randgestuetzt_m.tif", strict, profile, "Randgestützte Tiefe ohne markierte Ersatzfälle [m]")
    write_raster(output / "wasserstand_vor_zuschlag_m.tif", wl, profile, "Wasserstand vor Zuschlag im Höhenbezug des DGM [m]")
    legends = {0:"kein B-Kandidat", 1:"randgestützte Schätzung", 2:"Ersatz aus Innenhöhen",
               3:"Mindestwert: Rohtiefe <= 0", 4:"Innenhöhen-Ersatz und Mindestwert",
               5:"Geländehöhe fehlt", 6:"keine endliche Modellschätzung", 255:"keine B-Beobachtung"}
    write_raster(output / "tiefen_status.tif", status, profile, "Diagnose der Tiefenschätzung", True, legends)
    write_raster(output / "FLEXTH_interne_maske.tif", internal, profile, "Interne Maskenbearbeitung", True,
                  {0:"kein interner Kandidat",1:"ursprünglicher B-Kandidat",2:"Closing innerhalb B=0",
                   3:"Closing innerhalb B-NoData",4:"ursprünglicher Kandidat ohne Höhe",255:"B-NoData ohne Closing"})
    border_map = np.where(valid, border.astype("uint8"), NODATA_BYTE).astype("uint8")
    write_raster(output / "randpunkte_FLEXTH.tif", border_map, profile, "Geeignete innere Randpixel", True,
                  {0:"kein genutzter Randpunkt",1:"genutzter Randpunkt",255:"B-NoData"})
    pixel_km2 = abs(profile["transform"].a * profile["transform"].e) / 1e6
    finite = np.isfinite(depth)
    vals = depth[finite]
    metrics = {
        "hoehenmodell_typ": model_type, "B_kandidaten_km2": int(flooded.sum()) * pixel_km2,
        "mit_tiefenschaetzung_km2": int(finite.sum()) * pixel_km2,
        "ohne_tiefenschaetzung_km2": int((flooded & ~finite).sum()) * pixel_km2,
        "randgestuetzt_ohne_ersatz_km2": int((status == 1).sum()) * pixel_km2,
        "innenhoehen_ersatz_km2": int(np.isin(status, (2,4)).sum()) * pixel_km2,
        "mindestwertfaelle_km2": int(np.isin(status, (3,4)).sum()) * pixel_km2,
        "tiefe_mittel_m": float(np.mean(vals)) if vals.size else None,
        "tiefe_median_m": float(np.median(vals)) if vals.size else None,
        "tiefe_p95_m": float(np.quantile(vals, .95)) if vals.size else None,
        "tiefe_max_m": float(np.max(vals)) if vals.size else None,
        "zuschlag_m": WD_STAR_CM / 100.0,
        "closing_zusatzflaeche_km2": int(np.isin(internal, (2,3)).sum()) * pixel_km2,
    }
    warnings = [
        "Wassertiefen sind Modellschätzungen; die Flächenvalidierung prüft nicht ihre vertikale Genauigkeit.",
        "Randgestützt bezeichnet einen Rechenweg, keine nachgewiesene Genauigkeit.",
        "Der Originalcode verwendet morphologisches Closing; die interne Karte dokumentiert dessen Einfluss.",
        f"FLEXTH-Tiefenzuschlag {WD_STAR_CM / 100:g} m: keine gemessene Mindestwassertiefe.",
        f"Bei zu wenigen Randpunkten stammt der Wasserstand aus dem {INNER_QUANTILE:.0%}-Quantil der Innenhöhen.",
        "Kein Gewässergrund/Bathymetrie, keine Fließgeschwindigkeit, keine Gebäudeschäden berechnet.",
        "NoData außerhalb der B-Kandidaten bedeutet in der Tiefenkarte: keine Tiefenschätzung.",
        "Resampling bildet keine zusätzlichen Geländedetails ab; Dämme und Deiche können unterrepräsentiert sein.",
    ]
    if model_type == "DSM_TEST":
        warnings.insert(0, "DSM_TEST: technischer Probelauf mit Oberflächenhöhen; keine belastbare gebäudescharfe Schadensberechnung.")
    protocol = {
        "lauf_utc": run, "kandidaten": str(candidate), "hoehenmodell": dem_info,
        "hoehenmodell_typ": model_type,
        "hoehenmodell_beschreibung": source_metadata.get("quelle", HOEHENMODELL_INFO),
        "vertikalbezug": source_metadata.get("vertikalbezug", VERTIKALBEZUG),
        "hoehenmodell_begleitmetadaten": source_metadata,
        "flaechenvalidierung": FLUT_VALIDIERUNG,
        "flexth": source, "parameter": parameters, "kennzahlen": metrics,
        "status_legende": legends, "hinweise": warnings,
        "raster": {"crs": str(profile["crs"]), "transform": list(profile["transform"]),
                    "breite": profile["width"], "hoehe": profile["height"]},
        "software": {p: version(p) for p in ("numpy","rasterio","scipy","astropy","opencv-python-headless")},
        "python": sys.version,
        "sha256": {str(p): digest(p) for p in [Path(candidate), Path(dem_path), Path(__file__),
                                                 PROJEKT / "flexth_mit_diagnostik.py"]},
    }
    (output / "protokoll.json").write_text(json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8")
    write_csv(output / "kennzahlen.csv", [metrics])
    write_csv(output / "teilflaechen.csv", rows)
    report = ["HELMEAUE – FLEXTH-WASSERTIEFENSCHÄTZUNG", "",
              f"Eingabe: {candidate}", f"Höhenmodell: {dem_path}", f"Modus: {model_type}", ""]
    report.extend(f"{k}: {v}" for k, v in metrics.items())
    report.extend(["", "STATUSKARTE"] + [f"{k}: {v}" for k,v in legends.items()])
    report.extend(["", "EINORDNUNG"] + warnings)
    report.extend(["", "QGIS: wassertiefe_FLEXTH_m.tif als Einkanal-Pseudofarbe darstellen.",
                   "Startwerte für die Darstellung: 0–3 m; Werte >3 m gesondert prüfen, nicht abschneiden.",
                   "Zusätzlich tiefen_status.tif und FLEXTH_interne_maske.tif betrachten.",
                   "Die *_randgestuetzt-Datei enthält nur Status 1, auch dort bleibt Tiefenvalidierung erforderlich.",
                   "Für weitere Ereignistermine dieselbe Parametrisierung verwenden und KANDIDAT_TIF wechseln."])
    (output / "ergebnis.txt").write_text("\n".join(report), encoding="utf-8")
    print(json.dumps(metrics, ensure_ascii=False, indent=2))
    print(f"Ergebnisse: {output.resolve()}")
    return output


def export_gee_dem(candidate):
    """Optionalen DSM-Testdatensatz auf exakt dem B-Raster nach Drive exportieren."""
    _, _, profile, bounds = read_candidates(candidate)
    try:
        import ee
    except ImportError:
        raise ValueError("Für den GEE-Export zusätzlich installieren: python -m pip install earthengine-api")
    ee.Authenticate()
    ee.Initialize(project=EE_PROJECT)
    region = ee.Geometry.Rectangle(list(bounds), proj="EPSG:25832", geodesic=False)
    collection = ee.ImageCollection(GEE_DEM).filterBounds(region)
    if collection.size().getInfo() == 0:
        raise ValueError(f"Keine Höhenmodellkacheln in {GEE_DEM} für dieses Gebiet.")
    projection = ee.Image(collection.first()).select("DEM").projection()
    dem = (collection.map(lambda image: image.select("DEM").resample("bilinear"))
           .mosaic().setDefaultProjection(projection).rename("DSM_m").toFloat())
    transform = list(profile["transform"])[:6]
    run = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    name = f"{GEE_EXPORT_NAME}_{run}"
    task = ee.batch.Export.image.toDrive(
        image=dem.unmask(NODATA_FLOAT, sameFootprint=False), description=name,
        folder=DRIVE_FOLDER, fileNamePrefix=name, region=region,
        crs="EPSG:25832", crsTransform=transform, maxPixels=100_000_000,
        fileFormat="GeoTIFF", formatOptions={"noData": NODATA_FLOAT, "cloudOptimized": True})
    task.start()
    target = PROJEKT / "Inputs/Hoehenmodell"
    target.mkdir(parents=True, exist_ok=True)
    info = {
        "hoehenmodell_typ": "DSM_TEST", "quelle": GEE_DEM, "vertikalbezug": "EGM2008",
        "native_aufloesung_m_ungefaehr": 30, "ausgabe_raster_m": profile["transform"].a,
        "crs": "EPSG:25832", "crsTransform": transform, "task_id": task.id,
        "drive_folder": DRIVE_FOLDER, "dateiname": name + ".tif", "b_maske": str(candidate),
        "source_notice": "produced using Copernicus WorldDEM-30 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved",
        "liability_notice": "The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability for any use of the Copernicus WorldDEM-30",
    }
    (target / f"{name}.json").write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding="utf-8")
    print("GEE-Export gestartet: https://code.earthengine.google.com/tasks")
    print(f"Nach Abschluss {name}.tif aus Google Drive nach {target} herunterladen.")
    print("Dann HOEHENMODELL_TIF auf diese Datei setzen und das Skript ohne --export-gee-testdem starten.")
    print("Dies ist ein 30-m-Oberflächenmodell auf einem 10-m-Raster, kein lokales DGM.")


def main():
    parser = argparse.ArgumentParser(description="B-Hochwasserkandidaten mit FLEXTH um Wassertiefen ergänzen")
    parser.add_argument("--kandidaten", type=Path, default=KANDIDAT_TIF)
    parser.add_argument("--dem", type=Path, default=HOEHENMODELL_TIF)
    parser.add_argument("--dem-typ", choices=("DTM","DSM_TEST"), default=HOEHENMODELL_TYP)
    parser.add_argument("--ausgabe", type=Path, default=AUSGABE_ORDNER)
    parser.add_argument("--export-gee-testdem", action="store_true")
    args = parser.parse_args()
    candidate = candidate_file(args.kandidaten)
    if not candidate.is_file():
        raise FileNotFoundError(f"B-Datei fehlt: {candidate}")
    if args.export_gee_testdem:
        export_gee_dem(candidate)
        return
    if args.dem is None:
        raise ValueError("HOEHENMODELL_TIF fehlt. Eigenes DGM eintragen oder zuerst den optionalen GEE-Testexport starten:\n"
                         "python 03_helmeaue_wassertiefe.py --export-gee-testdem")
    if not args.dem.is_file():
        raise FileNotFoundError(f"Höhenmodell fehlt: {args.dem}")
    run_depth(candidate, args.dem.resolve(), args.ausgabe, args.dem_typ)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError, rasterio.errors.RasterioError) as error:
        raise SystemExit(f"\nWassertiefenberechnung abgebrochen: {error}")
