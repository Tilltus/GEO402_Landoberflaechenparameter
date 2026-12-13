"""GEO402: lokales Beispiel fuer Sentinel-1-TIFF + Zensus 2022.

START IN PYCHARM
1. Im Terminal: python -m pip install numpy pandas rasterio shapely pyproj
2. Den vorhandenen Drei-Band-GEE-Export aus Drive herunterladen.
3. Zensus-ZIP herunterladen (nicht zwingend entpacken):
   https://www.destatis.de/static/DE/zensus/gitterdaten/Zensus2022_Bevoelkerungszahl.zip
4. Unten VERGLEICH_TIF und ZENSUS_DATEI auf deine lokalen Dateien setzen.
5. Skript starten. Es arbeitet lokal, ohne GEE-Anmeldung.

EINGANG UND METHODISCHER STATUS
Band 1 = Vergleichstag 13.12.2023; Band 2 = Ereignistag 06.01.2024;
Band 3 = Ereignis minus Vergleich (dB); bisheriger Export: VV, EPSG:25832.
Der Vergleichstag ist noch nicht als hochwasserfrei bestaetigt.
Die bestehende 5x5-Medianfilterung wird hier NICHT erneut angewendet.

Solange FLUTMASKE_TIF = None, wird nur eine DEMO-Kandidatenmaske berechnet:
Differenz < -3 dB UND Ereignis < -17 dB UND Vergleich >= -17 dB.
Diese frei gewaehlten VV-Beispielschwellen dienen dem Test des Datenflusses.
Sie stammen NICHT als feste Werte aus Clement oder dem GEE-Guide und sind
NICHT fuer Helmeaue kalibriert. Nicht unveraendert auf VH uebertragen.
Es fehlen u.a. eine belegte Vorherreferenz, geeignete Dauerwasser-/Gelaende-
behandlung und eine Validierung. Die Maske erfasst auch keine zuverlaessige
Ueberflutung unter Vegetation oder zwischen Gebaeuden.

Spaeter kann FLUTMASKE_TIF auf eine eigene fachlich gepruefte Ein-Band-Maske
gesetzt werden: 0 = kein kartiertes Hochwasser, 1 = Hochwasser, NoData =
unbekannt/ausserhalb. Dann wird die DEMO-Klassifikation komplett uebersprungen.
Das Skript selbst prueft keine fachliche Genauigkeit dieser Eingangsmaske.

ZENSUS-VERKNUEPFUNG
Originale 100-m-Zellen in EPSG:3035 bleiben erhalten. Je Zelle wird die
Ueberlappungsflaeche mit den Kandidatenpixeln ermittelt und durch 10 000 m2
geteilt. Personenbeitrag = Einwohner * Flaechenanteil. Annahme: gleichmaessige
Verteilung der Bevoelkerung innerhalb der Zelle. Keine tatsaechliche Anwesenheit!
Pixel an Zellgrenzen gehen anteilig ein. NoData bleibt unbekannt; der Nenner
wird deshalb NICHT auf die beobachtete Teilflaeche verkleinert. An AOI-Raendern
bezieht sich der Beitrag nur auf den durch das Eingangs-TIFF abgedeckten Teil.
Die Flaechen werden in EPSG:3035 berechnet; projizierte Pixelkanten werden
dabei durch gerade Polygonsegmente angenaehert.

ERGEBNISSE (in einem eigenen Ordner pro Lauf)
DEMO_kandidatenmaske.tif: 0/1/255(NoData); keine validierte Flutkarte.
DEMO_zensus_ueberlagerung.geojson: 100-m-Zellen mit Anteil und Personenbeitrag.
DEMO_zensus_ueberlagerung.csv: dieselben Attribute, ohne Geometrie.
DEMO_protokoll.json: Parameter, Dateipruefsummen, Versionen und Summen.
Bei Verwendung einer eigenen Maske lautet das Praefix MASKE statt DEMO.
GeoJSON-Geometrien werden fuer QGIS in EPSG:4326 ausgegeben; berechnete
Flaechen beziehen sich weiterhin auf EPSG:3035. In QGIS nach
'personen_beitrag_modell' einfaerben und 'beobachtet_anteil' mitpruefen.

QUELLEN UND HERKUNFT
Dieses Skript ist eine eigens erstellte didaktische Implementierung, kein
Originalcode von Clement, Tellman, Destatis oder Google. Die flaechengewichtete
Bevoelkerungszuordnung ist eine explizite Modellannahme dieses Beispiels.
Zensus 2022: Statistische Aemter des Bundes und der Laender, dl-de/by-2-0,
Stichtag 15.05.2022. Cell-Key-Geheimhaltung und zeitlicher Abstand zur Flut
begrenzen die Interpretation. Fehlende CSV-Zeilen werden nicht als exakte
Nullbevoelkerung interpretiert; ausgewertet werden die veroeffentlichten Zellen.
https://www.destatis.de/DE/Themen/Gesellschaft-Umwelt/Bevoelkerung/Zensus2022/_inhalt.html
https://rasterio.readthedocs.io/en/stable/topics/features.html
https://shapely.readthedocs.io/en/stable/reference/shapely.intersection.html
Fachlicher Hintergrund des bisherigen Radarvergleichs:
https://developers.google.com/earth-engine/guides/sentinel1
https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S1_GRD
https://doi.org/10.1111/jfr3.12303
"""

from contextlib import contextmanager
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
import hashlib
import json
import zipfile

import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_window, shapes
from rasterio.errors import WindowError
from rasterio.warp import transform_bounds
from pyproj import Transformer
from shapely.geometry import box, mapping, shape
from shapely.ops import transform as transform_geometry


# HIER ANPASSEN: eigene Dateien, keine Browser-RGB-Abbildungen.
VERGLEICH_TIF = Path(r"C:\GEO402\Helmeaue_VV_vergleich.tif")
ZENSUS_DATEI = Path(r"C:\GEO402\Zensus2022_Bevoelkerungszahl.zip")
# Alternativ zur ZIP geht die entpackte Zensus2022_Bevoelkerungszahl_100m-Gitter.csv.
FLUTMASKE_TIF = None  # spaeter z.B. Path(r"C:\GEO402\gepruefte_flutmaske.tif")
AUSGABE_ORDNER = Path(__file__).resolve().parent / "Ergebnisse_Zensus"
DEMO_DELTA_DB = -3.0
DEMO_WASSER_VV_DB = -17.0


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for part in iter(lambda: f.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def vorbereiten_maske(vergleich_tif, ausgabe):
    """Nur Demonstrationsklassifikation; Originaldatei bleibt unveraendert."""
    with rasterio.open(vergleich_tif) as src:
        if src.count != 3 or src.crs is None:
            raise ValueError("Erwartet: georeferenziertes TIFF mit genau drei Baendern.")
        data = src.read([1, 2, 3], masked=True)
        valid = (~np.ma.getmaskarray(data)).all(axis=0)
        valid &= np.isfinite(data.data).all(axis=0)
        if not valid.any():
            raise ValueError("Das TIFF enthaelt keine gemeinsam gueltigen Werte.")
        before, event, delta = data.data
        if not np.allclose(delta[valid], (event - before)[valid], atol=1e-3):
            raise ValueError("Band 3 ist nicht Band 2 minus Band 1. Bandreihenfolge pruefen.")
        candidate = valid & (delta < DEMO_DELTA_DB)
        candidate &= (event < DEMO_WASSER_VV_DB) & (before >= DEMO_WASSER_VV_DB)
        result = np.full(valid.shape, 255, dtype="uint8")
        result[valid] = candidate[valid].astype("uint8")
        profile = dict(driver="GTiff", height=src.height, width=src.width,
                       count=1, dtype="uint8", crs=src.crs, transform=src.transform,
                       nodata=255, compress="deflate")
        with rasterio.open(ausgabe, "w", **profile) as dst:
            dst.write(result, 1)
            dst.set_band_description(1, "DEMO_Kandidat_unvalidiert")
            dst.update_tags(status="DEMO_unvalidiert", delta_db=DEMO_DELTA_DB,
                            wasser_vv_db=DEMO_WASSER_VV_DB)


@contextmanager
def csv_datei(path):
    if Path(path).suffix.lower() == ".zip":
        with zipfile.ZipFile(path) as archive:
            names = [n for n in archive.namelist()
                     if n.lower().endswith(".csv") and "100m" in n.lower()]
            if len(names) != 1:
                raise ValueError("ZIP muss genau eine 100m-CSV der Bevoelkerungszahl enthalten.")
            with archive.open(names[0]) as f:
                yield f
    else:
        with Path(path).open("rb") as f:
            yield f


def zensus_im_ausschnitt(path, bounds):
    """CSV in Bloecken lesen; Zellmittelpunkte plus halbe Zellbreite beachten."""
    left, bottom, right, top = bounds
    selected = []
    with csv_datei(path) as f:
        for chunk in pd.read_csv(f, sep=";", encoding="utf-8-sig", dtype=str,
                                 chunksize=100_000, keep_default_na=False):
            chunk.columns = chunk.columns.str.strip()
            required = {"GITTER_ID_100m", "x_mp_100m", "y_mp_100m"}
            if not required.issubset(chunk.columns):
                raise ValueError("Bitte die originale 100m-Zensus-CSV verwenden.")
            pop_col = next((c for c in ["Einwohner", "Bevoelkerungszahl"]
                            if c in chunk.columns), None)
            if pop_col is None:
                raise ValueError("Spalte Einwohner/Bevoelkerungszahl fehlt.")
            x = pd.to_numeric(chunk["x_mp_100m"], errors="raise")
            y = pd.to_numeric(chunk["y_mp_100m"], errors="raise")
            keep = (x + 50 > left) & (x - 50 < right)
            keep &= (y + 50 > bottom) & (y - 50 < top)
            part = chunk.loc[keep, ["GITTER_ID_100m", pop_col]].copy()
            part.columns = ["gitter_id", "einwohner_original"]
            part["x"] = x[keep]
            part["y"] = y[keep]
            # Laut Datensatzbeschreibung bedeutet Gedankenstrich genau/geschuetzt Null.
            raw = part["einwohner_original"].str.strip().replace({"–": "0", "-": "0"})
            part["einwohner"] = pd.to_numeric(raw, errors="coerce")
            part.loc[part["einwohner"] < 0, "einwohner"] = np.nan
            selected.append(part)
    if not selected:
        raise ValueError("Leere Zensusdatei.")
    result = pd.concat(selected, ignore_index=True)
    if result["gitter_id"].duplicated().any():
        raise ValueError("Doppelte Zensus-IDs; Summe wuerde Personen mehrfach zaehlen.")
    return result


def ueberlappungsflaeche(binary, window_transform, to_3035, cell):
    """Pixelpolygone schneiden; dadurch keine center-only/all-touched-Zaehlung."""
    area = 0.0
    for geom, _ in shapes(binary.astype("uint8"), mask=binary,
                          transform=window_transform):
        projected = transform_geometry(to_3035, shape(geom))
        area += projected.intersection(cell).area
    return min(10_000.0, max(0.0, area))


def verschneiden(mask_path, census_path):
    rows, features = [], []
    with rasterio.open(mask_path) as src:
        if src.count != 1 or src.crs is None:
            raise ValueError("Die Maske muss ein georeferenziertes Ein-Band-TIFF sein.")
        for _, win in src.block_windows(1):
            values = src.read(1, window=win, masked=True).compressed()
            if not np.isin(values, [0, 1]).all():
                raise ValueError("Maske muss nur 0, 1 und korrekt deklariertes NoData enthalten.")
        bounds = transform_bounds(src.crs, "EPSG:3035", *src.bounds, densify_pts=21)
        census = zensus_im_ausschnitt(census_path, bounds)
        to_raster = Transformer.from_crs("EPSG:3035", src.crs, always_xy=True).transform
        to_3035 = Transformer.from_crs(src.crs, "EPSG:3035", always_xy=True).transform
        to_wgs84 = Transformer.from_crs("EPSG:3035", "EPSG:4326", always_xy=True).transform
        print(f"Zensuszellen im TIFF-Ausschnitt: {len(census)}")
        for item in census.itertuples(index=False):
            cell = box(item.x - 50, item.y - 50, item.x + 50, item.y + 50)
            raster_cell = transform_geometry(to_raster, cell)
            try:
                # Ein Pixel Puffer schuetzt gegen Rundung an projizierten Zellraendern.
                win = geometry_window(src, [mapping(raster_cell)], pad_x=1, pad_y=1)
            except WindowError:
                continue
            band = src.read(1, window=win, masked=True)
            observed = ~np.ma.getmaskarray(band)
            candidate = observed & (band.data == 1)
            affine = src.window_transform(win)
            observed_area = ueberlappungsflaeche(observed, affine, to_3035, cell)
            if observed_area < 1e-6:
                continue
            candidate_area = min(observed_area,
                ueberlappungsflaeche(candidate, affine, to_3035, cell))
            pop = None if pd.isna(item.einwohner) else float(item.einwohner)
            fraction = candidate_area / 10_000.0  # immer GANZE Zelle als Nenner!
            row = dict(gitter_id=item.gitter_id, einwohner=pop,
                       einwohner_original=item.einwohner_original,
                       beobachtet_anteil=observed_area / 10_000.0,
                       kandidat_m2=candidate_area, kandidat_anteil=fraction,
                       personen_beitrag_modell=None if pop is None else pop * fraction)
            rows.append(row)
            features.append(dict(type="Feature", properties=row,
                geometry=mapping(transform_geometry(to_wgs84, cell))))
    return rows, features


def main():
    demo = FLUTMASKE_TIF is None
    input_path = Path(VERGLEICH_TIF if demo else FLUTMASKE_TIF)
    for p in [input_path, Path(ZENSUS_DATEI)]:
        if not p.is_file():
            raise FileNotFoundError(f"Datei fehlt. Pfade oben anpassen: {p}")
    prefix = "DEMO" if demo else "MASKE"
    status = "Unvalidierte DEMO-Kandidaten" if demo else "Eingangsmaske; fachlicher Status extern"
    run = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out = Path(AUSGABE_ORDNER) / f"{prefix}_{run}"
    out.mkdir(parents=True, exist_ok=False)
    print(status)
    mask_path = input_path
    if demo:
        mask_path = out / "DEMO_kandidatenmaske.tif"
        vorbereiten_maske(input_path, mask_path)
    rows, features = verschneiden(mask_path, ZENSUS_DATEI)
    if not rows:
        raise ValueError("Keine veroeffentlichten Zensuszellen mit Radar-Beobachtung gefunden.")
    pd.DataFrame(rows).to_csv(out / f"{prefix}_zensus_ueberlagerung.csv",
                             sep=";", index=False, encoding="utf-8-sig")
    collection = dict(type="FeatureCollection", name=f"{prefix}_Zensus_2022",
                     features=features)
    (out / f"{prefix}_zensus_ueberlagerung.geojson").write_text(
        json.dumps(collection, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    total = sum(r["personen_beitrag_modell"] for r in rows
                if r["personen_beitrag_modell"] is not None)
    protocol = dict(status=status, created_utc=run, census_date="2022-05-15",
        input_file=str(input_path.resolve()), input_sha256=sha256(input_path),
        census_file=str(Path(ZENSUS_DATEI).resolve()), census_sha256=sha256(ZENSUS_DATEI),
        demo_thresholds=dict(delta_db=DEMO_DELTA_DB, wasser_vv_db=DEMO_WASSER_VV_DB)
            if demo else None,
        census_cells_evaluated=len(rows),
        census_cells_unknown_population=sum(r["einwohner"] is None for r in rows),
        candidate_cells_unknown_population=sum(r["einwohner"] is None and r["kandidat_m2"] > 0
                                               for r in rows),
        cells_partially_observed=sum(r["beobachtet_anteil"] < 0.999 for r in rows),
        personen_beitrag_modell_summe=total,
        population_allocation="Einwohner * Kandidatenflaeche_in_Zelle / 10000 m2; gleichverteilt",
        nodata="Unbekannt, keine Hochrechnung; Teilbeobachtung je Zelle dokumentiert",
        census_coverage="Nur veroeffentlichte Zellen mit Beobachtung; keine exakte Anwesenheit",
        source="Statistische Aemter des Bundes und der Laender, Zensus 2022; dl-de/by-2-0",
        versions={p: version(p) for p in ["numpy", "pandas", "rasterio", "shapely", "pyproj"]})
    (out / f"{prefix}_protokoll.json").write_text(
        json.dumps(protocol, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print(f"Modellierte Personensumme in kartierten Kandidatenflaechen: {total:.1f}")
    print(f"Zellen ohne lesbare Einwohnerzahl: {protocol['census_cells_unknown_population']}")
    print("Annahme: gleichmaessige Verteilung in jeder 100-m-Zelle; keine Anwesenheitszaehlung.")
    if demo:
        print("DEMO: Ergebnis NICHT als validierte exponierte Bevoelkerung ausweisen.")
    print("Ausgaben:", out)


if __name__ == "__main__":
    main()
