"""GEO402 | Helmeaue | 09. Potenziell exponierte Wohnbevölkerung

Ich übernehme die vier Termine des letzten vollständigen Laufs aus Skript 06.
Der Ablauf steht in main(). Für die eigentliche Berechnung sind die
Abschnitte 4 und 5 wichtig. Abschnitt 6 erzeugt die Karten für QGIS.
Zum Öffnen ziehe ich die TIF-Datei in QGIS. Die gleichnamige QML-Datei
bleibt für Farben und Legende daneben im Ergebnisordner.
Abschnitt 8 nutzt die geladenen Raster für drei Vortragskarten je Termin.
Die Karten sind einzeln als PNG und zusammen in einer PDF verfügbar.
In QGIS liegen die Kandidaten (01) über den Wohnzellen (01).
Für die Tiefenkarte nutze ich 02 und für die Exposition die Punkte (03).

Mit dem Zensus 2022 schätze ich, wie viele Menschen auf den erkannten
Flächen wohnen. Ihre Anwesenheit am Aufnahmetag ist unbekannt.
"""

# region Bibliotheken und PROJ-Einstellung für Rasterio
import csv
import gzip
import hashlib
import json
import math
import os
import sys
from datetime import datetime, timezone
from importlib.util import find_spec
from pathlib import Path, PureWindowsPath
from xml.etree import ElementTree as XML

# Auf meinem Rechner verweist PROJ sonst teilweise auf die Datenbank von PostGIS.
paket = find_spec("rasterio")
if paket is None:
    raise SystemExit("Rasterio fehlt. In VS Code die bisherige Geo402-Umgebung auswählen.")
proj = Path(paket.origin).parent / "proj_data"
if (proj / "proj.db").is_file():
    os.environ["PROJ_DATA"] = os.environ["PROJ_LIB"] = str(proj)

import numpy as np
import rasterio
import shapely
from rasterio.transform import from_origin, rowcol
from rasterio.warp import transform, transform_bounds, transform_geom
from shapely.geometry import box, mapping, shape
# endregion


# region 1. Eingaben aus dem Projekt und aus Skript 6

BASIS = Path(__file__).resolve().parents[1]  # Projektordner über src
INPUT = next((BASIS / n for n in ("input", "Inputs", "Input", "inputs")
              if (BASIS / n).is_dir()), BASIS / "input")
OUTPUT = BASIS / "output"
ZENSUS_CSV = INPUT / "Zensus2022_Bevoelkerungszahl/Zensus2022_Bevoelkerungszahl_100m-Gitter.csv"
AOI_DATEI = INPUT / "Untersuchungsgebiet/untersuchungsgebiet_GEE.geojson"
AOI_KBS = "EPSG:4326"
FLEXTH = OUTPUT / "Wassertiefe"
AUSGABE = OUTPUT / "Bevoelkerung"
TERMINE = ("2023-12-25", "2024-01-06", "2024-01-18", "2024-01-30")
LAUF = None          # Optional den Namen eines bestimmten Laufordners eintragen.
NAEHE = True         # Zusätzliche Distanzzonen. Die direkte Exposition bleibt gleich.
GRAFIKEN = True      # PNG-Karten und Diagramme
QGIS_RASTER = True   # GeoTIFFs, Zellpunkte und zugehörige Stile für QGIS
VORTRAG = True       # Drei Vortragskarten pro Datum, unabhängig von GRAFIKEN
CSV_ENCODING = "utf-8-sig"
ZENSUS_KBS = "EPSG:3035"
TIEFENGRENZEN_M = (0.5, 1.0)    # Einteilung für die Auswertung der modellierten Tiefe
NAHEZU_VOLLSTAENDIG = 0.95     # Kartendarstellung ab 95 % der Zellfläche im Gebiet
TOLERANZ = 0.01                # Rundungsfehler beim Flächenschnitt in m²
MAX_RASTERPIXEL = 25_000_000   # Schutz vor versehentlich eingelesenen großen Rastern
# endregion


# Hier laufen die einzelnen Schritte zusammen.
def main():
    # Zuerst prüfe ich die kleinen Dateien und Raster, dann lese ich die große CSV.
    gebiet = gebiet_laden()
    termine, raster, info = ereignisse_laden()
    zellen = zensus_laden(gebiet)
    print("Wassertiefen aus Lauf", info["wassertiefen_lauf"])
    print(f"Zensuszellen im Gebiet {len(zellen)} | Aufnahmen {len(termine)}")

    tageswerte = {datum: [] for datum in termine}
    zeitvergleich = []

    for nummer, (kennung, einwohner, zelle) in enumerate(zellen, 1):
        # Die Lage der Rasterpixel bleibt über alle Termine gleich.
        index, flaechen = pixel_schneiden(zelle, raster)
        # Pro Zeile ein Termin, pro Spalte ein Pixel. 255 bedeutet nicht auswertbar.
        masken = np.array([tag["maske"][index] for tag in termine.values()])
        gemeinsam = np.all(masken != 255, axis=0)
        mindestens_einmal = np.any(masken == 1, axis=0)

        werte = []
        for datum, tag in termine.items():
            zeile = {"gitter_id": kennung, "datum": datum}
            zeile.update(zelle_pro_tag(einwohner, zelle.area, tag, index, flaechen, gemeinsam))
            tageswerte[datum].append(zeile)
            werte.append(zeile)

        # Dieselbe Fläche zählt in der Vereinigung auch bei vier Treffern nur einmal.
        einmal_m2 = flaechen[mindestens_einmal].sum()
        zeitvergleich.append(termine_vergleichen(kennung, einwohner, werte, einmal_m2))
        if nummer % 250 == 0:
            print(f"{nummer} von {len(zellen)} Zellen ausgewertet")

    lauf, bilanzen = speichern(gebiet, zellen, tageswerte, zeitvergleich, info)
    if VORTRAG or QGIS_RASTER:
        vortragskarten(lauf, gebiet, zellen, tageswerte, bilanzen, termine, raster)


# region 2. Untersuchungsgebiet und Zensus in dasselbe Koordinatensystem bringen

def gebiet_laden():
    daten = json.loads(AOI_DATEI.read_text(encoding="utf-8-sig"))
    quelle = rasterio.crs.CRS.from_user_input(AOI_KBS)
    angabe = daten.get("crs", {}).get("properties", {}).get("name")
    if angabe:
        deklariert = rasterio.crs.CRS.from_user_input(angabe)
        if quelle != deklariert and not (quelle.to_epsg() == 4326 and angabe.endswith("CRS84")):
            raise ValueError("AOI_KBS und Koordinatensystem im GeoJSON stimmen nicht überein.")
    objekte = daten.get("features", [daten])
    teile = []
    for objekt in objekte:
        polygon = shape(objekt.get("geometry", objekt))
        if polygon.geom_type not in ("Polygon", "MultiPolygon") or not polygon.is_valid:
            raise ValueError("Das Untersuchungsgebiet braucht gültige Polygone.")
        # Lange Kanten vor der Projektion unterteilen, vor allem beim AOI-Rechteck.
        abstand = 0.001 if quelle.is_geographic else 100
        if quelle.is_geographic and max(map(abs, polygon.bounds)) > 180:
            raise ValueError("Die Koordinaten passen nicht zu AOI_KBS.")
        polygon = shapely.segmentize(polygon, abstand)
        teile.append(shape(transform_geom(AOI_KBS, ZENSUS_KBS, mapping(polygon))))
    gebiet = shapely.union_all(teile)
    if gebiet.is_empty or not gebiet.is_valid:
        raise ValueError("Untersuchungsgebiet leer oder ungültig.")
    return gebiet


def einwohnerzahl(text):
    try:
        zahl = float(text.strip().replace(",", ".").replace("\u00a0", ""))
    except ValueError:
        return None
    if not math.isfinite(zahl) or zahl < 0:
        return None
    if not zahl.is_integer():
        raise ValueError(f"Unplausible Einwohnerzahl {text}")
    return zahl


def zensus_laden(gebiet):
    links, unten, rechts, oben = gebiet.bounds
    zellen = []
    gesehen = set()
    oeffnen = gzip.open if ZENSUS_CSV.suffix == ".gz" else open

    # Aus der deutschlandweiten Datei behalte ich nur Zellen im Gebiet.
    print("Lese das 100-m-Zensusgitter ein …", flush=True)
    with oeffnen(ZENSUS_CSV, "rt", encoding=CSV_ENCODING, newline="") as datei:
        kopf = datei.readline()
        trenner = max([";", ",", "\t"], key=kopf.count)
        datei.seek(0)
        tabelle = csv.DictReader(datei, delimiter=trenner)
        spalten = {name.strip().lower(): name for name in tabelle.fieldnames}
        for name in ["einwohner", "bevoelkerungszahl", "bevölkerungszahl"]:
            if name in spalten:
                personenfeld = spalten[name]
                break
        else:
            raise ValueError("Die Spalte mit der Einwohnerzahl fehlt in der Zensus-CSV.")

        for zeile in tabelle:
            x = float(zeile[spalten["x_mp_100m"]].replace(",", "."))
            y = float(zeile[spalten["y_mp_100m"]].replace(",", "."))
            if x + 50 <= links or x - 50 >= rechts or y + 50 <= unten or y - 50 >= oben:
                continue

            # x und y sind Mittelpunkte. Die Gitter-ID enthält die Südwestecke.
            zelle = box(x - 50, y - 50, x + 50, y + 50).intersection(gebiet)
            if zelle.area <= TOLERANZ:
                continue
            kennung = zeile[spalten["gitter_id_100m"]].strip()
            gitter_id = f"CRS3035RES100mN{y-50:.0f}E{x-50:.0f}"
            if kennung != gitter_id or x % 100 != 50 or y % 100 != 50:
                raise ValueError(f"Gitter-ID und Mittelpunkt passen nicht zusammen. {kennung}")
            if kennung in gesehen:
                raise ValueError(f"Doppelte Zensuszelle {kennung}")
            gesehen.add(kennung)
            zellen.append((kennung, einwohnerzahl(zeile[personenfeld]), zelle))

    if not zellen:
        raise ValueError("Keine Zensuszellen im Gebiet. CSV und Koordinatensystem prüfen.")
    return zellen
# endregion


# region 3. Hochwasserkandidaten und Wassertiefen aus dem vorherigen Schritt

def pruefsumme(pfad):
    ergebnis = hashlib.sha256()
    with pfad.open("rb") as datei:
        while block := datei.read(1024 * 1024):
            ergebnis.update(block)
    return ergebnis.hexdigest()


def raster_laden(pfad, raster=None, maske=False):
    with rasterio.open(pfad) as quelle:
        gitter = (quelle.crs, quelle.transform, quelle.height, quelle.width)
        if quelle.width * quelle.height > MAX_RASTERPIXEL:
            raise ValueError(f"Sehr großes Raster. Eingabe und MAX_RASTERPIXEL prüfen. {pfad}")
        if quelle.count != 1 or not quelle.crs:
            raise ValueError(f"Ein Rasterband mit Koordinatensystem nötig bei {pfad}")
        if raster is not None:
            crs, lage, hoehe, breite = raster
            gleiche_lage = np.allclose(lage, quelle.transform, atol=1e-8, rtol=0)
            if quelle.crs != crs or quelle.shape != (hoehe, breite) or not gleiche_lage:
                raise ValueError(f"Rasterlage oder Auflösung weicht ab bei {pfad}")
        if maske and quelle.nodata in (0, 1):
            raise ValueError("B-Maske braucht einen eigenen NoData-Wert neben 0 und 1.")
        werte = quelle.read(1, masked=True, out_dtype="float32").filled(np.nan)
        werte[~np.isfinite(werte)] = np.nan
    return werte, gitter


def naehe_zur_flut(maske, lage):
    # Luftlinie von Pixelmitte zu Pixelmitte, bezogen auf die erkannte B-Fläche.
    # NoData bleibt unbekannt. Die Zonen überschneiden sich nicht.
    from scipy.ndimage import distance_transform_edt
    kandidaten = maske == 1
    zonen = np.full(maske.shape, 255, dtype="uint8")
    if kandidaten.any():
        abstand = distance_transform_edt(~kandidaten, sampling=(abs(lage.e), lage.a))
        zonen[maske == 0] = 3
        zonen[(maske == 0) & (abstand <= 100)] = 2
        zonen[(maske == 0) & (abstand <= 50)] = 1
        zonen[kandidaten] = 0
    return zonen


def ereignisse_laden():
    name = LAUF or (FLEXTH / "letzter_lauf.txt").read_text(encoding="utf-8").strip()
    if not name or not (FLEXTH / name / "kennzahlen_termine.csv").is_file():
        raise ValueError("Kein vollständiger Lauf aus Skript 06 gefunden.")
    termine = {}
    verwendete_masken = set()
    raster = None
    info = {"termine": [], "hinweise": []}
    info["wassertiefen_lauf"] = name
    info["distanzzonen"] = NAEHE
    if NAEHE:
        info["hinweise"].append("Distanz in Metern zum nächsten erkannten B-Pixel im Raster, Mitte zu Mitte. "
                                "NoData und Flächen außerhalb können weitere Kandidaten verbergen. "
                                "Keine Aussage zur Erreichbarkeit oder zur Überflutung außerhalb der B-Fläche.")
    for datum in TERMINE:
        ordner = FLEXTH / name / datum
        protokoll = ordner / "protokoll.json"
        lauf = json.loads(protokoll.read_text(encoding="utf-8-sig"))
        if lauf.get("datum") != datum:
            raise ValueError(f"Falsches Protokoll im Ordner {datum}.")
        # So lässt sich das Projekt auch von Windows auf den Laptop kopieren.
        b_name = PureWindowsPath(lauf["kandidaten"]).name
        b_pfad = OUTPUT / lauf.get("kandidaten_relativ", "Hochwasserkandidaten/" + b_name)
        if not b_pfad.is_file():
            b_pfad = OUTPUT / "Hochwasserkandidaten" / b_name
        tiefen_pfad = ordner / "wassertiefe_FLEXTH_m.tif"
        status_pfad = ordner / "tiefen_status.tif"

        token = datetime.strptime(datum, "%Y-%m-%d").strftime("%Y%m%d")
        if datum in termine or token not in b_pfad.name:
            raise ValueError(f"Doppeltes Datum oder unpassende B-Maske am {datum}.")
        if b_pfad.resolve() in verwendete_masken:
            raise ValueError("Dieselbe B-Maske ist für mehrere Termine eingetragen.")
        verwendete_masken.add(b_pfad.resolve())
        dateien = [b_pfad, tiefen_pfad, status_pfad, protokoll]
        hashes = {str(pfad): pruefsumme(pfad) for pfad in dateien}
        vorher = lauf.get("sha256", {}).get(lauf.get("kandidaten", str(b_pfad)))
        if vorher and vorher != hashes[str(b_pfad)]:
            raise ValueError(f"Die B-Maske wurde seit dem FLEXTH-Lauf vom {datum} geändert.")

        maske, raster = raster_laden(b_pfad, raster, maske=True)
        tiefe, _ = raster_laden(tiefen_pfad, raster)
        status, _ = raster_laden(status_pfad, raster)
        maske[np.isnan(maske)] = 255
        flut = maske == 1
        if not np.isin(maske, [0, 1, 255]).all():
            raise ValueError(f"Unbekannter Wert in der B-Maske vom {datum}.")
        if not np.isin(status[flut], [1, 2, 3, 4, 5, 6]).all():
            raise ValueError(f"Fehlender oder falscher Tiefenstatus am {datum}.")
        mit_tiefe = flut & np.isin(status, [1, 2, 3, 4])
        if np.any(tiefe < 0) or not np.array_equal(np.isfinite(tiefe), mit_tiefe):
            raise ValueError(f"Tiefe, Status und B-Maske passen am {datum} nicht zusammen.")

        if lauf.get("hoehenmodell_typ") != "DTM":
            info["hinweise"].append(f"{datum} – Höhenmodell und DTM-Kennzeichnung in Skript 6 prüfen.")
        if termine:
            erster_lauf = info["termine"][0]
            if lauf.get("parameter") != erster_lauf["parameters"]:
                raise ValueError("Die FLEXTH-Parameter unterscheiden sich zwischen den Terminen.")
            if lauf.get("hoehenmodell") != erster_lauf["dem"]:
                info["hinweise"].append(f"{datum} – abweichende Angaben zum Höhenmodell prüfen.")

        termine[datum] = {"maske": maske.astype("uint8"), "tiefe": tiefe, "status": status}
        if NAEHE:
            termine[datum]["zonen"] = naehe_zur_flut(maske, raster[1])
        info["termine"].append({
            "date": datum, "folder": str(ordner), "parameters": lauf.get("parameter"),
            "dem": lauf.get("hoehenmodell"), "input_hashes": hashes,
        })

    if not termine:
        raise ValueError("Kein Ereignis eingetragen.")
    crs, lage, _, _ = raster
    if not crs.is_projected or crs.linear_units not in ("metre", "meter", "m"):
        raise ValueError("Das B-Raster muss ein projiziertes Koordinatensystem in Metern haben.")
    if lage.b or lage.d or lage.a <= 0 or lage.e >= 0:
        raise ValueError("Das B-Raster muss nach Norden ausgerichtet sein.")
    info["raster_crs"] = str(crs)
    info["rasterpixel_m"] = [lage.a, -lage.e]
    for hinweis in info["hinweise"]:
        print("Hinweis", hinweis)
    return termine, raster, info
# endregion


# region 4. Flächenanteil jedes Rasterpixels innerhalb einer Zensuszelle

def pixel_schneiden(zelle, raster):
    crs, lage, hoehe, breite = raster
    links, unten, rechts, oben = transform_bounds(ZENSUS_KBS, crs, *zelle.bounds)
    r1, c1 = rowcol(lage, links, oben)
    r2, c2 = rowcol(lage, rechts, unten)

    # Nur die Rasterzeilen und -spalten aus dem kleinen Ausschnitt um die Zelle.
    zeilen = np.arange(max(0, r1), min(hoehe, r2 + 1))
    spalten = np.arange(max(0, c1), min(breite, c2 + 1))
    spalte, zeile = np.meshgrid(spalten, zeilen)
    if zeile.size == 0:
        return (zeile.ravel(), spalte.ravel()), np.array([])

    # Jedes Pixel als Viereck ins flächentreue Zensus-KBS übertragen.
    x = lage.c + spalte * lage.a
    y = lage.f + zeile * lage.e
    pixel = shapely.box(x, y + lage.e, x + lage.a, y)
    ecken = shapely.get_coordinates(pixel)
    ost, nord = transform(crs, ZENSUS_KBS, ecken[:, 0], ecken[:, 1])
    pixel = shapely.set_coordinates(pixel, np.column_stack([ost, nord]))

    # Am Zellrand zählt nur der tatsächlich überlappende Teil eines Pixels.
    schnitt = shapely.intersection(pixel, zelle)
    flaechen = shapely.area(schnitt)
    if flaechen.sum() > zelle.area + TOLERANZ:
        raise ValueError("Die Summe der Schnittflächen ist größer als die Zelle.")
    trifft = flaechen > 1e-8
    index = (zeile[trifft], spalte[trifft])
    return index, flaechen[trifft]
# endregion


# region 5. Potenziell exponierte Wohnbevölkerung je Zelle und Termin

def personen(einwohner, flaeche):
    # Gleichverteilung in der ganzen Zelle. Bei 20 Einwohnern und 3.000 m² sind das 6.
    if einwohner is None:
        return None
    return einwohner * float(flaeche) / 10_000


def flaechenklasse(flut, beobachtet, gesamt):
    if flut >= NAHEZU_VOLLSTAENDIG * gesamt:
        return 2  # fast ganz überlagert
    if flut > TOLERANZ:
        return 1  # teilweise überlagert
    if gesamt - beobachtet > TOLERANZ:
        return 3  # keine Treffer, aber unvollständige Beobachtung
    return 0      # vollständig ausgewertet, keine Treffer


def zelle_pro_tag(einwohner, groesse, tag, index, flaechen, gemeinsam):
    maske = tag["maske"][index]
    tiefe = tag["tiefe"][index]
    status = tag["status"][index]

    flut = maske == 1
    mit_tiefe = flut & np.isfinite(tiefe)
    # Status 1 stammt aus den Randhöhen. Bei 2 bis 4 nutzt FLEXTH Ersatz- oder Mindestwerte.
    rand = mit_tiefe & (status == 1)
    ersatz = mit_tiefe & np.isin(status, [2, 3, 4])

    flut_m2 = float(flaechen[flut].sum())
    bekannt_m2 = float(flaechen[maske != 255].sum())
    unbekannt_m2 = max(0.0, groesse - bekannt_m2)
    gemeinsam_m2 = float(flaechen[gemeinsam].sum())
    vollzelle = einwohner
    if flut_m2 <= TOLERANZ and einwohner is not None:
        vollzelle = 0.0

    ergebnis = {
        "einwohner_zelle": einwohner,
        "zelle_aoi_m2": groesse,
        "einwohner_aoi_gewichtet": personen(einwohner, groesse),
        "beobachtet_m2": bekannt_m2,
        "unbeobachtet_m2": unbekannt_m2,
        "beobachtet_anteil": min(1.0, bekannt_m2 / groesse),
        "flut_m2": flut_m2,
        "flutanteil_aoi_zelle": min(1.0, flut_m2 / groesse),
        "flaechenklasse": flaechenklasse(flut_m2, bekannt_m2, groesse),
        "exponiert_p": personen(einwohner, flut_m2),
        "unbeobachtet_p": personen(einwohner, unbekannt_m2),
        "einwohner_beruehrter_vollzelle": vollzelle,
        "gemeinsam_beobachtet_m2": gemeinsam_m2,
        "exponiert_gemeinsam_p": None,
        "tiefe_berechnet_m2": float(flaechen[mit_tiefe].sum()),
        "tiefe_fehlend_p": personen(einwohner, flaechen[flut & ~mit_tiefe].sum()),
        "tiefe_randgestuetzt_p": personen(einwohner, flaechen[rand].sum()),
        "tiefe_ersatz_mindest_p": personen(einwohner, flaechen[ersatz].sum()),
        "tiefe_mittel_m": None,
        "tiefe_max_m": None,
    }
    if NAEHE:
        zone = tag["zonen"][index]
        for stufe, feld in [(1, "nah_bis_50m_p"), (2, "nah_50_bis_100m_p"), (3, "weiter_100m_p")]:
            # Ohne erkannten Kandidaten im Raster ist keine Entfernung definiert.
            ergebnis[feld] = personen(einwohner, flaechen[zone == stufe].sum()) if (zone != 255).any() else None
    if gemeinsam_m2 > TOLERANZ:
        ergebnis["exponiert_gemeinsam_p"] = personen(einwohner, flaechen[flut & gemeinsam].sum())
    if mit_tiefe.any():
        mittel = np.average(tiefe[mit_tiefe], weights=flaechen[mit_tiefe])
        ergebnis["tiefe_mittel_m"] = float(mittel)
        ergebnis["tiefe_max_m"] = float(tiefe[mit_tiefe].max())

    # Für jede Tiefenklasse zähle ich zusätzlich den randgestützten Anteil.
    a, b = TIEFENGRENZEN_M
    klassen = [tiefe <= a, (tiefe > a) & (tiefe <= b), tiefe > b]
    for nr, klasse in enumerate(klassen, 1):
        ergebnis[f"h{nr}_p"] = personen(einwohner, flaechen[klasse & mit_tiefe].sum())
        ergebnis[f"h{nr}_rand_p"] = personen(einwohner, flaechen[klasse & rand].sum())
    return ergebnis


def termine_vergleichen(kennung, einwohner, werte, einmal_m2):
    # Für Mittel und Maximum zählen nur die an allen Terminen auswertbaren Pixel.
    vergleich = [tag["exponiert_gemeinsam_p"] for tag in werte]
    mittel = maximum = None
    if None not in vergleich:
        mittel = sum(vergleich) / len(vergleich)
        maximum = max(vergleich)
    return {
        "gitter_id": kennung,
        "einwohner_zelle": einwohner,
        "termine_gesamt": len(werte),
        "termine_mit_kandidaten": sum(tag["flut_m2"] > TOLERANZ for tag in werte),
        "termine_voll_beobachtet": sum(tag["unbeobachtet_m2"] <= TOLERANZ for tag in werte),
        "gemeinsam_beobachtet_m2": werte[0]["gemeinsam_beobachtet_m2"],
        "mindestens_einmal_exponiert_p": personen(einwohner, einmal_m2),
        "mittel_aufnahmetermine_gemeinsam_p": mittel,
        "max_aufnahmetermin_gemeinsam_p": maximum,
    }
# endregion


# region 6. CSV, GeoJSON, GeoTIFF und Protokoll ausgeben

def summe(zeilen, feld):
    werte = [z[feld] for z in zeilen if z[feld] is not None]
    return float(sum(werte)) if werte else None


def tagesbilanz(datum, zeilen):
    bilanz = {"datum": datum, "zensuszellen": len(zeilen)}
    bilanz["zellen_ohne_einwohnerwert"] = sum(z["einwohner_zelle"] is None for z in zeilen)
    felder = [
        "einwohner_aoi_gewichtet", "exponiert_p", "unbeobachtet_p", "einwohner_beruehrter_vollzelle",
        "exponiert_gemeinsam_p", "tiefe_fehlend_p", "tiefe_randgestuetzt_p",
        "tiefe_ersatz_mindest_p", "h1_p", "h2_p", "h3_p", "h1_rand_p", "h2_rand_p", "h3_rand_p",
        "zelle_aoi_m2", "beobachtet_m2", "unbeobachtet_m2", "flut_m2", "gemeinsam_beobachtet_m2",
    ]
    if NAEHE:
        felder += ["nah_bis_50m_p", "nah_50_bis_100m_p", "weiter_100m_p"]
    for feld in felder:
        bilanz[feld] = summe(zeilen, feld)
    return bilanz


def tabelle_speichern(name, zeilen, geometrien=None):
    with name.with_suffix(".csv").open("w", newline="", encoding="utf-8-sig") as datei:
        writer = csv.writer(datei, delimiter=";")
        writer.writerow(zeilen[0].keys())
        for zeile in zeilen:
            writer.writerow([f"{v:.6f}".replace(".", ",") if isinstance(v, float) else v
                             for v in zeile.values()])

    if geometrien is not None:
        objekte = []
        for geometrie, zeile in zip(geometrien, zeilen):
            objekte.append({"type": "Feature", "geometry": geometrie, "properties": zeile})
        daten = {"type": "FeatureCollection", "features": objekte}
        name.with_suffix(".geojson").write_text(json.dumps(daten, allow_nan=False), encoding="utf-8")


def zensusgitter(gebiet, zellen):
    # Die Außenkante des Rasters liegt auf dem ursprünglichen 100-m-Gitter.
    links, unten, rechts, oben = gebiet.bounds
    west = math.floor(links / 100) * 100
    nord = math.ceil(oben / 100) * 100
    breite = math.ceil((rechts - west) / 100)
    hoehe = math.ceil((nord - unten) / 100)
    if breite * hoehe > MAX_RASTERPIXEL:
        raise ValueError("Das Zensusgitter ist sehr groß. Gebietsgrenze und KBS prüfen.")

    # Die ID enthält die Südwestecke der ganzen Zelle. So bleibt auch eine
    # angeschnittene Randzelle am richtigen Platz, selbst wenn ihr Mittelpunkt fehlt.
    index = []
    for kennung, _, _ in zellen:
        y, x = kennung.split("mN")[1].split("E")
        zeile = (nord - int(y)) // 100 - 1
        spalte = (int(x) - west) // 100
        if not (0 <= zeile < hoehe and 0 <= spalte < breite):
            raise ValueError(f"Zensuszelle außerhalb des Ausgaberasters. {kennung}")
        index.append((zeile, spalte))

    profil = dict(driver="GTiff", width=breite, height=hoehe, crs=ZENSUS_KBS,
                  transform=from_origin(west, nord, 100, 100), compress="deflate")
    return profil, index


def qgis_stil(pfad, klassen=None, maximum=None, durchsichtig=()):
    # Die kleine QML-Datei legt in QGIS die Farben von Band 1 fest.
    stil = XML.Element("qgis", version="3.34.0", styleCategories="Symbology")
    ebene = XML.SubElement(stil, "pipe")
    zeichner = XML.SubElement(ebene, "rasterrenderer", band="1", opacity="1", alphaBand="-1")
    if klassen:
        zeichner.set("type", "paletted")
        palette = XML.SubElement(zeichner, "colorPalette")
        for nr, (farbe, titel) in klassen.items():
            alpha = "0" if nr in durchsichtig else "255"
            XML.SubElement(palette, "paletteEntry", value=str(nr), color=farbe, label=titel, alpha=alpha)
    else:
        zeichner.set("type", "singlebandpseudocolor")
        zeichner.set("classificationMin", "0")
        zeichner.set("classificationMax", str(maximum))
        shader = XML.SubElement(zeichner, "rastershader")
        rampe = XML.SubElement(shader, "colorrampshader", colorRampType="INTERPOLATED",
                               minimumValue="0", maximumValue=str(maximum), clip="0")
        farben = ["#f7fbff", "#deebf7", "#c6dbef", "#9ecae1", "#6baed6",
                  "#4292c6", "#2171b5", "#08519c", "#08306b"]
        for wert, farbe in zip(np.linspace(0, maximum, len(farben)), farben):
            titel = f"{wert:.3g} Personen".replace(".", ",")
            XML.SubElement(rampe, "item", value=str(wert), color=farbe, label=titel, alpha="255")
    XML.ElementTree(stil).write(pfad.with_suffix(".qml"), encoding="utf-8", xml_declaration=True)


def personen_raster(pfad, profil, index, zeilen, sichtbar, baender, maximum):
    # Pro Band übernehme ich einen bereits berechneten Wert aus der Tabelle.
    # Eine echte Null bleibt sichtbar. Ohne Beobachtung oder Einwohnerwert gilt NoData.
    with rasterio.open(pfad, "w", **profil, count=len(baender), dtype="float32", nodata=-9999) as tif:
        for nr, (feld, titel) in enumerate(baender.items(), 1):
            bild = np.full((tif.height, tif.width), -9999, dtype="float32")
            for position, zeile, gueltig in zip(index, zeilen, sichtbar):
                if gueltig and zeile[feld] is not None:
                    bild[position] = zeile[feld]
            tif.write(bild, nr)
            tif.set_band_description(nr, titel)
            tif.update_tags(nr, feld=feld, einheit="Personen")
    qgis_stil(pfad, maximum=maximum)


def qgis_export(lauf, gebiet, zellen, tageswerte, zeitvergleich):
    profil, index = zensusgitter(gebiet, zellen)
    grenze = f"{100 * NAHEZU_VOLLSTAENDIG:g} %"
    klassen = {
        0: ("#e1e6eb", "0 · Kein Treffer, vollständig ausgewertet"),
        1: ("#46b5ce", f"1 · Teilweise überlagert, unter {grenze}"),
        2: ("#174a83", f"2 · Überlagerung ab {grenze}"),
        3: ("#e9ad50", "3 · Kein Treffer, Beobachtung lückenhaft"),
    }
    a, b = TIEFENGRENZEN_M
    baender = {
        "exponiert_p": "Potenziell exponierte Personen",
        "h1_p": f"Personen bis einschließlich {a:g} m Tiefe",
        "h2_p": f"Personen über {a:g} bis einschließlich {b:g} m Tiefe",
        "h3_p": f"Personen über {b:g} m Tiefe",
        "tiefe_fehlend_p": "Personen auf Kandidatenflächen ohne Tiefenschätzung",
        "exponiert_gemeinsam_p": "Personen auf der an allen Terminen auswertbaren Fläche",
    }
    # Für alle Aufnahmen gilt dieselbe Farbskala wie in der PNG-Karte.
    maximum = max(1, max(z["exponiert_p"] or 0 for tag in tageswerte.values() for z in tag))
    jemals_beobachtet = np.zeros(len(zellen), dtype=bool)
    for datum, zeilen in tageswerte.items():
        pfad = AUSGABE / f"{lauf}_flaechenklasse_{datum}.tif"
        with rasterio.open(pfad, "w", **profil, count=1, dtype="uint8", nodata=255) as tif:
            bild = np.full((tif.height, tif.width), 255, dtype="uint8")
            for position, zeile in zip(index, zeilen):
                bild[position] = zeile["flaechenklasse"]
            tif.write(bild, 1)
            tif.set_band_description(1, "Kandidatenüberlagerung im Zellteil innerhalb der AOI")
            palette = {nr: tuple(bytes.fromhex(farbe[1:])) for nr, (farbe, _) in klassen.items()}
            tif.write_colormap(1, palette)
            tif.update_tags(1, klassen=json.dumps(klassen, ensure_ascii=False))
        qgis_stil(pfad, klassen=klassen)

        pfad = AUSGABE / f"{lauf}_personen_{datum}.tif"
        beobachtet = np.array([z["beobachtet_m2"] > TOLERANZ for z in zeilen])
        jemals_beobachtet |= beobachtet
        personen_raster(pfad, profil, index, zeilen, beobachtet, baender, maximum)

    vergleich = {}
    if len(tageswerte) > 1:
        vergleich = {
            "mittel_aufnahmetermine_gemeinsam_p": "Mittel der Termine auf gemeinsamer Fläche",
            "max_aufnahmetermin_gemeinsam_p": "Maximum je Zelle auf gemeinsamer Fläche",
            "mindestens_einmal_exponiert_p": "Mindestens einmal exponiert, räumliche Vereinigung",
        }
        pfad = AUSGABE / f"{lauf}_zeitvergleich.tif"
        personen_raster(pfad, profil, index, zeitvergleich, jemals_beobachtet, vergleich, maximum)

    return {"kbs": ZENSUS_KBS, "pixel_m": 100, "klassen": klassen, "nodata_klasse": 255,
            "personen_baender": baender, "zeitvergleich_baender": vergleich, "nodata_personen": -9999,
            "randzellen": "Ganzer Rasterpixel, Berechnung nur für den Zellteil im Gebiet."}


def speichern(gebiet, zellen, tageswerte, zeitvergleich, info):
    AUSGABE.mkdir(parents=True, exist_ok=True)
    # Ein Zeitstempel im Namen hält die Läufe in einem einzigen Ergebnisordner auseinander.
    lauf = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")

    geometrien = [transform_geom(ZENSUS_KBS, "EPSG:4326", mapping(z)) for _, _, z in zellen]
    bilanzen = []
    for datum, zeilen in tageswerte.items():
        name = AUSGABE / f"{lauf}_zensus_exposition_{datum}"
        tabelle_speichern(name, zeilen, geometrien)
        bilanz = tagesbilanz(datum, zeilen)
        bilanzen.append(bilanz)
        if bilanz["exponiert_p"] is None:
            print(datum, "– keine gültigen Bevölkerungsangaben")
        else:
            print(f"{datum} | potenziell exponiert {bilanz['exponiert_p']:.2f} Personen | "
                  f"ohne auswertbare B-Maske {bilanz['unbeobachtet_p']:.2f} Personen")
    tabelle_speichern(AUSGABE / f"{lauf}_kennzahlen_termine", bilanzen)
    tabelle_speichern(AUSGABE / f"{lauf}_zeitvergleich_zellen", zeitvergleich, geometrien)
    if QGIS_RASTER:
        info["qgis_raster"] = qgis_export(lauf, gebiet, zellen, tageswerte, zeitvergleich)

    # Das Gebietsmaximum ist die größte Tagessumme. Zellmaxima können an anderen Tagen liegen.
    tagessummen = [b["exponiert_gemeinsam_p"] for b in bilanzen if b["exponiert_gemeinsam_p"] is not None]
    info["zusammenfassung"] = {
        "mindestens_einmal_exponiert_p": summe(zeitvergleich, "mindestens_einmal_exponiert_p"),
        "mittel_aufnahmetermine_gemeinsam_p": summe(zeitvergleich, "mittel_aufnahmetermine_gemeinsam_p"),
        "max_eines_aufnahmetermins_gemeinsam_p": max(tagessummen, default=None),
    }
    info["erstellt_utc"] = lauf
    info["methode"] = "Einwohner der ganzen Zelle × Kandidatenfläche im Gebiet in m² / 10000"
    info["software"] = {"python": sys.version.split()[0], "numpy": np.__version__,
                        "rasterio": rasterio.__version__, "shapely": shapely.__version__}
    info["aoi_km2"] = gebiet.area / 1e6
    info["tiefengrenzen_m"] = TIEFENGRENZEN_M
    info["nahezu_vollstaendig_ab"] = NAHEZU_VOLLSTAENDIG
    info["vortragskarten"] = VORTRAG
    info["kartenhinweis"] = ("Kandidaten und Tiefen im ursprünglichen Raster von Skript 6. "
                             "Personenschätzungen beziehen sich auf das Zensusgitter. "
                             "Kreise markieren Zellen, keine Wohnadressen.")
    info["sha256"] = {str(p): pruefsumme(p) for p in (ZENSUS_CSV, AOI_DATEI, Path(__file__))}
    text = json.dumps(info, indent=2, ensure_ascii=False, allow_nan=False)
    (AUSGABE / f"{lauf}_protokoll.json").write_text(text, encoding="utf-8")
    print("Ergebnisse in", AUSGABE)
    if GRAFIKEN:
        grafiken(lauf, gebiet, zellen, tageswerte, bilanzen)
    return lauf, bilanzen
# endregion


# region 7. Karte je Termin und zwei Diagramme für den Vergleich

def grafiken(lauf, gebiet, zellen, tageswerte, bilanzen):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Patch
    from shapely.plotting import patch_from_polygon

    # Alle Karten haben dieselbe Farbskala. Grau und Schraffur zeigen Datenlücken.
    max_wert = max(z["exponiert_p"] or 0 for tag in tageswerte.values() for z in tag)
    polygone = [patch_from_polygon(zelle) for _, _, zelle in zellen]
    for datum, zeilen in tageswerte.items():
        fig, ax = plt.subplots(figsize=(10, 7), layout="constrained")
        farben = plt.get_cmap("Blues").with_extremes(bad="silver")
        karte = PatchCollection(polygone, cmap=farben, edgecolor="grey", linewidth=0.15)
        werte = [z["exponiert_p"] if z["beobachtet_m2"] > TOLERANZ else None for z in zeilen]
        karte.set_array(np.array(werte, dtype=float))
        karte.set_clim(0, max(1, max_wert))
        ax.add_collection(karte)
        luecken = [p for p, z in zip(polygone, zeilen) if z["unbeobachtet_m2"] > TOLERANZ]
        ax.add_collection(PatchCollection(luecken, facecolor="none", edgecolor="grey", hatch="///", linewidth=0))
        ax.add_patch(patch_from_polygon(gebiet, fill=False, linewidth=1))
        ax.autoscale_view()
        ax.set_aspect("equal")
        ax.set_axis_off()
        ax.set_title(f"Potenzielle Exposition der Wohnbevölkerung am {datum}")
        fig.colorbar(karte, ax=ax, label="Modellierte Personen pro Zensuszelle")
        ax.legend(handles=[Patch(facecolor="silver", label="Wert fehlt"),
                           Patch(fill=False, hatch="///", label="B-Maske lückenhaft")],
                  loc="upper center", bbox_to_anchor=(0.5, 0), ncol=2)
        fig.savefig(AUSGABE / f"{lauf}_karte_exposition_{datum}.png", dpi=180)
        plt.close(fig)

    daten = list(tageswerte)
    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    unten = np.zeros(len(daten))
    a, b = TIEFENGRENZEN_M
    namen = [f"bis {a:g} m", f"über {a:g} bis {b:g} m", f"über {b:g} m"]
    for nr, farbe in enumerate(["#88c7df", "#3182bd", "#094568"], 1):
        gesamt = np.array([tag[f"h{nr}_p"] for tag in bilanzen], dtype=float)
        rand = np.array([tag[f"h{nr}_rand_p"] for tag in bilanzen], dtype=float)
        ax.bar(daten, gesamt, bottom=unten, color=farbe, label=namen[nr-1].replace(".", ","))
        ax.bar(daten, gesamt-rand, bottom=unten+rand, color="none", hatch="///", edgecolor="grey", linewidth=0)
        unten += gesamt
    fehlend = np.array([tag["tiefe_fehlend_p"] for tag in bilanzen], dtype=float)
    ax.bar(daten, fehlend, bottom=unten, color="silver", label="Tiefe fehlt")
    ax.set(title="Exposition nach modellierter Wassertiefe", ylabel="Potenziell exponierte Personen")
    legende, _ = ax.get_legend_handles_labels()
    legende.append(Patch(fill=False, hatch="///", label="Ersatz- oder Mindestwert"))
    ax.legend(handles=legende, loc="upper left", bbox_to_anchor=(1, 1))
    fig.savefig(AUSGABE / f"{lauf}_exposition_tiefenklassen.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
    ax.plot(daten, [tag["exponiert_p"] for tag in bilanzen], "o--", label="Je Termin auswertbar")
    ax.plot(daten, [tag["exponiert_gemeinsam_p"] for tag in bilanzen], "s-", label="An allen Terminen auswertbar")
    ax.set(title="Exposition an den Aufnahmeterminen", ylabel="Potenziell exponierte Personen", ylim=(0, None))
    ax.legend()
    fig.savefig(AUSGABE / f"{lauf}_exposition_termine.png", dpi=180)
    plt.close(fig)
# endregion


# region 8. Vortragskarten für die Helmeaue

# Die Ortspunkte dienen nur der Orientierung. Quelle: GeoNames, DE.zip, CC BY 4.0
# https://download.geonames.org/export/dump/ – Auswahl mit eigenen Textabständen
ORTE = [
    # Name, Länge, Breite, Abstand der Beschriftung zur Ortsmitte in Punkten
    ("Nordhausen", 10.79570, 51.50180, 5, 10),
    ("Rottleberode", 10.94658, 51.51636, 10, -5),
    ("Windehausen", 10.87303, 51.46577, -28, 12),
    ("Heringen", 10.87612, 51.44705, -43, -11),
    ("Görsbach", 10.93706, 51.46224, -23, 12),
    ("Berga", 11.00710, 51.45561, -14, 12),
    ("Roßla", 11.07576, 51.46331, 4, 12),
    ("Kelbra", 11.04143, 51.43528, 6, -12),
    ("Auleben", 10.92968, 51.42640, -26, -12),
    ("Badra", 10.97427, 51.40693, 4, -7),
]
BLAU = "#007d9b"
ORANGE = "#c84c1b"
DUNKEL = "#15374a"
GRAU = "#506978"
ZENSUS_FARBE = "#c98349"
TIEFEN_FARBEN = ["#6bc8d4", "#237baf", "#163e77", "#dc9143"]
PUNKTSTUFEN = [
    # Untergrenze, Obergrenze, Symbolfläche in Punkt², Farbe, Beschriftung
    (0, 1, 21, "#e79b24", "unter 1"),
    (1, 5, 65, "#dc5523", "1 bis unter 5"),
    (5, np.inf, 160, "#a32345", "ab 5 Personen"),
]


def tiefenkarte(maske, tiefe):
    # Die Wassertiefe wird nur innerhalb der B-Kandidaten klassifiziert.
    # Fehlende Tiefe innerhalb einer Kandidatenfläche erhält eine eigene Farbe.
    a, b = TIEFENGRENZEN_M
    wasser = maske == 1
    klassen = np.full(maske.shape, 255, dtype="uint8")
    klassen[maske == 0] = 0
    klassen[wasser & (tiefe <= a)] = 1
    klassen[wasser & (tiefe > a) & (tiefe <= b)] = 2
    klassen[wasser & (tiefe > b)] = 3
    klassen[wasser & ~np.isfinite(tiefe)] = 4
    namen = [f"bis {a:g} m", f"über {a:g} bis {b:g} m", f"über {b:g} m", "Tiefe fehlt"]
    return klassen, [name.replace(".", ",") for name in namen]


def themenraster(pfad, profil, bild, legende, durchsichtig=(0,)):
    # In der Distanzkarte bleibt Klasse 0 (B-Kandidaten) sichtbar.
    with rasterio.open(pfad, "w", **profil, count=1, dtype="uint8", nodata=255) as tif:
        tif.write(bild, 1)
        farben = {nr: tuple(bytes.fromhex(farbe[1:])) for nr, (farbe, _) in legende.items()}
        tif.write_colormap(1, farben)
        tif.update_tags(1, legende=json.dumps(legende, ensure_ascii=False))
    qgis_stil(pfad, klassen=legende, durchsichtig=durchsichtig)


def zellpunkte_speichern(pfad, zellen, zeilen):
    # In der Übersicht wären die 100-m-Zellen kaum erkennbar. Ein Punkt pro
    # Zelle zeigt daher dieselbe flächengewichtete Exposition wie die Grafik.
    punkte = []
    for (_, _, zelle), z in zip(zellen, zeilen):
        wert = z["exponiert_p"] or 0
        if wert > 0 and z["flut_m2"] > TOLERANZ:
            punkt = transform_geom(ZENSUS_KBS, "EPSG:4326", mapping(zelle.representative_point()))
            stufe = next(name for a, b, _, _, name in PUNKTSTUFEN if a <= wert < b)
            punkte.append({"type": "Feature", "geometry": punkt, "properties": dict(z, stufe=stufe)})
    if not punkte:
        return
    daten = {"type": "FeatureCollection", "features": punkte}
    pfad.write_text(json.dumps(daten, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    # In der gleichnamigen QML-Datei stehen die drei Symbolgrößen für QGIS.
    stil = XML.Element("qgis", version="3.34.0", styleCategories="Symbology")
    zeichner = XML.SubElement(stil, "renderer-v2", type="categorizedSymbol", attr="stufe")
    kategorien = XML.SubElement(zeichner, "categories")
    symbole = XML.SubElement(zeichner, "symbols")
    for nr, (_, _, groesse, farbe, name) in enumerate(PUNKTSTUFEN):
        XML.SubElement(kategorien, "category", value=name, label=name, symbol=str(nr), render="true")
        symbol = XML.SubElement(symbole, "symbol", type="marker", name=str(nr), alpha="1")
        ebene = XML.SubElement(symbol, "layer", {"class": "SimpleMarker", "enabled": "1"})
        rgb = ",".join(str(w) for w in bytes.fromhex(farbe[1:]))
        stilwerte = {"name": "circle", "color": rgb + ",255", "size": str(math.sqrt(groesse)*.43),
                     "outline_color": "255,255,255,255", "outline_width": "0.2"}
        for key, wert in stilwerte.items():
            XML.SubElement(ebene, "prop", k=key, v=wert)
    XML.ElementTree(stil).write(pfad.with_suffix(".qml"), encoding="utf-8", xml_declaration=True)


def vortragskarten(lauf, gebiet, zellen, tageswerte, bilanzen, termine, raster):
    from rasterio.features import geometry_mask
    from rasterio.transform import array_bounds

    # Für die Karten hole ich die Vektordaten ins Koordinatensystem der B-Maske.
    # Die Messwerte und die in Abschnitt 5 berechneten Flächen bleiben unverändert.
    crs, lage, hoehe, breite = raster
    grenze = shape(transform_geom(ZENSUS_KBS, crs, mapping(gebiet)))
    innen = geometry_mask([mapping(grenze)], (hoehe, breite), lage, invert=True)
    links, unten, rechts, oben = array_bounds(hoehe, breite, lage)
    ausschnitt = (links, rechts, unten, oben)
    profil = dict(driver="GTiff", width=breite, height=hoehe, crs=crs, transform=lage, compress="deflate")

    if QGIS_RASTER:
        # Für Karte 1 lege ich die B-Maske in QGIS über diese Wohnzellen.
        gitter, index = zensusgitter(gebiet, zellen)
        wohnzellen = np.full((gitter["height"], gitter["width"]), 255, dtype="uint8")
        for position, (_, einwohner, _) in zip(index, zellen):
            if einwohner is not None:
                wohnzellen[position] = int(einwohner > 0)
        themenraster(AUSGABE / f"{lauf}_01_wohnzellen_2022.tif", gitter, wohnzellen,
                     {0: ("#ffffff", "0 Einwohner"), 1: (ZENSUS_FARBE, "Zensuszelle mit Wohnbevölkerung")})

    if VORTRAG:
        from matplotlib.backends.backend_pdf import PdfPages
        import matplotlib.pyplot as plt
        formen = transform_geom(ZENSUS_KBS, crs, [mapping(zelle) for _, _, zelle in zellen])
        polygone = [shape(form) for form in formen]

    for bilanz in bilanzen:
        datum = bilanz["datum"]
        maske = np.where(innen, termine[datum]["maske"], 255).astype("uint8")
        klassen, namen = tiefenkarte(maske, termine[datum]["tiefe"])
        if QGIS_RASTER:
            themenraster(AUSGABE / f"{lauf}_01_kandidaten_{datum}.tif", profil, maske,
                         {0: ("#ffffff", "Kein Treffer"), 1: (BLAU, "Hochwasserkandidat")})
            if NAEHE:
                zonen = np.where(innen, termine[datum]["zonen"], 255).astype("uint8")
                themenraster(AUSGABE / f"{lauf}_04_distanz_{datum}.tif", profil, zonen,
                             {0: (BLAU, "B-Kandidat"), 1: ("#e5883c", "über 0 bis 50 m"),
                              2: ("#eed280", "über 50 bis 100 m"), 3: ("#e4e8e8", "über 100 m")}, durchsichtig=(3,))
            legende = {0: ("#ffffff", "Kein Treffer")}
            for nr, name in enumerate(namen, 1):
                legende[nr] = (TIEFEN_FARBEN[nr-1], name)
            themenraster(AUSGABE / f"{lauf}_02_tiefenklassen_{datum}.tif", profil, klassen, legende)
            zellpunkte_speichern(AUSGABE / f"{lauf}_03_expositionspunkte_{datum}.geojson",
                                 zellen, tageswerte[datum])

        if VORTRAG:
            with PdfPages(AUSGABE / f"{lauf}_Vortrag_{datum}.pdf") as pdf:
                for nr, thema in enumerate(["Uebersicht", "Wassertiefe", "Exposition"], 1):
                    fig = vortragsbild(nr, bilanz, tageswerte[datum], polygone, crs, grenze,
                                       maske, klassen, ausschnitt, namen, abs(lage.a * lage.e))
                    fig.savefig(AUSGABE / f"{lauf}_{nr:02}_{thema}_{datum}.png", dpi=160)
                    pdf.savefig(fig, dpi=180)
                    plt.close(fig)
            print(f"Vortragskarten für {datum} als PNG und PDF gespeichert.")


def zahl(wert, stellen=1):
    if wert is None:
        return "k. A."
    return f"{wert:,.{stellen}f}".replace(",", " ").replace(".", ",")


def orientierung(ax, crs):
    # Maßstab in den Meterkoordinaten der Karte. Der Pfeil zeigt Gitternord.
    import matplotlib.patheffects as effekte

    links, rechts = ax.get_xlim()
    unten, oben = ax.get_ylim()
    breite, hoehe = rechts - links, oben - unten
    rand = [effekte.withStroke(linewidth=2.8, foreground="white")]
    for name, lon, lat, dx, dy in ORTE:
        ost, nord = transform("EPSG:4326", crs, [lon], [lat])
        x, y = ost[0], nord[0]
        if links < x < rechts and unten < y < oben:
            ax.plot(x, y, "o", ms=3, color=DUNKEL, mec="white", mew=0.6, zorder=5)
            ax.annotate(name, (x, y), (dx, dy), textcoords="offset points", va="center",
                        fontsize=9, color=DUNKEL, path_effects=rand, zorder=6)

    laenge = max((m for m in [1, 5, 10, 50, 100, 500, 1000, 2000, 5000] if m < breite/5), default=1)
    x, y = links + 0.035*breite, unten + 0.047*hoehe
    ax.plot([x, x+laenge], [y, y], color=DUNKEL, lw=2, marker="|", ms=8, path_effects=rand, zorder=7)
    text = f"{laenge/1000:g} km" if laenge >= 1000 else f"{laenge} m"
    ax.text(x + laenge/2, y + 0.017*hoehe, text, ha="center", fontsize=9, color=DUNKEL,
            path_effects=rand, zorder=7)
    ax.annotate("N", xy=(.96, .95), xytext=(.96, .86), xycoords="axes fraction",
                ha="center", color=DUNKEL, weight="bold", path_effects=rand, zorder=7,
                arrowprops=dict(arrowstyle="-|>", color=DUNKEL, lw=1.5))


def wohnzellen_zeichnen(ax, polygone, zeilen, nr):
    from matplotlib.collections import PatchCollection
    from shapely.plotting import patch_from_polygon

    # Auf der Übersicht bleiben die 100-m-Zellen orange, auf der Expositionskarte
    # rücken sie in den Hintergrund. Nur Zellen mit Wohnbevölkerung sind sichtbar.
    flaechen, farben = [], []
    for polygon, z in zip(polygone, zeilen):
        if (z["einwohner_zelle"] or 0) > 0:
            flaechen.append(patch_from_polygon(polygon))
            farbe = "#a9bec6" if z["unbeobachtet_m2"] <= TOLERANZ else "#d7dfe1"
            farben.append(ZENSUS_FARBE if nr == 1 else farbe)
    ax.add_collection(PatchCollection(flaechen, facecolor=farben, edgecolor="#ffffff",
                                      linewidth=.12, zorder=2))


def expositionspunkte(ax, polygone, zeilen):
    # Die Kreise markieren die jeweiligen Zellen und keine einzelnen Wohnhäuser.
    from matplotlib.lines import Line2D

    positiv = [(z["exponiert_p"], p.representative_point()) for p, z in zip(polygone, zeilen)
               if z["flut_m2"] > TOLERANZ and (z["exponiert_p"] or 0) > 0]
    zeichen = []
    for unten, oben, groesse, farbe, name in PUNKTSTUFEN:
        punkte = [p for wert, p in positiv if unten <= wert < oben]
        ax.scatter([p.x for p in punkte], [p.y for p in punkte], s=groesse,
                   c=farbe, edgecolors="white", linewidths=.6, zorder=4)
        zeichen.append(Line2D([], [], marker="o", markersize=math.sqrt(groesse),
                              color=farbe, linestyle="none", label=name))
    if positiv:
        wert, punkt = max(positiv, key=lambda paar: paar[0])
        x, y = ax.transAxes.inverted().transform(ax.transData.transform((punkt.x, punkt.y)))
        ax.annotate(f"Maximum   {zahl(wert, 2)}", (punkt.x, punkt.y),
                    xytext=(-35 if x > .5 else 35, -45 if y > .29 else 45),
                    textcoords="offset points", ha="right" if x > .5 else "left",
                    fontsize=11, color="white", weight="bold", zorder=8,
                    bbox=dict(boxstyle="round,pad=.42", fc="#922040", ec="white"),
                    arrowprops=dict(arrowstyle="-", color="#922040", lw=1.2, shrinkB=7))
    return zeichen


def vortragsbild(nr, bilanz, zeilen, polygone, crs, grenze, maske, klassen, ausschnitt, namen, pixel_m2):
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch, Rectangle
    from matplotlib.lines import Line2D
    from shapely.plotting import patch_from_polygon

    # Alle drei Abbildungen nutzen denselben Maßstab und denselben Ausschnitt.
    fig = plt.figure(figsize=(16, 9), facecolor="white")
    ax = fig.add_axes([.035, .165, .62, .68], facecolor="#f5f7f6")
    ax.set(xticks=[], yticks=[], aspect="equal")
    for rahmen in ax.spines.values():
        rahmen.set_color("#d2dee0")
    links, unten, rechts, oben = grenze.bounds if grenze is not None else shapely.total_bounds(polygone)
    rand = (rechts - links) * .012
    ax.set_xlim(links-rand, rechts+rand)
    ax.set_ylim(unten-rand, oben+rand)

    def text(x, y, inhalt, groesse=13, farbe=DUNKEL, fett=False, rechts=False):
        fig.text(x, y, inhalt, color=farbe, fontsize=groesse, weight="bold" if fett else "normal",
                 ha="right" if rechts else "left", va="center", linespacing=1.4)

    datum = datetime.strptime(bilanz["datum"], "%Y-%m-%d").strftime("%d.%m.%Y")
    titel = ["Hochwasserkandidaten und bewohnte Zensuszellen",
             "Modellierte Wassertiefe auf den Kandidatenflächen",
             "Potenziell exponierte Wohnbevölkerung"]
    text(.04, .946, "GEO402     /     HELMEAUE      •      WINTERHOCHWASSER 2023/24", 11, BLAU, True)
    text(.96, .946, f"{datum}      /      {nr:02} von 03", 12, GRAU, True, True)
    text(.04, .888, titel[nr-1], 25, DUNKEL, True)

    # Die Karten 1 und 2 beruhen auf den Pixeln des Originalrasters.
    # NoData ist hellgrau. Beobachtete Pixel ohne Treffer bleiben weiß.
    luecke = "#e2e8e9"
    if nr in (1, 2):
        hintergrund = np.where(maske == 255, 1, 0)
        ax.imshow(hintergrund, extent=ausschnitt, interpolation="nearest",
                  cmap=ListedColormap(["#ffffff", luecke]), vmin=0, vmax=1, zorder=1)
    if nr in (1, 3):
        wohnzellen_zeichnen(ax, polygone, zeilen, nr)
    if nr in (1, 2):
        bild = maske if nr == 1 else klassen
        farben = [BLAU] if nr == 1 else TIEFEN_FARBEN
        sichtbar = np.ma.masked_where(maske != 1, bild)
        ax.imshow(sichtbar, extent=ausschnitt, interpolation="nearest", cmap=ListedColormap(farben),
                  vmin=.5, vmax=len(farben)+.5, zorder=3)
        legende = [Patch(color=luecke, label="B-Maske ohne Daten")]
        if nr == 1:
            legende = [Patch(color=ZENSUS_FARBE, label="Bewohnte Zelle"),
                       Patch(color=BLAU, label="Hochwasserkandidat")] + legende
        else:
            legende = [Patch(color=c, label=n) for c, n in zip(farben, namen)] + legende
    else:
        legende = [Patch(color="#a9bec6", label="Wohnzelle"),
                   Patch(color="#d7dfe1", label="B-Maske lückenhaft")]
        legende += expositionspunkte(ax, polygone, zeilen)
    if grenze is not None:
        ax.add_patch(patch_from_polygon(grenze, fill=False, edgecolor="#7e959d", linewidth=.7, zorder=4))
    orientierung(ax, crs)
    fig.legend(handles=legende, ncol=len(legende), loc="center", bbox_to_anchor=(.345, .116),
               frameon=False, labelcolor=DUNKEL, fontsize=10.4, columnspacing=1.2,
               handlelength=1, handletextpad=.45)

    # Die rechte Spalte erklärt die Abbildung direkt mit Zahlen des jeweiligen Tages.
    x = .684
    beruehrt = sum(z["flut_m2"] > TOLERANZ and (z["einwohner_zelle"] or 0) > 0 for z in zeilen)
    if nr == 1:
        flaeche = np.count_nonzero(maske == 1) * pixel_m2 / 1e6
        bewohnt = sum((z["einwohner_zelle"] or 0) > 0 for z in zeilen)
        text(x, .798, f"{zahl(flaeche, 2)} km²", 36, BLAU, True)
        text(x, .732, "Kandidatenfläche im B-Raster", 14, DUNKEL, True)
        text(x, .635, "Wo überschneiden sich die Flächen?", 13, DUNKEL, True)
        text(x, .549, f"{zahl(beruehrt, 0)} von {zahl(bewohnt, 0)} bewohnten Zellen\nschneiden die Kandidatenfläche.", 14)
        text(x, .424, "Kartengrundlage", 13, DUNKEL, True)
        text(x, .339, "Die B-Maske zeigt mögliche Überflutungen.\nDas 100-m-Gitter zeigt, wo 2022 Menschen\nwohnten. Ihre Adressen sind unbekannt.", 12, GRAU)
        text(x, .182, "Graue Bereiche wurden ausgeschlossen\noder konnten nicht ausgewertet werden.", 12, GRAU)

    if nr in (2, 3):
        if nr == 2:
            werte = [np.count_nonzero(klassen == i) * pixel_m2 / 1e6 for i in range(1, 5)]
            text(x, .798, f"{zahl(sum(werte[:3]), 2)} km²", 36, BLAU, True)
            text(x, .732, "mit geschätzter Wassertiefe", 14, DUNKEL, True)
            einheit = "Fläche in km²"
        else:
            werte = [bilanz[key] for key in ("h1_p", "h2_p", "h3_p", "tiefe_fehlend_p")]
            gesamt = bilanz["exponiert_p"]
            text(x, .798, zahl(gesamt, 2), 36, ORANGE, True)
            text(x, .732, "Personen im Flächenmodell", 14, DUNKEL, True)
            einheit = "Personen"
        text(x, .645, "Wassertiefe", 12, GRAU, True)
        text(.96, .645, einheit, 12, GRAU, True, True)
        maximum = max([v or 0 for v in werte] + [1e-10])
        for i, (name, wert, farbe) in enumerate(zip(namen, werte, TIEFEN_FARBEN)):
            y = .594 - .078*i
            text(x, y, name, 12)
            text(.96, y, zahl(wert, 3 if nr == 2 else 2), 12, DUNKEL, True, True)
            fig.add_artist(Rectangle((x, y-.032), .276, .013, color="#eef2f3", lw=0))
            fig.add_artist(Rectangle((x, y-.032), .276*(wert or 0)/maximum, .013, color=farbe, lw=0))
            if nr == 3 and i < 3 and wert:
                randwert = bilanz[f"h{i+1}_rand_p"] or 0
                fig.add_artist(Rectangle((x+.276*randwert/maximum, y-.032), .276*(wert-randwert)/maximum,
                                         .013, hatch="////", facecolor="none", edgecolor="white", lw=0))
        if nr == 2:
            text(x, .266, "Wie entsteht die Tiefe?", 13, DUNKEL, True)
            text(x, .184, "FLEXTH schätzt die Wasseroberfläche aus\nHöhen am Flutrand. Die Differenz zur\nGeländehöhe liefert die modellierte Tiefe.", 12, GRAU)
        else:
            anteil = 100 * (bilanz["tiefe_ersatz_mindest_p"] or 0) / gesamt if gesamt else None
            text(x, .271, f"{zahl(beruehrt, 0)} bewohnte Zellen mit Treffern", 13, DUNKEL, True)
            text(x, .192, "Schraffiert ist der Anteil mit Ersatz- oder\nMindestwerten für die Tiefe"
                 + (f" ({zahl(anteil)} %)." if anteil is not None else "."), 12, GRAU)

    fig.add_artist(Line2D([.04, .96], [.074, .074], color="#ccdadc", lw=.9))
    hinweise = ["Die Kandidaten sind Hinweise auf Überflutung.",
                "Die Tiefen sind Modellwerte. Die Klassen beschreiben keine Schäden.",
                "Einwohnerzahl × überlagerter Flächenanteil. Das Modell verteilt die Bewohner gleichmäßig in der Zelle."]
    text(.04, .041, hinweise[nr-1], 10.1, DUNKEL, True)
    quellen = ["Sentinel-1 · Zensus 2022", "Sentinel-1 · FLEXTH", "Sentinel-1 · FLEXTH · Zensus 2022"]
    text(.96, .041, quellen[nr-1] + "   |   Ortslagen © GeoNames.org (CC BY 4.0)", 9, GRAU, rechts=True)
    return fig
# endregion


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, rasterio.errors.RasterioError) as fehler:
        raise SystemExit(f"Bevölkerungsanalyse abgebrochen – {fehler}")
