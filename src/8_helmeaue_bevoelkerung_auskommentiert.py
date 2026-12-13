"""GEO402 | Helmeaue | 7. Potenziell exponierte Wohnbevölkerung

Nach dem FLEXTH-Lauf trage ich unten den zugehörigen Ordner ein.
Der Ablauf steht in main(). Für die eigentliche Berechnung sind die
Abschnitte 4 und 5 wichtig. Die Grafiken lassen sich oben abschalten.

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
from pathlib import Path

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
from rasterio.transform import rowcol
from rasterio.warp import transform, transform_bounds, transform_geom
from shapely.geometry import box, mapping, shape
# endregion


# region 1. Eingaben aus dem Projekt und aus Skript 6

BASIS = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte")
ZENSUS_CSV = BASIS / "Inputs/Zensus2022_Bevoelkerungszahl/Zensus2022_Bevoelkerungszahl_100m-Gitter.csv"
AOI_DATEI = BASIS / "Inputs/Untersuchungsgebiet/untersuchungsgebiet_GEE.geojson"
AOI_KBS = "EPSG:4326"
FLEXTH = BASIS / "6_Helmeaue_Wassertiefe_FLEXTH/Wassertiefe_Ergebnisse"

# Jeder Termin hat einen eigenen Ergebnisordner. Die B-Maske steht im Protokoll.
# Bei den drei weiteren Terminen sind die Ordnernamen noch Platzhalter.
EREIGNISSE = [
    {
        "datum": "2024-01-06",
        "ordner": FLEXTH / "Helme_VV_20261122T223336831918Z_20240106_A117_51989_B_DSM_TEST_20261209T163657265004Z",
        # Nur bei verschobener B-Maske die nächste Zeile aktivieren.
        # "b_tif": BASIS / "Output/22.11.26_fin/Helme_VV_20261122T223336831918Z_20240106_A117_51989_B.tif",
    },
    # {"datum": "2023-12-25", "ordner": FLEXTH / "Ergebnis_20231225"},
    # {"datum": "2024-01-18", "ordner": FLEXTH / "Ergebnis_20240118"},
    # {"datum": "2024-01-30", "ordner": FLEXTH / "Ergebnis_20240130"},
]

AUSGABE = Path(__file__).resolve().parent / "Bevoelkerung_Ergebnisse"
GRAFIKEN = True
QGIS_RASTER = True    # GeoTIFFs und QGIS-Farbdarstellung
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

    speichern(gebiet, zellen, tageswerte, zeitvergleich, info)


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


def ereignisse_laden():
    termine = {}
    verwendete_masken = set()
    raster = None
    info = {"termine": [], "hinweise": []}
    for eintrag in sorted(EREIGNISSE, key=lambda e: e["datum"]):
        datum = eintrag["datum"]
        ordner = Path(eintrag["ordner"])
        protokoll = ordner / "protokoll.json"
        lauf = json.loads(protokoll.read_text(encoding="utf-8-sig"))
        b_pfad = Path(eintrag.get("b_tif") or lauf["kandidaten"])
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


# region 6. Tabellen und Geometrien für QGIS ausgeben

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
    info["sha256"] = {str(p): pruefsumme(p) for p in (ZENSUS_CSV, AOI_DATEI, Path(__file__))}
    text = json.dumps(info, indent=2, ensure_ascii=False, allow_nan=False)
    (AUSGABE / f"{lauf}_protokoll.json").write_text(text, encoding="utf-8")
    print("Ergebnisse in", AUSGABE)
    if GRAFIKEN:
        grafiken(lauf, gebiet, zellen, tageswerte, bilanzen)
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


if __name__ == "__main__":
    main()
