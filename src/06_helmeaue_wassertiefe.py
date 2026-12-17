"""GEO402 | Helmeaue | 06 – Wassertiefen aus B-Maske und DGM

python src/06_helmeaue_wassertiefe.py --pruefen
python src/06_helmeaue_wassertiefe.py

Ich nutze nur Methode A von FLEXTH. Die vier Aufnahmen bleiben getrennt.
Das Closing hilft bei der Randsuche. Die Ausgabe bleibt auf B = 1 begrenzt.
"""
# SPDX-License-Identifier: EUPL-1.2
# FLEXTH, Copyright (C) 2023 European Union. Betterle & Salamon (2024).
# https://doi.org/10.5194/nhess-24-2817-2024
# https://code.europa.eu/floods/floods-river/flexth
# Anpassung 17.12.2026 für GEO402. Nur IDW, keine Ausweitung, Berechnung
# im Speicher, Diagnoseklassen und vier Termine. Lizenz https://eupl.eu/1.2/en/

# region 1. Pfade und Einstellungen
import argparse
import csv
import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from importlib.util import find_spec
from pathlib import Path

# Auf meinem Windows-PC hat PostGIS eine andere PROJ-Datenbank.
paket = find_spec("rasterio")
if paket and paket.origin:
    proj = Path(paket.origin).parent / "proj_data"
    if (proj / "proj.db").is_file():
        os.environ["PROJ_DATA"] = os.environ["PROJ_LIB"] = str(proj)

import astropy
import cv2
import numpy as np
import rasterio
import scipy
from astropy.convolution import convolve
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT
from scipy.spatial import cKDTree

BASIS = Path(__file__).resolve().parents[1]  # Projektordner über src
INPUT = next((BASIS / n for n in ("input", "Inputs", "Input", "inputs")
              if (BASIS / n).is_dir()), BASIS / "input")
OUTPUT = BASIS / "output"
MASKEN = OUTPUT / "Hochwasserkandidaten"
# Ohne Laufverweis liegen die vier B-Dateien direkt im Maskenordner.
verweis = MASKEN / "letzter_lauf.txt"
if verweis.is_file():
    MASKEN = MASKEN / verweis.read_text(encoding="utf-8").strip()
DGM = INPUT / "Geländemodell/DGM_TH_ST_AOI_1m.tif"
AUSGABE = OUTPUT / "Wassertiefe"
TERMINE = {"2023-12-25": 51814, "2024-01-06": 51989,
           "2024-01-18": 52164, "2024-01-30": 52339}
VERTIKALBEZUG = "für beide Landesdatensätze noch zu prüfen"
EXTRAKARTEN = True       # Randpunkte, interne Maske, Wasserstand und Tiefe nur aus Status 1

# Einstellungen wie im bisherigen Lauf vom 06.01.
GEFAELLE = 0.1           # 10 % Gefälle am Rand
MIN_RAND = 10            # darunter Ersatz aus den Innenhöhen
NACHBARN = 200           # maximal 200 Randpunkte je Pixel
QUANTIL = 0.98
ZUSCHLAG_CM = 10.0
STAND = "a409e3ba14ba6833539f1a6f6076bdb865cd5207"
STATUS = {0: "kein Kandidat", 1: "randgestützt", 2: "Ersatz aus Innenhöhen",
          3: "Mindestwert", 4: "Ersatz und Mindestwert", 5: "DGM fehlt",
          6: "keine Schätzung", 255: "keine B-Beobachtung"}
# endregion


# region 2. Die vier B-Masken und das gemeinsame DGM einlesen
def b_maske(tag):
    muster = f"Helme_VV_*_{tag.replace('-', '')}_A117_{TERMINE[tag]}_B.tif"
    treffer = sorted(MASKEN.glob(muster))
    if len(treffer) != 1:
        raise ValueError(f"{tag} – genau eine Maske erwartet, {len(treffer)} gefunden in {MASKEN} für {muster}")
    pfad = treffer[0]
    with rasterio.open(pfad) as src:
        t = src.transform
        if (src.count != 1 or src.crs != rasterio.crs.CRS.from_epsg(25832)
                or (t.a, t.b, t.d, t.e) != (10, 0, 0, -10) or src.nodata in (0, 1)):
            raise ValueError(f"B-Export prüfen (10 m, EPSG:25832, 1 Band, 0/1 gültig) – {pfad}")
        bild = src.read(1)
        gueltig = (src.read_masks(1) > 0) & np.isfinite(bild) & (bild != 255)
        if not gueltig.any() or not np.isin(bild[gueltig], [0, 1]).all():
            raise ValueError(f"Keine gültige binäre B-Maske – {pfad}")
        profil = dict(crs=src.crs, transform=t, width=src.width, height=src.height)
    return pfad, profil, gueltig, gueltig & (bild == 1)


def dgm_laden(profil):
    # Die Geländehöhen rechne ich einmal auf das Gitter der B-Masken um.
    meta = DGM.with_suffix(".json")
    daten = json.loads(meta.read_text(encoding="utf-8-sig")) if meta.exists() else {}
    if "DSM_TEST" in DGM.name.upper() or daten.get("hoehenmodell_typ") == "DSM_TEST":
        raise ValueError("Für diese Auswertung ist ein Geländemodell erforderlich. DSM-Testdatei erkannt.")
    with rasterio.open(DGM) as src:
        if not src.crs or src.count != 1 or (src.units[0] or "").lower() not in ("", "m", "meter", "metre", "meters", "metres"):
            raise ValueError("Für dieses Projekt brauche ich ein einbandiges DGM mit CRS und Höhen in Metern.")
        with WarpedVRT(src, **profil, dtype="float32", nodata=np.nan,
                       resampling=Resampling.bilinear) as vrt:
            hoehe = vrt.read(1, masked=True).filled(np.nan)
        hoehe = (hoehe * src.scales[0] + src.offsets[0]).astype("float32")
        hoehe[~np.isfinite(hoehe)] = np.nan
        return hoehe, dict(pfad=str(DGM), crs=str(src.crs), pixel=list(src.res),
                           resampling="bilinear", einheit="m", vertikalbezug=daten.get("vertikalbezug", VERTIKALBEZUG),
                           quelle=daten.get("quelle", DGM.name), nodata=str(src.nodata),
                           band_scale=src.scales[0], band_offset=src.offsets[0])
# endregion


# region 3. FLEXTH – Randpunkte und Wasserstand je zusammenhängender Fläche
def randpunkte(flut, gueltig, dgm):
    # Unbekannte Flächen und der Bildrand dürfen keine Ufer vorgeben.
    fehlt = ~np.isfinite(dgm)
    sperre = (~gueltig | fehlt).astype("uint8")
    sperre[[0, -1], :] = 1
    sperre[:, [0, -1]] = 1
    quadrat = np.ones((3, 3), "uint8")
    kreuz = cv2.getStructuringElement(cv2.MORPH_CROSS, (3, 3))
    innen = cv2.morphologyEx((flut & ~fehlt).astype("uint8"), cv2.MORPH_CLOSE, kreuz, iterations=2)
    aussen = cv2.dilate(innen, quadrat)
    kern = cv2.erode(innen, kreuz)
    dy, dx = np.gradient(dgm, 10)
    steil = (np.sqrt(dy**2 + dx**2) > GEFAELLE).astype("uint8")

    # Wie bei FLEXTH behalte ich geeignete äußere Nachbarn für die Glättung.
    rand = (aussen > kern)
    for maske in (cv2.dilate(sperre, quadrat), steil):
        erweitert = cv2.dilate(maske, quadrat)
        erweitert[(maske == 0) & (innen == 0) & (aussen == 1)] = 0
        rand &= erweitert == 0
    glatt = convolve(dgm * rand, np.ones((5, 5), "uint8"), mask=~rand, preserve_nan=True)
    return innen, rand & (innen > kern), glatt


def wasserstand(innen, rand, glatt, dgm):
    # Jedes Flutgebiet bekommt nur Randpunkte aus seiner eigenen Fläche.
    anzahl, labels, _, _ = cv2.connectedComponentsWithStats(innen, connectivity=8)
    spiegel = np.full(dgm.shape, np.nan, "float32")
    ersatz = np.zeros(anzahl, bool)
    pixel = np.column_stack(np.nonzero(innen))
    ids = labels[tuple(pixel.T)]
    pixel = pixel[np.argsort(ids, kind="stable")]
    grenzen = np.cumsum(np.bincount(ids, minlength=anzahl))
    for nr in range(1, anzahl):
        punkte = pixel[grenzen[nr-1]:grenzen[nr]]
        ufer = punkte[rand[tuple(punkte.T)]]
        if len(ufer) < MIN_RAND:
            ersatz[nr] = True
            spiegel[tuple(punkte.T)] = np.nanquantile(dgm[tuple(punkte.T)], QUANTIL)
            continue

        # IDW – nähere Randhöhen bekommen mehr Gewicht. Blöcke sparen RAM.
        # Bei sehr langen Rändern begrenzt FLEXTH die Anzahl der Stützpunkte.
        ufer = ufer[::max(1, round(len(ufer) / 100_000))]
        hoehen = glatt[tuple(ufer.T)]
        baum = cKDTree(ufer)
        for start in range(0, len(punkte), 10_000):
            teil = punkte[start:start + 10_000]
            abstand, index = baum.query(teil, k=NACHBARN)
            abstand = abstand[:, :len(ufer)].astype("float32")
            abstand[abstand == 0] = 1
            gewichte = 1 / abstand
            werte = hoehen[index[:, :len(ufer)]] * gewichte
            spiegel[tuple(teil.T)] = werte.sum(axis=1) / gewichte.sum(axis=1)
    return spiegel, ersatz[labels]
# endregion


# region 4. Tiefe in Metern und Herkunft der Schätzung
def berechnen(flut, gueltig, dgm):
    innen, rand, glatt = randpunkte(flut, gueltig, dgm)
    spiegel, ersatz = wasserstand(innen, rand, glatt, dgm)
    roh = spiegel - dgm
    ok = flut & np.isfinite(roh)
    # Der bisherige FLEXTH-Lauf addiert 10 cm auch bei positiver Rohtiefe.
    tiefe = np.full(dgm.shape, np.nan, "float32")
    tiefe[ok] = (np.maximum(roh[ok], 0) * 100 + ZUSCHLAG_CM) / 100
    status = np.where(gueltig, 0, 255).astype("uint8")
    status[flut] = 6
    status[flut & ~np.isfinite(dgm)] = 5
    status[ok] = 1 + ersatz[ok].astype("uint8") + 2 * (roh[ok] <= 0)
    intern = np.where(gueltig, 0, 255).astype("uint8")
    intern[flut] = 1
    extra = (innen == 1) & ~flut
    intern[extra & gueltig] = 2
    intern[extra & ~gueltig] = 3
    intern[status == 5] = 4
    return tiefe, status, intern, rand, np.where(ok, spiegel, np.nan)


def kennzahlen(tag, flut, tiefe, status, intern):
    def km2(maske):
        return np.count_nonzero(maske) / 10_000  # 10 m × 10 m je Pixel
    werte = tiefe[np.isfinite(tiefe)]
    return dict(datum=tag, B_kandidaten_km2=km2(flut),
                mit_tiefenschaetzung_km2=km2(np.isfinite(tiefe)),
                ohne_tiefenschaetzung_km2=km2(flut & ~np.isfinite(tiefe)),
                randgestuetzt_ohne_ersatz_km2=km2(status == 1),
                innenhoehen_ersatz_km2=km2(np.isin(status, [2, 4])),
                mindestwertfaelle_km2=km2(np.isin(status, [3, 4])),
                ersatz_oder_mindestwert_km2=km2(np.isin(status, [2, 3, 4])),
                tiefe_mittel_m=float(werte.mean()) if werte.size else None,
                tiefe_median_m=float(np.median(werte)) if werte.size else None,
                tiefe_p95_m=float(np.quantile(werte, .95)) if werte.size else None,
                tiefe_max_m=float(werte.max()) if werte.size else None,
                zuschlag_m=ZUSCHLAG_CM / 100, closing_zusatzflaeche_km2=km2(np.isin(intern, [2, 3])))
# endregion


# region 5. GeoTIFFs, Kennzahlen und Protokoll
def tif(pfad, bild, profil, legende=None):
    klasse = bild.dtype == np.uint8
    leer = 255 if klasse else -9999.0
    with rasterio.open(pfad, "w", **profil, driver="GTiff", count=1, compress="deflate",
                       dtype="uint8" if klasse else "float32", nodata=leer) as dst:
        dst.write(np.where(np.isfinite(bild), bild, leer).astype(dst.dtypes[0]), 1)
        dst.set_band_description(1, pfad.stem)
        dst.update_tags(einheit="Klasse" if klasse else "m", legende=json.dumps(legende or {}, ensure_ascii=False))
        if legende == STATUS:
            dst.write_colormap(1, {0:(235,235,235), 1:(25,135,90), 2:(240,180,55), 3:(225,90,35),
                                   4:(160,45,150), 5:(75,75,75), 6:(220,20,30), 255:(0,0,0,0)})


def pruefsumme(pfad):
    h = hashlib.sha256()
    with pfad.open("rb") as datei:
        for block in iter(lambda: datei.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def tabelle(pfad, zeilen):
    with pfad.open("w", encoding="utf-8-sig", newline="") as datei:
        csv_out = csv.DictWriter(datei, fieldnames=zeilen[0].keys(), delimiter=";")
        csv_out.writeheader()
        for zeile in zeilen:
            csv_out.writerow({k: str(v).replace(".", ",") if isinstance(v, float) else v for k, v in zeile.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pruefen", action="store_true", help="Nur Eingaben prüfen, keine Ausgabe schreiben")
    args = parser.parse_args()
    masken = {}
    profil = None
    for tag in TERMINE:
        pfad, gitter, gueltig, flut = b_maske(tag)
        if profil is None:
            profil = gitter
            dgm, info = dgm_laden(profil)
        if profil != gitter:
            raise ValueError(f"{tag} – die B-Raster stimmen räumlich nicht überein.")
        if flut.any() and not np.any(flut & np.isfinite(dgm)):
            raise ValueError(f"{tag} – kein Kandidat mit gültiger Höhe.")
        masken[tag] = pfad, gueltig, flut
        print(f"{tag} | {flut.sum()} Kandidatenpixel | {(flut & ~np.isfinite(dgm)).sum()} ohne DGM")
    if len({p.stem.rsplit("_", 4)[0] for p, _, _ in masken.values()}) != 1:
        raise ValueError("Die B-Masken stammen aus unterschiedlichen GEE-Läufen.")
    if not np.isfinite(dgm).any():
        raise ValueError("Auf dem Raster fehlen alle Geländehöhen.")
    if args.pruefen:
        print("Vier B-Masken und DGM eingelesen. Keine Dateien geschrieben.")
        return

    lauf = AUSGABE / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    hashes = {str(p): pruefsumme(p) for p in (DGM, Path(__file__).resolve())}
    parameter = dict(methode="FLEXTH A / IDW", exponent=1, max_gefaelle=GEFAELLE,
                     max_nachbarn=NACHBARN, min_rand=MIN_RAND, quantil=QUANTIL,
                     zuschlag_cm=ZUSCHLAG_CM, ausweitung_km=0, closing_iterationen=2, luecken_km2=0)
    versionen = {m.__name__: m.__version__ for m in (np, rasterio, scipy, astropy, cv2)}
    bilanz = []
    for tag, (pfad, gueltig, flut) in masken.items():
        print(f"{tag} – Wasserstand und Tiefe berechnen …", flush=True)
        ordner = lauf / tag
        ordner.mkdir(parents=True)
        tiefe, status, intern, rand, spiegel = berechnen(flut, gueltig, dgm)
        tif(ordner / "wassertiefe_FLEXTH_m.tif", tiefe, profil)
        tif(ordner / "tiefen_status.tif", status, profil, STATUS)
        if EXTRAKARTEN:
            tif(ordner / "wassertiefe_randgestuetzt_m.tif", np.where(status == 1, tiefe, np.nan), profil)
            tif(ordner / "wasserstand_vor_zuschlag_m.tif", spiegel, profil)
            tif(ordner / "randpunkte_FLEXTH.tif", np.where(gueltig, rand, 255).astype("uint8"), profil)
            tif(ordner / "FLEXTH_interne_maske.tif", intern, profil,
                {0:"ohne Treffer", 1:"B", 2:"Closing in B=0", 3:"Closing in NoData", 4:"DGM fehlt"})
        werte = kennzahlen(tag, flut, tiefe, status, intern)
        bilanz.append(werte)
        protokoll = dict(datum=tag, kandidaten=str(pfad),
                         kandidaten_relativ=pfad.relative_to(OUTPUT).as_posix(), hoehenmodell=info, hoehenmodell_typ="DTM",
                         parameter=parameter, kennzahlen=werte, status_legende=STATUS, flexth_commit=STAND,
                         python=sys.version, software=versionen, sha256={**hashes, str(pfad): pruefsumme(pfad)},
                         hinweis="Modellierte Wassertiefen. Die EMS-Flächenprüfung validiert keine Tiefen.")
        (ordner / "protokoll.json").write_text(json.dumps(protokoll, ensure_ascii=False, indent=2,
                                                         allow_nan=False), encoding="utf-8")
        tabelle(ordner / "kennzahlen.csv", [werte])
        print(f"{tag} | {werte['mit_tiefenschaetzung_km2']:.4f} km² mit Tiefenschätzung")

    # Nur ein vollständiger Lauf wird für die Bevölkerungsanalyse freigegeben.
    tabelle(lauf / "kennzahlen_termine.csv", bilanz)
    zeiger = lauf / "lauf.tmp"
    zeiger.write_text(lauf.name, encoding="utf-8")
    zeiger.replace(AUSGABE / "letzter_lauf.txt")
    print("Alle vier Termine gespeichert in", lauf)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, rasterio.errors.RasterioError) as fehler:
        raise SystemExit(f"Abbruch – {fehler}")
# endregion
