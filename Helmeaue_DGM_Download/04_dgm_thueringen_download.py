"""DGM-Kacheln von hoehendaten.de fuer mein Untersuchungsgebiet herunterladen.

Vor dem Start passe ich AOI_DATEI an. Bei einer aus QGIS in EPSG:4326
exportierten GeoJSON bleibt AOI_KBS unveraendert. LAND='DE-TH' speichert
Thueringen; 'ALLE' speichert alle vom Dienst gelieferten Landesanteile.

Installation: python -m pip install -r requirements_dgm_download.txt
Planung:      python 04_dgm_thueringen_download.py --plan
Einzeltest:   python 04_dgm_thueringen_download.py --test
Gesamtabruf:  python 04_dgm_thueringen_download.py --download
Mosaik neu:   python 04_dgm_thueringen_download.py --mosaic
TH + ST:      python 04_dgm_thueringen_download.py --merge-states

Ohne Argument wird nur die Planung ausgefuehrt. Downloads sind fortsetzbar.
Der Dienst erwartet Koordinaten einer 1-km-Kachel, keinen Gebietsnamen.
Anfragen erfassen das ganze Untersuchungsgebiet; erst die Antwort verraet,
welche Bundeslaender Daten liefern. Ohne Landesgrenze werden daher auch
Anfragen im Sachsen-Anhalt-Anteil gestellt, bei DE-TH aber nicht gespeichert.

Quellen, geprueft am 08.12.2026:
https://hoehendaten.de/api-rawtifrequest.html
https://hoehendaten.de/api-allgemein.html
https://rasterio.readthedocs.io/en/stable/api/rasterio.merge.html

Das Programm beschafft Geländehöhen. Es berechnet keine Wassertiefen.

Korrektur 09.12.2026: Leere, korrekt maskierte Landes-TIFFs werden als
NoData dokumentiert. Nicht-endliche unmaskierte Hoehen bleiben Fehler.
Beschaedigte gzip-Antworten werden erneut angefordert, nicht ungeprueft
verwendet. --merge-states verbindet die vorhandenen DE_TH-/DE_ST-Kacheln
ohne neue Downloads. Vorhandene Manifest-Dateien bleiben kompatibel.
"""

from __future__ import annotations

import argparse
import base64
from collections import deque
import csv
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
import gzip
import hashlib
import http.client
import importlib.util
import io
import json
import math
import os
from pathlib import Path
import re
import sys
import time
import urllib.error
import urllib.request
import zlib

# Ich verwende die mit Rasterio gelieferte PROJ-Datenbank. Das vermeidet auf
# Windows die versehentliche Nutzung einer inkompatiblen PostGIS-Datenbank.
_spec = importlib.util.find_spec("rasterio")
if _spec and _spec.origin:
    _proj = Path(_spec.origin).parent / "proj_data"
    if (_proj / "proj.db").is_file():
        os.environ["PROJ_DATA"] = str(_proj)
        os.environ["PROJ_LIB"] = str(_proj)

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.features import geometry_mask
from rasterio.io import MemoryFile
from rasterio.merge import merge
from rasterio.warp import transform_geom
from shapely.geometry import box, mapping, shape
from shapely.ops import unary_union

# ---------------- Meine Einstellungen ----------------
PROJEKT = Path(__file__).resolve().parent
AOI_DATEI = Path(r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\VSC_Skripte\Inputs\Untersuchungsgebiet\untersuchungsgebiet_GEE.geojson")
AOI_KBS = "EPSG:4326"  # Muss zum tatsaechlichen Koordinatensystem der Datei passen.
LAND = "DE-TH"        # Alternativ: "ALLE" oder "DE-ST".
AUSGABE = PROJEKT / "Inputs/Hoehenmodell/Download_DGM"
TESTPUNKT_UTM = (630500, 5701500)  # Kachel bei Heringen; nur wenn die AOI sie schneidet.

# ---------------- Feste Verarbeitungseinstellungen ----------------
API = "https://api.hoehendaten.de:14444/v1/rawtif"
UTM = "EPSG:25832"
ZONENNUMMER = 32
KACHEL_M = 1000
NODATA = -9999.0
MAX_KACHELN = 5000  # Schutz vor einer versehentlich falsch gewaehlten Region.
MIN_ABSTAND_S = 3.2
MAX_VERSUCHE = 3
MAX_ANTWORT_BYTES = 64 * 1024 * 1024


def jetzt():
    return datetime.now(timezone.utc).isoformat()


def json_schreiben(pfad, inhalt):
    pfad.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(inhalt, ensure_ascii=False, indent=2, allow_nan=False)
    # Ein unveraenderter Kachelplan muss nicht ersetzt werden. Das vermeidet
    # den Windows-Dateisperrfehler, wenn genau diese Datei in QGIS offen ist.
    if pfad.is_file() and pfad.read_text(encoding="utf-8") == text:
        return
    teil = pfad.with_name(pfad.name + ".part")
    teil.write_text(text, encoding="utf-8")
    try:
        teil.replace(pfad)
    except PermissionError as exc:
        raise PermissionError(f"Datei gesperrt: {pfad}. Den betreffenden Layer in QGIS entfernen "
                              "oder QGIS schliessen und erneut starten.") from exc


def dateihash(pfad):
    h = hashlib.sha256()
    with pfad.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def gebiet_lesen(pfad, quell_kbs):
    if not pfad.is_file():
        raise ValueError(f"GeoJSON fehlt: {pfad}\nAOI_DATEI oben im Skript anpassen.")
    geo = json.loads(pfad.read_text(encoding="utf-8-sig"))
    typ = geo.get("type")
    geometrien = ([f.get("geometry") for f in geo.get("features", [])]
                  if typ == "FeatureCollection" else
                  [geo.get("geometry")] if typ == "Feature" else [geo])
    src = CRS.from_user_input(quell_kbs)
    # Alte GeoJSON-Dateien koennen ein CRS-Feld besitzen. Widersprueche werden
    # nicht stillschweigend uebergangen.
    genannt = geo.get("crs", {}).get("properties", {}).get("name")
    if genannt:
        angegeben = CRS.from_user_input(genannt)
        wgs84_varianten = (CRS.from_epsg(4326), CRS.from_user_input("OGC:CRS84"))
        # QGIS kann WGS84-GeoJSON als CRS84 bezeichnen. In GeoJSON stehen die
        # Koordinaten dabei wie ueblich als Laenge/Breite, nicht Breite/Laenge.
        kompatibel = angegeben == src or (angegeben in wgs84_varianten and src in wgs84_varianten)
        if not kompatibel:
            raise ValueError(f"Datei nennt {genannt}, AOI_KBS ist {src}. Bitte abgleichen.")
    teile = []
    for g in geometrien:
        if not g or g.get("type") not in {"Polygon", "MultiPolygon"}:
            raise ValueError("Die GeoJSON muss ausschliesslich Polygone enthalten.")
        roh = shape(g)
        if roh.is_empty or not roh.is_valid:
            raise ValueError("Ungueltige/ leere Gebietsgeometrie; zuerst in QGIS pruefen.")
        if src.is_geographic:
            x1, y1, x2, y2 = roh.bounds
            if not (-180 <= x1 <= x2 <= 180 and -90 <= y1 <= y2 <= 90):
                raise ValueError("Koordinaten passen nicht zu einem geografischen KBS. AOI_KBS pruefen.")
        teile.append(shape(transform_geom(src, UTM, mapping(roh))))
    if not teile:
        raise ValueError("Keine Gebietsgeometrie gefunden.")
    gebiet = unary_union(teile)
    if not gebiet.is_valid or gebiet.is_empty:
        raise ValueError("Ungueltiges Gebiet nach der Koordinatentransformation.")
    x1, y1, x2, y2 = gebiet.bounds
    if not (200000 < x1 < x2 < 1000000 and 5200000 < y1 < y2 < 6200000):
        raise ValueError("Gebiet liegt nicht im erwarteten deutschen UTM32-Bereich; KBS pruefen.")
    return gebiet


def kachelplan(gebiet):
    x1, y1, x2, y2 = gebiet.bounds
    xs = range(math.floor(x1 / 1000), math.ceil(x2 / 1000))
    ys = range(math.floor(y1 / 1000), math.ceil(y2 / 1000))
    if len(xs) * len(ys) > MAX_KACHELN * 10:
        raise ValueError("Ausdehnung zu gross. Gebietsgrenze/KBS pruefen.")
    plan = []
    for y in ys:
        for x in xs:
            zelle = box(x * 1000, y * 1000, (x + 1) * 1000, (y + 1) * 1000)
            # Auch Kacheln mit Mittelpunkt ausserhalb der AOI sind notwendig,
            # wenn sie am Rand eine Flaeche des Untersuchungsgebiets enthalten.
            if gebiet.intersects(zelle) and gebiet.intersection(zelle).area > 0:
                plan.append({"id": f"32_{x}_{y}", "x": x, "y": y,
                             "easting": x * 1000 + 500, "northing": y * 1000 + 500})
    if not plan or len(plan) > MAX_KACHELN:
        raise ValueError(f"{len(plan)} Kacheln: Gebiet pruefen (Grenze: {MAX_KACHELN}).")
    return plan


def plan_speichern(gebiet, plan, ziel, aoi_datei, land):
    ziel.mkdir(parents=True, exist_ok=True)
    with (ziel / "kachelplan.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "x", "y", "easting", "northing"], delimiter=";")
        w.writeheader()
        w.writerows(plan)
    features = []
    for p in plan:
        geom = mapping(box(p["x"] * 1000, p["y"] * 1000,
                           (p["x"] + 1) * 1000, (p["y"] + 1) * 1000))
        features.append({"type": "Feature", "properties": p,
                         "geometry": transform_geom(UTM, "EPSG:4326", geom)})
    json_schreiben(ziel / "kachelplan.geojson", {"type": "FeatureCollection", "features": features})
    json_schreiben(ziel / "planung.json", {
        "zeit_utc": jetzt(), "aoi_datei": str(aoi_datei), "aoi_sha256": dateihash(aoi_datei),
        "aoi_flaeche_km2_utm": gebiet.area / 1e6, "kachelanzahl": len(plan),
        "speichere_herkunft": land, "api": API, "ziel_kbs": UTM,
        "hinweis": "Plan umfasst AOI beider Laender; Herkunft wird erst aus Antworten gefiltert."})


class Abruflimit:
    """20 gelieferte Kacheln je gleitender Minute, maximal 3 pro Antwort.

    Vor jeder Anfrage reserviere ich drei Plaetze. Danach zaehle ich die
    tatsaechliche Anzahl, auch wenn DE-ST-Dateien nicht gespeichert werden.
    Fehler/Wiederholungen bleiben vorsorglich mit drei Plaetzen verbucht.
    """
    def __init__(self, clock=time.monotonic, sleep=time.sleep):
        self.clock, self.sleep = clock, sleep
        self.fenster = deque()
        self.letzter_start = -1e20

    def vor_anfrage(self):
        while True:
            now = self.clock()
            while self.fenster and self.fenster[0][0] <= now - 60.2:
                self.fenster.popleft()
            pause = max(0, self.letzter_start + MIN_ABSTAND_S - now)
            if sum(e[1] for e in self.fenster) + 3 > 20:
                pause = max(pause, self.fenster[0][0] + 60.3 - now)
            if pause <= 0:
                eintrag = [now, 3]
                self.fenster.append(eintrag)
                self.letzter_start = now
                return eintrag
            self.sleep(pause)


def wartezeit(header, versuch):
    if header:
        try:
            return max(0.0, float(header))
        except ValueError:
            try:
                return max(0.0, (parsedate_to_datetime(header) - datetime.now(timezone.utc)).total_seconds())
            except (TypeError, ValueError):
                pass
    return 5.0 * 2 ** versuch


def antwort_pruefen(obj, p):
    if not isinstance(obj, dict) or obj.get("Type") != "RawTIFResponse":
        raise ValueError("Unerwartete API-Antwort; keine RawTIFResponse.")
    if obj.get("ID") != p["id"]:
        raise ValueError("Antwort-ID passt nicht zur Anfrage.")
    attrs = obj.get("Attributes", {})
    if not isinstance(attrs, dict):
        raise ValueError("API-Antwort enthaelt keine gueltigen Attributes.")
    if attrs.get("IsError") is not False:
        raise ValueError(f"API meldet Fehler: {attrs.get('Error', 'ohne Beschreibung')}")
    if int(attrs.get("Zone", -1)) != ZONENNUMMER:
        raise ValueError("Antwort verwendet eine andere UTM-Zone.")
    for feld, erwartung in [("Easting", p["easting"]), ("Northing", p["northing"])]:
        if abs(float(attrs.get(feld, -1)) - erwartung) > 0.1:
            raise ValueError(f"Antwortkoordinate {feld} passt nicht zur Anfrage.")
    raw = attrs.get("RawTIFs")
    if not isinstance(raw, list) or not 1 <= len(raw) <= 3:
        raise ValueError("Antwort enthaelt keine oder unerwartet viele Kacheln; nicht als Erfolg gespeichert.")
    for r in raw:
        if r.get("DataFormat", "").lower() != "geotiff":
            raise ValueError("API liefert kein GeoTIFF.")
        if r.get("TileIndex") != p["id"] or not re.fullmatch(r"DE-[A-Z]{2}", r.get("Origin", "")):
            raise ValueError("Kachelindex oder Herkunft der Antwort ist unplausibel.")
    return raw


def antwort_entpacken(blob):
    if blob.startswith(b"\x1f\x8b"):
        # Die Integritaetspruefung des gzip-Moduls bleibt aktiv. Ich begrenze
        # zugleich die entpackte Groesse, bevor die gesamte Antwort im RAM liegt.
        with gzip.GzipFile(fileobj=io.BytesIO(blob)) as stream:
            blob = stream.read(MAX_ANTWORT_BYTES + 1)
    if len(blob) > MAX_ANTWORT_BYTES:
        raise ValueError("Entpackte API-Antwort ist unerwartet gross.")
    return json.loads(blob.decode("utf-8"))


def abrufen(p, limit):
    payload = {"Type": "RawTIFRequest", "ID": p["id"],
               "Attributes": {"Zone": ZONENNUMMER, "Easting": p["easting"], "Northing": p["northing"]}}
    for versuch in range(MAX_VERSUCHE):
        token = limit.vor_anfrage()
        # Nach einem fehlgeschlagenen Versuch bitte ich um eine unkomprimierte
        # Antwort. Liefert der Server trotzdem gzip, pruefe ich es weiterhin.
        req = urllib.request.Request(API, data=json.dumps(payload).encode("utf-8"), method="POST",
                                     headers={"Content-Type": "application/json", "Accept": "application/json",
                                              "Accept-Encoding": "gzip" if versuch == 0 else "identity",
                                              "Cache-Control": "no-cache", "User-Agent": "GEO402-DGM-Download/1.1"})
        try:
            with urllib.request.urlopen(req, timeout=60) as response:
                blob = response.read(MAX_ANTWORT_BYTES + 1)
                if len(blob) > MAX_ANTWORT_BYTES:
                    raise ValueError("API-Antwort ist unerwartet gross.")
            obj = antwort_entpacken(blob)
            raw = antwort_pruefen(obj, p)
            token[1] = len(raw)
            return raw
        except urllib.error.HTTPError as e:
            if e.code not in {429, 500, 502, 503, 504} or versuch == MAX_VERSUCHE - 1:
                raise RuntimeError(f"HTTP {e.code} bei {p['id']}. Verbindung/Dienst pruefen.") from e
            pause = wartezeit(e.headers.get("Retry-After"), versuch)
            grund = f"HTTP {e.code}"
        except (gzip.BadGzipFile, EOFError, zlib.error, http.client.IncompleteRead,
                json.JSONDecodeError, UnicodeDecodeError) as e:
            if versuch == MAX_VERSUCHE - 1:
                raise RuntimeError(f"Beschaedigte/unvollstaendige API-Antwort bei {p['id']} "
                                   f"nach {MAX_VERSUCHE} Versuchen: {type(e).__name__}: {e}") from e
            pause = wartezeit(None, versuch)
            grund = f"{type(e).__name__}: {e}"
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            if versuch == MAX_VERSUCHE - 1:
                raise RuntimeError(f"Abruf fehlgeschlagen: {e}") from e
            pause = wartezeit(None, versuch)
            grund = f"{type(e).__name__}: {e}"
        print(f"  {p['id']}: {grund}. Wiederholung {versuch + 2}/{MAX_VERSUCHE} "
              f"nach {pause:.1f} Sekunden ...", flush=True)
        time.sleep(pause)


def tif_pruefen(blob, p):
    with MemoryFile(blob) as mem, mem.open() as ds:
        if ds.count != 1 or ds.crs != CRS.from_epsg(25832):
            raise ValueError("Erwartet wird ein Einzelband-DGM in EPSG:25832.")
        if ds.transform.a <= 0 or ds.transform.e >= 0 or ds.transform.b or ds.transform.d:
            raise ValueError("Unerwartete Rasterausrichtung.")
        if not all(abs(r - 1.0) < 0.01 for r in ds.res):
            raise ValueError(f"Erwartet wird DGM1; gelieferte Rasterweite: {ds.res}.")
        soll = (p["x"] * 1000, p["y"] * 1000, (p["x"] + 1) * 1000, (p["y"] + 1) * 1000)
        if not np.allclose(tuple(ds.bounds), soll, rtol=0, atol=1.1):
            raise ValueError("TIFF-Ausdehnung passt nicht zur angefragten 1-km-Kachel.")
        if ds.scales[0] != 1 or ds.offsets[0] != 0:
            raise ValueError("DGM besitzt Skalierungsfaktoren; vor Mosaikbildung pruefen.")
        daten = ds.read(1, masked=True)
        werte = daten.compressed()
        nicht_endlich = int((~np.isfinite(werte)).sum())
        if nicht_endlich:
            raise ValueError(f"TIFF enthaelt {nicht_endlich} unmaskierte NaN/Inf-Hoehenwerte; "
                             "nicht als leeren Landesanteil behandelt.")
        # Manche API-Antworten enthalten ein Landes-TIFF, das ausschliesslich
        # korrekt deklarierte NoData-Pixel hat. Das ist eine leere Lieferung,
        # kein Hoehenwert von 0 m und kein Beweis fuer die Lage der Landesgrenze.
        leer = werte.size == 0
        nodata = ds.nodata
        if nodata is not None and not np.isfinite(nodata):
            nodata = str(nodata)
        return {"crs": str(ds.crs), "pixel_m": list(ds.res), "dtype": ds.dtypes[0],
                "nodata": nodata, "min_m": None if leer else float(werte.min()),
                "max_m": None if leer else float(werte.max()), "leer": bool(leer),
                "gueltige_pixel": int(werte.size), "bands": ds.count}


def speichern(raw, p, ziel, land):
    info, gespeichert = [], []
    for r in raw:
        meta = {k: v for k, v in r.items() if k != "Data"}
        info.append(meta)
        if land != "ALLE" and r["Origin"] != land:
            continue
        blob = base64.b64decode("".join(r["Data"].split()), validate=True)
        pruefung = tif_pruefen(blob, p)
        name = f"{r['Origin']}_{p['id']}.tif"
        pfad = ziel / "kacheln" / name
        pfad.parent.mkdir(parents=True, exist_ok=True)
        teil = pfad.with_suffix(".tif.part")
        teil.write_bytes(blob)
        teil.replace(pfad)
        eintrag = {"datei": "kacheln/" + name, "sha256": hashlib.sha256(blob).hexdigest(),
                   "quelle": meta, "pruefung": pruefung}
        json_schreiben(pfad.with_suffix(".json"), eintrag)
        gespeichert.append(eintrag)
    return {"status": "ok", "zeit_utc": jetzt(), "anfrage": p,
            "alle_quellen": info, "dateien": gespeichert}


def cache_gueltig(eintrag, ziel):
    if not eintrag or eintrag.get("status") != "ok":
        return False
    for f in eintrag.get("dateien", []):
        pfad = ziel / f["datei"]
        if not pfad.is_file() or dateihash(pfad) != f["sha256"]:
            return False
    return True  # Erfolgreiche Antworten ohne DE-TH muessen nicht neu abgerufen werden.


def mosaik_dateien(plan, manifest, ziel):
    # Leere Originale bleiben samt Hash im Archiv; ins Mosaik gehen nur
    # Dateien mit mindestens einem gueltigen Hoehenpixel ein.
    return sorted({ziel / f["datei"] for p in plan
                   for f in manifest["anfragen"][p["id"]]["dateien"]
                   if f.get("pruefung", {}).get("gueltige_pixel", 0) > 0})


def fehlerbericht(plan, manifest, ziel):
    probleme = []
    for p in plan:
        e = manifest["anfragen"].get(p["id"], {})
        if e.get("status") != "ok":
            probleme.append({"kachel": p["id"], "status": e.get("status", "nicht_bearbeitet"),
                             "fehler": e.get("fehler", "Noch keine erfolgreiche Antwort.")})
    json_schreiben(ziel / "abrufprobleme.json", probleme)
    return probleme


def mosaik(gebiet, dateien, ziel, land):
    if not dateien:
        raise ValueError(f"Keine Dateien fuer {land} vorhanden. Gebiet/Quellen im Manifest pruefen.")
    # Die 1-m-Originaldaten bleiben erhalten. Nur die ausgegebene GeoTIFF wird
    # an der AOI abgeschnitten. Fehlende Landesanteile bleiben NoData.
    ausgabe = ziel / f"DGM_{land.replace('-', '_')}_AOI_1m.tif"
    tmp = ausgabe.with_name(ausgabe.stem + ".part.tif")
    if tmp.exists():
        tmp.unlink()
    # Rasterio schreibt in Bloecken: das gesamte grosse Mosaik muss nicht
    # gleichzeitig in den Arbeitsspeicher passen. Originale bleiben unveraendert.
    with rasterio.open(dateien[0]) as first:
        dtype = first.dtypes[0]
    for p in dateien:
        with rasterio.open(p) as ds:
            if ds.dtypes[0] != dtype or ds.crs != CRS.from_epsg(25832) or ds.count != 1:
                raise ValueError("Quellraster sind nicht einheitlich; Mosaik abgebrochen.")
    merge([str(p) for p in dateien], bounds=gebiet.bounds, res=1, nodata=NODATA,
          dtype="float32", indexes=[1], target_aligned_pixels=True, method="first",
          mem_limit=64, dst_path=str(tmp),
          dst_kwds={"driver": "GTiff", "compress": "deflate", "tiled": True,
                    "blockxsize": 512, "blockysize": 512, "BIGTIFF": "IF_SAFER"})
    aoi_pixel = gueltig = 0
    zmin, zmax = math.inf, -math.inf
    with rasterio.open(tmp, "r+") as ds:
        for _, window in ds.block_windows(1):
            arr = ds.read(1, window=window)
            drin = geometry_mask([mapping(gebiet)], arr.shape, ds.window_transform(window),
                                 all_touched=False, invert=True)
            arr[~drin | ~np.isfinite(arr)] = NODATA
            ds.write(arr, 1, window=window)
            valid = drin & (arr != NODATA)
            aoi_pixel += int(drin.sum())
            gueltig += int(valid.sum())
            if valid.any():
                zmin, zmax = min(zmin, float(arr[valid].min())), max(zmax, float(arr[valid].max()))
        ds.update_tags(Quelle="hoehendaten.de / Landesvermessung; siehe Begleit-JSON und Landesprotokolle",
                       Herkunftsauswahl=land, Hoeheneinheit="m",
                       Hinweis="Gelaendehoehe; keine Wassertiefe. Landesanteile ohne Daten bleiben NoData.")
        ds.set_band_unit(1, "m")
    if not gueltig:
        tmp.unlink()
        raise ValueError("Kein gueltiger Hoehenpixel innerhalb des Untersuchungsgebiets.")
    tmp.replace(ausgabe)
    ergebnis = {"datei": str(ausgabe), "zeit_utc": jetzt(), "hoehenmodell_typ": "DTM",
                "quelle": "DGM1 der Landesvermessung via hoehendaten.de; Details im Manifest",
                "vertikalbezug": "Laut Anbieter DHHN2016; Einzelquellen-Metadaten gegenpruefen",
                "crs": UTM, "pixel_m": 1, "aoi_pixel": aoi_pixel, "gueltige_pixel": gueltig,
                "nodata_pixel_in_aoi": aoi_pixel - gueltig,
                "nodata_flaeche_km2_in_aoi": (aoi_pixel - gueltig) / 1e6,
                "gueltige_flaeche_km2": gueltig / 1e6, "abdeckung_aoi_prozent": gueltig / aoi_pixel * 100,
                "minimum_m": zmin, "maximum_m": zmax,
                "quellraster": [str(p) for p in dateien],
                "ueberlappungsregel": "Erster gueltiger Wert gemaess Reihenfolge der Quellraster; kein Mittelwert.",
                "hinweis": "NoData wird nicht interpoliert. Erfolgreiche Abrufe beweisen keine lueckenlose Hoehenabdeckung."}
    json_schreiben(ausgabe.with_suffix(".json"), ergebnis)
    print(f"GeoTIFF: {ausgabe}\nGueltige Hoehen: {gueltig / 1e6:.3f} km²; "
          f"{ergebnis['abdeckung_aoi_prozent']:.2f} % der AOI.")
    print(f"NoData innerhalb der AOI: {(aoi_pixel - gueltig) / 1e6:.6f} km².")
    if land in {"DE-TH", "DE-ST"}:
        print(f"Nur Herkunft {land}. Fuer beide Landesanteile nach den Downloads --merge-states verwenden.")
    return ausgabe, ergebnis


def landesdownloads_verbinden(gebiet, plan, basis):
    """Vorhandene TH-/ST-Originalkacheln pruefen und ohne Internet verbinden."""
    dateien, quellen = [], []
    # Gleiche deterministische Prioritaet wie bei den alphabetisch sortierten
    # Originalen im ALLE-Modus. Kein Mittelwert zwischen Landesdatensaetzen.
    for land in ("DE-ST", "DE-TH"):
        ordner = basis / land.replace("-", "_")
        pfad = ordner / "download_manifest.json"
        if not pfad.is_file():
            raise ValueError(f"Landesprotokoll fehlt: {pfad}. Zuerst --land {land} --download ausfuehren.")
        manifest = json.loads(pfad.read_text(encoding="utf-8"))
        if manifest.get("version") != 1 or manifest.get("land") != land or manifest.get("api") != API:
            raise ValueError(f"Landesprotokoll passt nicht: {pfad}")
        fehlen = [p["id"] for p in plan if not cache_gueltig(manifest["anfragen"].get(p["id"]), ordner)]
        if fehlen:
            raise ValueError(f"{land}: {len(fehlen)} Anfragen/Dateien fehlen oder sind fehlerhaft, z.B. "
                             f"{', '.join(fehlen[:8])}. Zuerst --land {land} --download fortsetzen.")
        ausgewählt = mosaik_dateien(plan, manifest, ordner)
        dateien.extend(ausgewählt)
        quellen.append({"land": land, "manifest": str(pfad), "manifest_sha256": dateihash(pfad),
                        "hoehenkacheln": len(ausgewählt),
                        "leere_dateien": sum(f.get("pruefung", {}).get("gueltige_pixel") == 0
                            for p in plan for f in manifest["anfragen"][p["id"]]["dateien"])})
    ziel = basis / "ZUSAMMEN"
    ziel.mkdir(parents=True, exist_ok=True)
    print(f"Verbinde {len(dateien)} vorhandene Hoehenkacheln aus TH und ST. Keine neuen Downloads.", flush=True)
    json_schreiben(ziel / "zusammenfuehrung.json", {
        "zeit_utc": jetzt(), "quellen": quellen, "aoi_utm32": mapping(gebiet),
        "ueberlappungsregel": "DE-ST zuerst, DE-TH ergaenzt NoData; keine Interpolation.",
        "hinweis": "Grenznaht und Datenalter pruefen; Quellenkoordinaten und Hoehen werden nicht angepasst."})
    return mosaik(gebiet, dateien, ziel, "TH_ST")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--plan", action="store_true", help="Kachelplanung ohne Internetabruf (Standard)")
    mode.add_argument("--test", action="store_true", help="Eine Kachel abfragen; kein Gesamtmosaik")
    mode.add_argument("--download", action="store_true", help="Alle Kacheln abfragen und danach Mosaik erstellen")
    mode.add_argument("--mosaic", action="store_true", help="Mosaik aus vollstaendig vorhandenen Downloads erstellen")
    mode.add_argument("--merge-states", action="store_true",
                      help="Vorhandene DE_TH-/DE_ST-Kacheln ohne Download zusammenfuegen; --land wird ignoriert")
    parser.add_argument("--aoi", type=Path, default=AOI_DATEI)
    parser.add_argument("--aoi-crs", default=AOI_KBS)
    parser.add_argument("--land", choices=["DE-TH", "DE-ST", "ALLE"], default=LAND)
    parser.add_argument("--output", type=Path, default=AUSGABE)
    args = parser.parse_args(argv)
    gebiet = gebiet_lesen(args.aoi.resolve(), args.aoi_crs)
    plan = kachelplan(gebiet)
    if args.merge_states:
        landesdownloads_verbinden(gebiet, plan, args.output.resolve())
        return
    ziel = args.output.resolve() / args.land.replace("-", "_")
    plan_speichern(gebiet, plan, ziel, args.aoi.resolve(), args.land)
    print(f"Untersuchungsgebiet: {gebiet.area / 1e6:.3f} km²\n"
          f"Kachelanfragen: {len(plan)} | Gespeicherte Herkunft: {args.land}\nAusgabe: {ziel}")
    print(f"Anfragen umfassen die ganze AOI; gespeicherte Herkunft: {args.land}. "
          "Leere Landes-TIFFs werden als NoData dokumentiert.")
    if not (args.test or args.download or args.mosaic):
        print("Nur Planung. Es wurden keine Kacheln heruntergeladen. kachelplan.geojson in QGIS kontrollieren.")
        return
    manifest_pfad = ziel / "download_manifest.json"
    manifest = json.loads(manifest_pfad.read_text(encoding="utf-8")) if manifest_pfad.exists() else {
        "version": 1, "api": API, "land": args.land, "anfragen": {}}
    if manifest.get("version") != 1 or manifest.get("land") != args.land or manifest.get("api") != API:
        raise ValueError("Manifest passt nicht zur Konfiguration. Anderen Ausgabeordner waehlen.")
    zu_laden = plan
    if args.test:
        zu_laden = [min(plan, key=lambda p: (p["easting"] - TESTPUNKT_UTM[0]) ** 2
                       + (p["northing"] - TESTPUNKT_UTM[1]) ** 2)]
    if not args.mosaic:
        limit = Abruflimit()
        folgefehler = 0
        for i, p in enumerate(zu_laden, 1):
            alt = manifest["anfragen"].get(p["id"])
            if cache_gueltig(alt, ziel):
                print(f"[{i}/{len(zu_laden)}] {p['id']}: bereits vorhanden/geprueft", flush=True)
                folgefehler = 0
                continue
            try:
                raw = abrufen(p, limit)
                eintrag = speichern(raw, p, ziel, args.land)
                folgefehler = 0
                print(f"[{i}/{len(zu_laden)}] {p['id']}: {len(eintrag['dateien'])} TIFF(s) gespeichert; "
                      f"Quellen: {', '.join(r['Origin'] for r in raw)}", flush=True)
                for f in eintrag['dateien']:
                    if f['pruefung'].get('leer'):
                        print(f"  Hinweis: {f['quelle']['Origin']} liefert ausschliesslich NoData. "
                              "Original dokumentiert; kein Hoehenbeitrag zum Mosaik.", flush=True)
            except (ValueError, RuntimeError, OSError, rasterio.errors.RasterioError) as e:
                eintrag = {"status": "fehler", "zeit_utc": jetzt(), "anfrage": p, "fehler": str(e)}
                folgefehler += 1
                print(f"[{i}/{len(zu_laden)}] {p['id']}: FEHLER {e}", flush=True)
            manifest["anfragen"][p["id"]] = eintrag
            json_schreiben(manifest_pfad, manifest)
            if folgefehler >= 3:
                fehlerbericht(plan, manifest, ziel)
                raise RuntimeError(f"Drei Fehler nacheinander. Letzter Fehler: {eintrag['fehler']}\n"
                                   f"Details: {ziel / 'abrufprobleme.json'}\n"
                                   "Downloads bleiben erhalten. Bei wiederholten Fehlern Ursache pruefen.")
        if args.test:
            if not cache_gueltig(manifest["anfragen"].get(zu_laden[0]["id"]), ziel):
                raise RuntimeError("Testdownload fehlgeschlagen; Fehler im Manifest pruefen.")
            print("Einzeltest abgeschlossen. TIFF unter kacheln in QGIS pruefen. Noch kein Gesamtmosaik.")
            return
    unvollstaendig = [p["id"] for p in plan if not cache_gueltig(manifest["anfragen"].get(p["id"]), ziel)]
    fehlerbericht(plan, manifest, ziel)
    if unvollstaendig:
        raise RuntimeError(f"{len(unvollstaendig)} Anfragen fehlen/fehlerhaft. Kein Gesamtmosaik erstellt. "
                           "--download erneut ausfuehren.")
    dateien = mosaik_dateien(plan, manifest, ziel)
    print(f"Erstelle Mosaik aus {len(dateien)} Dateien ...", flush=True)
    mosaik(gebiet, dateien, ziel, args.land)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\nUnterbrochen. Fertige Downloads bleiben erhalten; denselben Befehl erneut starten.")
        sys.exit(130)
    except (ValueError, RuntimeError, OSError, rasterio.errors.RasterioError) as exc:
        print(f"FEHLER: {exc}", file=sys.stderr)
        sys.exit(1)
