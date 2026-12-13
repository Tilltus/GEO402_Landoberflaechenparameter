"""GEO402: erster Sentinel-1-Vergleich fuer die Helmeaue (Python / Earth Engine).

START IN PYCHARM
1. Im Projekt-Terminal: python -m pip install earthengine-api
2. Ein fuer Earth Engine registriertes Google-Cloud-Projekt verwenden.
   Dessen Projekt-ID unten in EE_PROJECT eintragen (nicht den Anzeigenamen).
3. Optional die eigene Grenze aus QGIS als GeoJSON in EPSG:4326 exportieren
   und ihren Dateipfad in AOI_GEOJSON eintragen. Sonst gilt das DEMO-Rechteck.
4. Skript ausfuehren, beim ersten Mal im Browser authentifizieren.
5. Den Export unter https://code.earthengine.google.com/tasks verfolgen.
   Nach Abschluss die GeoTIFF aus dem Google-Drive-Ordner herunterladen.

ERGEBNIS
Eine GeoTIFF mit drei Baendern: Vergleichstag, Ereignistag, Differenz (dB).
Daneben wird lokal ein JSON-Protokoll mit Szenen, Parametern und Kennzahlen
gespeichert. Mit POL='VH' laesst sich der Vergleich wiederholen.

QGIS / VORTRAG
Die GeoTIFF dreimal laden und jeweils Band 1, 2 oder 3 anzeigen.
Band 1 und 2: identische Grauskala, fuer VV z.B. -25 bis 0 dB als Startwert.
Band 3: Blau-Weiss-Rot von -6 bis +6 dB; negative Aenderung blau.
Diese Darstellungsgrenzen sind KEINE Klassifikationsschwellen.
Auf der Folie beide Daten, Polarisation und Orbit sowie eine Legende nennen.

GRENZEN
Dies ist ein Vergleich zweier Tage, noch keine vollstaendige Clement-Methode.
Der 13.12.2023 ist ein vorgeschlagener Vergleichstag, nicht als trocken
validiert. Vorherzustand anhand weiterer Szenen/Pegel pruefen. Eine negative
Differenz ist ein Hinweis auf veraenderte Rueckstreuung, kein Flutnachweis.
Keine Dauerwasser-, Gelaende- oder Bebauungsmaskierung / Validierung enthalten.
Eine RGB-Abbildung aus dem Copernicus Browser ersetzt keine Messwerte.
Hier werden die vorverarbeiteten Sentinel-1-Daten direkt in GEE verwendet.

Quellen:
https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S1_GRD
https://developers.google.com/earth-engine/guides/python_install
https://developers.google.com/earth-engine/guides/sentinel1
https://doi.org/10.1111/jfr3.12303
"""

import json
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

EE_PROJECT = "geo402-helmeaue"
AOI_GEOJSON = r"D:\_Uni_Jena\_Master_Stuff\__9_Semester\Geo402\PyCharm_Skripte\Inputs\Untersuchungsgebiet\Untersuchungsgebiet.geojson"  # Beispiel: r"C:\GEO402\untersuchungsgebiet.geojson"
print("GeoJSON vorhanden:", Path(AOI_GEOJSON).is_file())
DEMO_BBOX = [10.77, 51.36, 11.13, 51.54]  # West, Sued, Ost, Nord; keine finale Grenze
BEFORE_DATE = "2023-12-13"
EVENT_DATE = "2024-01-06"
POL = "VV"  # alternativ "VH"
RELATIVE_ORBIT = 117
ORBIT_DIRECTION = "ASCENDING"
DRIVE_FOLDER = "GEO402_Helmeaue"


def main():
    if EE_PROJECT == "DEINE_GEE_PROJEKT_ID":
        raise SystemExit("Bitte zuerst deine Earth-Engine-Projekt-ID in EE_PROJECT eintragen.")
    if POL not in {"VV", "VH"}:
        raise SystemExit("POL muss 'VV' oder 'VH' sein.")
    import ee

    ee.Authenticate()  # vorhandene Anmeldung wird wiederverwendet
    ee.Initialize(project=EE_PROJECT)

    if AOI_GEOJSON:
        geo = json.loads(Path(AOI_GEOJSON).read_text(encoding="utf-8-sig"))
        if geo["type"] == "FeatureCollection":
            aoi = ee.FeatureCollection(geo).geometry()
        elif geo["type"] == "Feature":
            aoi = ee.Feature(geo).geometry()
        else:
            aoi = ee.Geometry(geo)
    else:
        print("DEMO-Rechteck aktiv: fuer die eigentliche Arbeit durch deine Grenze ersetzen.")
        aoi = ee.Geometry.Rectangle(
            DEMO_BBOX,
            proj="EPSG:4326",
            geodesic=False
        )

    collection = (ee.ImageCollection("COPERNICUS/S1_GRD")
                  .filterBounds(aoi)
                  .filter(ee.Filter.eq("instrumentMode", "IW"))
                  .filter(ee.Filter.eq("resolution_meters", 10))
                  .filter(ee.Filter.eq("orbitProperties_pass", ORBIT_DIRECTION))
                  .filter(ee.Filter.eq("relativeOrbitNumber_start", RELATIVE_ORBIT))
                  .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
                  .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH")))

    def load_day(day):
        images = collection.filterDate(day, ee.Date(day).advance(1, "day")).sort("system:index")
        metadata = ee.Dictionary({
            "ids": images.aggregate_array("system:id"),
            "timestamps_ms": images.aggregate_array("system:time_start"),
            "absolute_orbits": images.aggregate_array("orbitNumber_start").distinct(),
        }).getInfo()
        if not metadata["ids"]:
            raise RuntimeError(f"Keine passenden Szenen am {day}: Datum, Gebiet und Orbit pruefen.")
        if len(metadata["absolute_orbits"]) != 1:
            raise RuntimeError(f"Mehr als ein Ueberflug am {day}; Szenenauswahl eingrenzen.")
        metadata["utc_times"] = [
            datetime.fromtimestamp(t / 1000, timezone.utc).isoformat()
            for t in metadata.pop("timestamps_ms")
        ]
        print(day, json.dumps(metadata, ensure_ascii=False))

        def smooth(image):
            band = image.select(POL)
            # 5 x 5 Median im nativen Pixelraster; nicht beobachtete Pixel bleiben maskiert.
            return band.focalMedian(radius=2, kernelType="square", units="pixels").updateMask(band.mask())

        projection = ee.Image(images.first()).select(POL).projection()
        # Bei mehreren angrenzenden Szenen desselben Ueberflugs: Tagesmosaik.
        return images.map(smooth).mosaic().setDefaultProjection(projection), metadata

    before, before_meta = load_day(BEFORE_DATE)
    event, event_meta = load_day(EVENT_DATE)
    common = before.mask().And(event.mask())
    before = before.updateMask(common).rename("vergleich_dB")
    event = event.updateMask(common).rename("ereignis_dB")
    delta = event.subtract(before).rename("differenz_dB")  # GEE-Werte sind bereits dB!
    output = before.addBands(event).addBands(delta).clip(aoi).toFloat()

    reduction = dict(geometry=aoi, crs="EPSG:25832", scale=10, maxPixels=100_000_000)
    metrics = ee.Dictionary({
        "gemeinsam_beobachtet_km2": ee.Image.pixelArea().divide(1e6).updateMask(common)
            .reduceRegion(reducer=ee.Reducer.sum(), **reduction).get("area"),
        "mittlere_differenz_dB": delta.reduceRegion(reducer=ee.Reducer.mean(), **reduction)
            .get("differenz_dB"),
    }).getInfo()
    if not metrics.get("gemeinsam_beobachtet_km2"):
        raise RuntimeError("Keine gemeinsam beobachtete Flaeche in beiden Bildern.")

    run = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    name = f"Helmeaue_{POL}_{BEFORE_DATE}_{EVENT_DATE}_{run}"
    task = ee.batch.Export.image.toDrive(
        image=output.unmask(-9999, sameFootprint=False), description=name,
        folder=DRIVE_FOLDER, fileNamePrefix=name, region=aoi,
        crs="EPSG:25832", scale=10, maxPixels=100_000_000,
        fileFormat="GeoTIFF", formatOptions={"noData": -9999},
    )
    task.start()  # Export laeuft anschliessend in der Cloud weiter.
    protocol = {
        "collection": "COPERNICUS/S1_GRD", "earthengine_api_version": version("earthengine-api"),
        "polarisation": POL, "relative_orbit": RELATIVE_ORBIT, "orbit_direction": ORBIT_DIRECTION,
        "comparison_day": BEFORE_DATE, "event_day": EVENT_DATE,
        "before_scenes": before_meta, "event_scenes": event_meta,
        "aoi": aoi.getInfo(), "demo_aoi": AOI_GEOJSON is None,
        "filter": "5x5 Median je Szene im nativen Raster; danach Tagesmosaik",
        "export_crs": "EPSG:25832", "export_pixel_spacing_m": 10,
        "metrics": metrics, "task_id": task.id, "drive_folder": DRIVE_FOLDER,
        "note": "Rueckstreuungsaenderung; keine validierte Ueberflutungsflaeche.",
    }
    path = Path(__file__).resolve().parent / f"{name}_protokoll.json"
    path.write_text(json.dumps(protocol, indent=2, ensure_ascii=False), encoding="utf-8")
    print("Kennzahlen:", json.dumps(metrics, ensure_ascii=False))
    print("Protokoll:", path)
    print("Export gestartet; Abschluss pruefen: https://code.earthengine.google.com/tasks")
    print("Danach GeoTIFF aus Google Drive herunterladen und in QGIS darstellen.")


if __name__ == "__main__":
    main()
