"""Synthetische Tests: Geometrie, Herkunft, Fortsetzung, Hoehenwerte und Abruflimit."""
import base64
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import rasterio
from rasterio.io import MemoryFile
from rasterio.transform import from_origin
from rasterio.warp import transform_geom
from shapely.geometry import box, mapping, Polygon

SCRIPT = Path(__file__).resolve().parents[1] / "04_dgm_thueringen_download.py"
spec = importlib.util.spec_from_file_location("download", SCRIPT)
d = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d)


def tiff(werte, west=630000, nord=5702000):
    with MemoryFile() as mem:
        with mem.open(driver="GTiff", width=1000, height=1000, count=1,
                      dtype="float32", crs="EPSG:25832", nodata=-9999,
                      transform=from_origin(west, nord, 1, 1), compress="deflate") as ds:
            ds.write(werte, 1)
        return mem.read()


def raw(blob, herkunft="DE-TH"):
    return {"Data": base64.b64encode(blob).decode(), "DataFormat": "GeoTIFF",
            "Actuality": "2022-05", "Origin": herkunft,
            "Attribution": "SYNTHETISCHER TEST", "TileIndex": "32_630_5701"}


class TestDownload(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.p = d.kachelplan(box(630100, 5701100, 630200, 5701200))[0]

    def tearDown(self):
        self.tmp.cleanup()

    def test_randkachel_auch_ohne_mittelpunkt_in_aoi(self):
        plan = d.kachelplan(box(630990, 5701100, 631010, 5701120))
        self.assertEqual(len(plan), 2)
        self.assertEqual({p["x"] for p in plan}, {630, 631})

    def test_beruehrung_ohne_flaeche_zaehlt_nicht(self):
        self.assertEqual(len(d.kachelplan(box(630000, 5701000, 631000, 5702000))), 1)

    def test_geojson_projektion_und_falsches_kbs(self):
        poly = box(630100, 5701100, 630900, 5701900)
        datei = self.root / "aoi.geojson"
        datei.write_text(json.dumps({"type": "Feature", "properties": {},
                         "geometry": transform_geom("EPSG:25832", "EPSG:4326", mapping(poly))}))
        result = d.gebiet_lesen(datei, "EPSG:4326")
        self.assertAlmostEqual(result.area, poly.area, delta=0.1)
        mit_crs = json.loads(datei.read_text())
        mit_crs["crs"] = {"type": "name", "properties": {"name": "urn:ogc:def:crs:OGC:1.3:CRS84"}}
        datei.write_text(json.dumps(mit_crs))
        self.assertAlmostEqual(d.gebiet_lesen(datei, "EPSG:4326").area, poly.area, delta=0.1)
        datei.write_text(json.dumps(mapping(poly)))
        with self.assertRaises(ValueError):
            d.gebiet_lesen(datei, "EPSG:4326")

    def test_herkunft_filter_und_cache_hash(self):
        blob = tiff(np.full((1000, 1000), 150, dtype="float32"))
        e = d.speichern([raw(blob, "DE-ST"), raw(blob)], self.p, self.root, "DE-TH")
        self.assertEqual(len(e["dateien"]), 1)
        self.assertEqual(len(e["alle_quellen"]), 2)
        self.assertTrue(d.cache_gueltig(e, self.root))
        f = self.root / e["dateien"][0]["datei"]
        f.write_bytes(b"beschaedigt")
        self.assertFalse(d.cache_gueltig(e, self.root))

    def test_erfolgreich_ohne_thueringen_wird_gemerkt(self):
        # DE-ST wird nicht als Datei dekodiert, aber die erfolgte Anfrage bleibt bekannt.
        e = d.speichern([raw(b"ignorierte Bytes", "DE-ST")], self.p, self.root, "DE-TH")
        self.assertEqual(e["dateien"], [])
        self.assertTrue(d.cache_gueltig(e, self.root))

    def test_api_fehler_und_leere_antwort_keine_erfolge(self):
        antwort = {"Type": "RawTIFResponse", "ID": self.p["id"],
                   "Attributes": {"Zone": 32, "Easting": self.p["easting"],
                                  "Northing": self.p["northing"], "RawTIFs": [],
                                  "IsError": False, "Error": {}}}
        with self.assertRaises(ValueError):
            d.antwort_pruefen(antwort, self.p)
        antwort["Attributes"]["RawTIFs"] = [raw(b"x")]
        self.assertEqual(len(d.antwort_pruefen(antwort, self.p)), 1)
        antwort["Attributes"]["IsError"] = True
        with self.assertRaises(ValueError):
            d.antwort_pruefen(antwort, self.p)
        antwort["Attributes"]["IsError"] = False
        antwort["ID"] = "falsche Anfrage"
        with self.assertRaises(ValueError):
            d.antwort_pruefen(antwort, self.p)

    def test_geotiff_darf_nicht_die_falsche_kachel_sein(self):
        blob = tiff(np.ones((1000, 1000), dtype="float32"), west=631000)
        with self.assertRaises(ValueError):
            d.tif_pruefen(blob, self.p)

    def test_abruflimit_auch_drei_dateien_an_landesgrenzen(self):
        now = [0.0]
        def wait(seconds):
            now[0] += seconds
        lim = d.Abruflimit(clock=lambda: now[0], sleep=wait)
        history = []
        for i in range(60):
            token = lim.vor_anfrage()
            anzahl = 3 if i % 2 == 0 else 1
            token[1] = anzahl
            history.append((now[0], anzahl))
            self.assertLessEqual(sum(n for t, n in history if t > now[0] - 60), 20)
        self.assertGreaterEqual(now[0], 180)

    def test_mosaik_hoehen_null_nodata_und_polygonloch(self):
        # Zwei Quellen teilen dieselbe Kachel an einer Landesgrenze.
        a = np.full((1000, 1000), -9999, dtype="float32")
        b = a.copy()
        a[:, :500] = 0  # Auch 0 m ist ein gueltiger Hoehenwert.
        b[:, 500:] = 123.25
        e = d.speichern([raw(tiff(a), "DE-TH"), raw(tiff(b), "DE-ST")],
                        self.p, self.root, "ALLE")
        shell = box(630100, 5701100, 630900, 5701900)
        hole = box(630200, 5701200, 630300, 5701300)
        gebiet = Polygon(shell.exterior.coords, [hole.exterior.coords])
        files = [self.root / f["datei"] for f in e["dateien"]]
        out, metrics = d.mosaik(gebiet, files, self.root, "ALLE")
        self.assertEqual(metrics["gueltige_pixel"], 800 * 800 - 100 * 100)
        self.assertEqual(metrics["abdeckung_aoi_prozent"], 100)
        with rasterio.open(out) as ds:
            self.assertEqual(ds.count, 1)
            self.assertEqual(ds.res, (1, 1))
            vals = list(ds.sample([(630150, 5701150), (630850, 5701150), (630250, 5701250)]))
            self.assertEqual([float(v[0]) for v in vals], [0, 123.25, -9999])

    def test_mehrere_benachbarte_kacheln_zusammenfuegen(self):
        for x, wert in [(630, 100), (631, 200)]:
            (self.root / f"{x}.tif").write_bytes(tiff(np.full((1000, 1000), wert, dtype="float32"),
                                                   west=x * 1000))
        out, _ = d.mosaik(box(630500, 5701500, 631500, 5701700),
                          [self.root / "630.tif", self.root / "631.tif"], self.root, "DE_TH")
        with rasterio.open(out) as ds:
            vals = list(ds.sample([(630600, 5701600), (631400, 5701600)]))
            self.assertEqual([float(v[0]) for v in vals], [100, 200])


if __name__ == "__main__":
    unittest.main()
