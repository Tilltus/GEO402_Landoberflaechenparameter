"""Technische Tests mit künstlichen Daten; keine Helmeaue-Ergebnisse."""
from pathlib import Path
import ast
import contextlib
import importlib.util
import io
import json
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('depth_adapter', ROOT/'03_helmeaue_wassertiefe.py')
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)
np, rio = v.np, v.rasterio
from rasterio.transform import from_origin


def fixture(folder):
    folder.mkdir(parents=True, exist_ok=True)
    rr, cc = np.mgrid[:100,:100]
    dem = (100 + .005*((rr-50)**2 + (cc-50)**2)).astype('float32')
    flood = (((rr-50)**2 + (cc-50)**2) < 20**2).astype('uint8')
    profile = dict(driver='GTiff',width=100,height=100,count=1,crs='EPSG:25832',
                   transform=from_origin(630000,5710000,10,10))
    # Eine nicht beobachtete Zelle im Wasser bleibt unbekannt, auch wenn das
    # interne Closing sie ergänzt. Eine andere Zelle hat keine Geländehöhe.
    flood[50,50] = 255
    dem[45,45] = -9999
    # Eine isolierte Kandidatenzelle erzwingt den Innenhöhen-Ersatz.
    flood[80,80] = 1
    b, d = folder/'synthetic_B.tif',folder/'synthetic_DTM.tif'
    with rio.open(b,'w',dtype='uint8',nodata=255,**profile) as dst:
        dst.write(flood,1)
    with rio.open(d,'w',dtype='float32',nodata=-9999,**profile) as dst:
        dst.write(dem,1)
    return b,d,profile


class DepthTests(unittest.TestCase):
    def test_numerical_source_unchanged(self):
        original = ast.parse((ROOT/'flexth_original/FLEXTH.py').read_text())
        adapted = ast.parse((ROOT/'flexth_mit_diagnostik.py').read_text())
        main = next(n for n in adapted.body if isinstance(n,ast.FunctionDef) and n.name=='flood_processing')
        self.assertIsInstance(main.body[-1], ast.Return)
        main.body.pop()
        self.assertEqual(ast.dump(original, include_attributes=False), ast.dump(adapted, include_attributes=False))

    def test_complete_pipeline_nodata_units_and_fallback(self):
        with tempfile.TemporaryDirectory() as temp:
            folder=Path(temp);b,d,profile=fixture(folder)
            with contextlib.redirect_stdout(io.StringIO()):
                out=v.run_depth(b,d,folder/'out','DTM')
            with rio.open(out/'wassertiefe_FLEXTH_m.tif') as ds:
                depth=ds.read(1,masked=True)
                self.assertTrue(depth.mask[50,50])
                self.assertTrue(depth.mask[45,45])
                self.assertTrue(depth.mask[0,0])
                self.assertEqual(ds.transform,profile['transform'])
                self.assertEqual(ds.crs.to_epsg(),25832)
                self.assertGreater(float(depth[49,50]),1.5)
                self.assertLess(float(depth[49,50]),2.5)
            with rio.open(out/'tiefen_status.tif') as ds:
                status=ds.read(1)
                self.assertEqual(status[50,50],255)
                self.assertEqual(status[45,45],5)
                self.assertEqual(status[80,80],4)
                self.assertEqual(status[0,0],0)
                self.assertEqual(status[49,50],1)
            with rio.open(out/'wassertiefe_randgestuetzt_m.tif') as ds:
                strict=ds.read(1,masked=True)
                self.assertTrue(strict.mask[80,80])
                self.assertFalse(strict.mask[49,50])
            with rio.open(out/'FLEXTH_interne_maske.tif') as ds:
                internal=ds.read(1)
                self.assertEqual(internal[50,50],3)
            meta=json.loads((out/'protokoll.json').read_text())
            self.assertEqual(meta['parameter']['param_max_propagation_distance'],0)
            self.assertEqual(meta['kennzahlen']['zuschlag_m'],.1)
            self.assertGreater(meta['kennzahlen']['innenhoehen_ersatz_km2'],0)
            self.assertAlmostEqual(meta['kennzahlen']['ohne_tiefenschaetzung_km2'],.0001)
            self.assertEqual(len(list(out.glob('*.tif'))),6)

    def test_original_outputs_match_and_vertical_shift(self):
        with tempfile.TemporaryDirectory() as temp:
            folder=Path(temp); b,d,profile=fixture(folder)
            flooded,valid,p,_=v.read_candidates(b)
            dem,_=v.align_dem(d,p,1)
            work=folder/'work';work.mkdir()
            v.write_raster(work/'flood.tif',(flooded & np.isfinite(dem)).astype('uint8'),p,'flood',True)
            v.write_raster(work/'dtm.tif',dem,p,'dtm')
            exclusion=(~valid | ~np.isfinite(dem)).astype('uint8')
            exclusion[[0,-1],:]=1;exclusion[:,[0,-1]]=1
            v.write_raster(work/'exclusion.tif',exclusion,p,'exclusion',True)
            spec=importlib.util.spec_from_file_location('upstream_original',ROOT/'flexth_original/FLEXTH.py')
            original=importlib.util.module_from_spec(spec);spec.loader.exec_module(original)
            adapted,_=v.load_flexth()
            results=[]
            for name,module in [('original',original),('adapted',adapted)]:
                module.input_dir=work;module.output_dir=folder/name;module.output_dir.mkdir()
                for k,val in v.model_parameters().items():setattr(module,k,val)
                with contextlib.redirect_stdout(io.StringIO()):
                    result=module.flood_processing(work/'flood.tif',work/'dtm.tif',work/'exclusion.tif',
                                                   work/'obswater.tif',work/'permanent_water.tif')
                results.append(result)
            for prefix in ['WD','WL']:
                with rio.open(next((folder/'original').glob(prefix+'_*.tif'))) as src:a=src.read(1)
                with rio.open(next((folder/'adapted').glob(prefix+'_*.tif'))) as src:b=src.read(1)
                np.testing.assert_equal(a,b)
            v.write_raster(work/'dtm.tif',dem+250,p,'shifted dtm')
            with contextlib.redirect_stdout(io.StringIO()):
                shifted=adapted.flood_processing(work/'flood.tif',work/'dtm.tif',work/'exclusion.tif',
                                                 work/'obswater.tif',work/'permanent_water.tif')
            finite=np.isfinite(results[1]['initial_water_level_m'])
            np.testing.assert_allclose(shifted['initial_water_level_m'][finite]-results[1]['initial_water_level_m'][finite],250,atol=.0002)
            np.testing.assert_allclose(shifted['water_depth_cm'],results[1]['water_depth_cm'],atol=.02)

    def test_reject_empty_and_wrong_nodata(self):
        with tempfile.TemporaryDirectory() as temp:
            b,d,p=fixture(Path(temp))
            with rio.open(b,'w',dtype='uint8',nodata=255,**p) as dst:
                dst.write(np.zeros((100,100),dtype='uint8'),1)
            with self.assertRaisesRegex(ValueError,'keine gültigen Kandidaten'):
                v.read_candidates(b)
            with rio.open(b,'w',dtype='uint8',nodata=0,**p) as dst:
                dst.write(np.ones((100,100),dtype='uint8'),1)
            with self.assertRaisesRegex(ValueError,'NoData'):
                v.read_candidates(b)


if __name__ == '__main__':
    unittest.main(verbosity=2)
