"""Reutilización de mapas con archivos temporales y geometrías artificiales."""
import ast
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import matplotlib
matplotlib.use('Agg')
import geopandas as gpd
import pandas as pd
from shapely.geometry import box

from src.eda_common import animated_maps, safe_name
from src.modeling import RESPONSE

ROOT = Path(__file__).resolve().parents[1]


def notebook_cells():
    return json.loads((ROOT/'notebooks/03_eda/eda.ipynb').read_text(encoding='utf8'))['cells']


def function_node(cell, name):
    return next(n for n in ast.parse(''.join(cell['source'])).body
                if isinstance(n,ast.FunctionDef) and n.name==name)


def load_nodes(nodes, namespace):
    exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),
                 '<control de mapas con datos artificiales>','exec'),namespace)


class TestEdaMapCache(unittest.TestCase):
    def test_png_reuse_and_force_flag(self):
        with tempfile.TemporaryDirectory() as folder:
            maps=Path(folder)
            (maps/'mapa_prueba.png').write_bytes(b'cached png')
            ns={'DIRS':{'mapas':maps},'safe_name':safe_name,'REHACER_MAPAS':False,
                'display':Mock(),'Image':lambda filename:filename,'manifest':[]}
            load_nodes([function_node(notebook_cells()[31],'mostrar_mapa_existente')],ns)
            self.assertTrue(ns['mostrar_mapa_existente']('mapa_prueba',['x']))
            self.assertEqual(len(ns['manifest']),1)
            ns['display'].assert_called_once()
            ns['REHACER_MAPAS']=True
            self.assertFalse(ns['mostrar_mapa_existente']('mapa_prueba',['x']))
            ns['REHACER_MAPAS']=False
            self.assertFalse(ns['mostrar_mapa_existente']('mapa_ausente',['x']))
            self.assertEqual((maps/'mapa_prueba.png').read_bytes(),b'cached png')

    def test_record_map_cache_returns_before_calculations(self):
        ns={'plan_output':Mock(),'mostrar_mapa_existente':Mock(return_value=True)}
        load_nodes([function_node(notebook_cells()[48],'record_location_map')],ns)
        # No se proporciona panel ni geometría: si intenta calcularlos, la prueba falla.
        ns['record_location_map']('x','unidad','fondo','mapa_prueba')
        ns['plan_output'].assert_called_once_with('mapas','mapa_prueba',['x'])
        ns['mostrar_mapa_existente'].assert_called_once_with('mapa_prueba',['x'])

    def test_all_gifs_cached_do_not_touch_data(self):
        with tempfile.TemporaryDirectory() as folder:
            maps=Path(folder)
            expected=[maps/f'mapa_x_{view}_2024.gif' for view in ['region','zoom_hallazgos']]
            for path in expected:path.write_bytes(b'cached gif')
            # None demuestra que ni panel, geometría ni calendario se consultan con ambos GIF guardados.
            with patch('matplotlib.animation.FuncAnimation') as render:
                self.assertEqual(animated_maps(None,None,'x',None,maps),expected)
            render.assert_not_called()
            self.assertTrue(all(p.read_bytes()==b'cached gif' for p in expected))

    def test_partial_gif_cache_and_forced_regeneration(self):
        panel=pd.DataFrame({'grid_id':['a','a'],'epiweek':[1,2],RESPONSE:[1,2],'tmean_c':[10.,20.]})
        geo=gpd.GeoDataFrame({'grid_id':['a']},geometry=[box(0,0,1,1)],crs='EPSG:4326')
        calendar=pd.DataFrame({'epiweek':[1,2]})
        for overwrite in [False,True]:
            with self.subTest(overwrite=overwrite),tempfile.TemporaryDirectory() as folder:
                maps=Path(folder)
                expected=[maps/f'mapa_tmean_c_{view}_2024.gif' for view in ['region','zoom_hallazgos']]
                expected[0].write_bytes(b'cached region')
                if overwrite:expected[1].write_bytes(b'cached zoom')
                def save(path,**kwargs):Path(path).write_bytes(b'generated')
                animation=Mock();animation.save.side_effect=save
                with patch('matplotlib.animation.FuncAnimation',return_value=animation) as render, \
                     patch('matplotlib.animation.PillowWriter'), \
                     patch('src.eda_common.prepare_report_figure',return_value=[]):
                    self.assertEqual(animated_maps(panel,geo,'tmean_c',calendar,maps,overwrite=overwrite),expected)
                self.assertEqual(render.call_count,2 if overwrite else 1)
                self.assertEqual(expected[0].read_bytes(),b'generated' if overwrite else b'cached region')
                self.assertEqual(expected[1].read_bytes(),b'generated')

    def test_setup_preserves_maps_only_when_reusing(self):
        tree=ast.parse(''.join(notebook_cells()[2]['source']))
        cleanup=next(n for n in tree.body if isinstance(n,ast.For) and isinstance(n.target,ast.Name)
                     and n.target.id=='output_dir')
        import shutil
        for overwrite in [False,True]:
            with self.subTest(overwrite=overwrite),tempfile.TemporaryDirectory() as folder:
                root=Path(folder);figures=root/'outputs/figures/eda';tables=root/'outputs/tables/eda'
                maps=figures/'mapas';other=figures/'series_temporales'
                for d in [maps,other,tables]:d.mkdir(parents=True,exist_ok=True)
                (maps/'cached.png').write_bytes(b'map')
                (other/'old.png').write_bytes(b'other')
                (tables/'old.csv').write_text('old',encoding='utf8')
                load_nodes([cleanup],{'ROOT':root,'EDA_FIGURES':figures,'EDA_TABLES':tables,
                    'DIRS':{'mapas':maps},'REHACER_MAPAS':overwrite,'shutil':shutil})
                self.assertEqual((maps/'cached.png').exists(),not overwrite)
                self.assertFalse(other.exists())
                self.assertFalse((tables/'old.csv').exists())


if __name__=='__main__':
    unittest.main()
