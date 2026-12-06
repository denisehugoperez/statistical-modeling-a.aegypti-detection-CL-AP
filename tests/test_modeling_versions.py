"""Configuración raw/popw con datos artificiales; nunca ejecuta el pipeline."""
import ast
import json
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from src.modeling import (DOMAINS, KEY, RESPONSE, INDEPENDENT_CANDIDATES,
                          DISTRIBUTIONS, candidate_columns, get_domains, sample_fingerprint)
from src.paths import EDA_TABLES, MODELING_TABLES, MODELING_FIGURES, SPEARMAN_MODELING

ROOT = Path(__file__).resolve().parents[1]


def notebook(version):
    return json.loads((ROOT / f'notebooks/04_modeling/modeling_{version}.ipynb').read_text(encoding='utf8'))


def assigned_nodes(cell, names):
    return [n for n in ast.parse(''.join(cell['source'])).body
            if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id in names for t in n.targets)]


class TestModelingVersions(unittest.TestCase):
    def setUp(self):
        self.raw = [c for group in get_domains('raw').values() for c in group]
        self.popw = [c for group in DOMAINS.values() for c in group]
        self.columns = list(dict.fromkeys([*KEY, RESPONSE, *self.raw, *self.popw, *INDEPENDENT_CANDIDATES]))

    def test_domains_default_and_counts(self):
        self.assertEqual(get_domains(), DOMAINS)
        for version in ('popw', 'raw'):
            domains = get_domains(version)
            self.assertEqual([len(v) for v in domains.values()], [15,15,5,15,5,3])
            self.assertEqual(len(candidate_columns(self.columns, version)), 61)
            self.assertEqual(domains['altitud'], DOMAINS['altitud'])
        self.assertEqual(candidate_columns(self.columns), candidate_columns(self.columns, 'popw'))
        self.assertEqual(get_domains('raw')['temperatura'][1], 'tmean_c_lag_1')

    def test_explicit_candidates_exclude_other_version_and_metadata(self):
        columns = self.columns + ['geometry', 'new_flag', 'eggs', 'confirmed_cases', 'population_weight']
        for version in ('popw', 'raw'):
            actual = candidate_columns(columns, version)
            expected = [c for group in get_domains(version).values() for c in group] + INDEPENDENT_CANDIDATES
            self.assertEqual(set(actual), set(expected))
            self.assertEqual(actual, [c for c in columns if c in expected])
            self.assertTrue(all(c in actual for c in INDEPENDENT_CANDIDATES))
        with self.assertRaisesRegex(ValueError, 'desconocida'):
            get_domains('other')
        with self.assertRaisesRegex(ValueError, 'desconocida'):
            candidate_columns(columns, 'other')
        with self.assertRaisesRegex(ValueError, 'tmin_c'):
            candidate_columns([c for c in columns if c != 'tmin_c'], 'raw')

    def test_synthetic_common_sample_hash_and_pair_counts(self):
        data = pd.DataFrame({c: np.arange(1.,5.) * (j+1) for j,c in enumerate(self.columns)})
        data[RESPONSE] = [1,2,3,4]
        common = sample_fingerprint(data, [*KEY, RESPONSE])
        hashes = []
        for version in ('popw','raw'):
            cols = [RESPONSE, *candidate_columns(data.columns, version)]
            values = data[cols]
            hashes.append(sample_fingerprint(data, cols))
            self.assertEqual(values.corr(method='spearman').shape, (62,62))
            self.assertEqual(sample_fingerprint(data, [*KEY, RESPONSE]), common)
        self.assertNotEqual(*hashes)
        changed = data.copy()
        changed.loc[0,RESPONSE] = 9
        self.assertNotEqual(sample_fingerprint(changed,[*KEY,RESPONSE]), common)
        self.assertNotEqual(sample_fingerprint(data.iloc[::-1],[*KEY,RESPONSE]), common)
        # Un faltante afecta sus pares, sin eliminar la fila para las otras variables.
        cols = [RESPONSE,*candidate_columns(data.columns,'raw')]
        values=data[cols].copy()
        values.iloc[0,1]=np.nan
        valid=values.notna().to_numpy(dtype=np.int64)
        counts=pd.DataFrame(valid.T @ valid,index=cols,columns=cols)
        self.assertEqual(counts.iloc[0,0],4)
        self.assertEqual(counts.iloc[0,1],3)

    def test_paths_share_eda_and_separate_model_products(self):
        self.assertNotEqual(MODELING_TABLES['popw'], MODELING_TABLES['raw'])
        self.assertNotEqual(MODELING_FIGURES['popw'], MODELING_FIGURES['raw'])
        self.assertEqual(SPEARMAN_MODELING['popw']['matriz'], EDA_TABLES/'spearman_modelamiento.csv')
        self.assertEqual(SPEARMAN_MODELING['raw']['matriz'], EDA_TABLES/'spearman_modelamiento_raw.csv')
        for version in ('popw','raw'):
            self.assertTrue(all(p.parent==EDA_TABLES for p in SPEARMAN_MODELING[version].values()))

    def test_notebooks_only_have_permitted_source_differences_and_matching_profiles(self):
        popw,raw=notebook('popw'),notebook('raw')
        self.assertEqual(len(popw['cells']),len(raw['cells']))
        differences=[i for i,(a,b) in enumerate(zip(popw['cells'],raw['cells'])) if a['source']!=b['source']]
        self.assertEqual(differences,[0,4])
        self.assertEqual(popw['cells'][0]['source'][1:],raw['cells'][0]['source'][1:])
        for version,nb in [('popw',popw),('raw',raw)]:
            ns={'VERSION_PREDICTORES':version}
            nodes=assigned_nodes(nb['cells'][13], {'CASOS_PERFIL'})
            exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),'<configuracion sintética>','exec'),ns)
            for case in ns['CASOS_PERFIL']:
                self.assertTrue(case=='solo_intercepto' or case in candidate_columns(self.columns,version))
            self.assertEqual(len(ns['CASOS_PERFIL']),9)
        # Los contadores y salidas cambian cuando Denise ejecuta raw; no definen su configuración.

    def test_pending_branches_never_inherit_stepwise_or_interpretation(self):
        for version in ['popw','raw']:
            nb=notebook(version)
            results={'NB1': {'candidatas_habilitadas':None,'unidades_seleccion':{}},
                     'NB2': {'candidatas_habilitadas':['population'], 'unidades_seleccion':{'population':['population']}}}
            ns={'resultados_filtro':results,'DISTRIBUTIONS':DISTRIBUTIONS,
                'CANDIDATAS_APROBADAS':{'NB1':['antigua']},'ajustes':{'NB1':'modelo antiguo'},
                'ajustes_autorizados':{'NB1':'modelo antiguo'},'INTERPRETAR':{'NB1':True}}
            names={'CANDIDATAS_APROBADAS','listas_stepwise','unidades_stepwise','INTERPRETAR'}
            nodes=assigned_nodes(nb['cells'][17],names)
            # La asignación múltiple reinicia todos los resultados y permisos de la corrida anterior.
            nodes=[n for n in ast.parse(''.join(nb['cells'][17]['source'])).body
                   if isinstance(n,ast.Assign) and any(isinstance(t,ast.Tuple) and
                       any(isinstance(e,ast.Name) and e.id=='ajustes' for e in t.elts) for t in n.targets)]+nodes
            nodes+=assigned_nodes(nb['cells'][28],{'INTERPRETAR'})
            exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),'<ramas sintéticas>','exec'),ns)
            self.assertEqual(set(ns['listas_stepwise']),{'NB2'})
            self.assertIsNone(ns['CANDIDATAS_APROBADAS']['NB1'])
            self.assertEqual(ns['ajustes'],{})
            self.assertEqual(ns['ajustes_autorizados'],{})
            self.assertFalse(any(ns['INTERPRETAR'].values()))
            source=''.join(nb['cells'][17]['source'])
            self.assertNotIn('DOMINIOS_EXCLUIDOS',source)

    def test_simple_notebook_scope_and_isolated_outputs(self):
        nb=json.loads((ROOT/'notebooks/04_modeling/modeling_simple.ipynb').read_text(encoding='utf8'))
        code=''.join(''.join(c['source']) for c in nb['cells'] if c['cell_type']=='code')
        for absent in ['stepwise_truncated','filtrar_correlacion','Poisson','population','epiweek_sin',
                       'MODELING_TABLES','medias_subyacentes','to_parquet']:
            self.assertNotIn(absent,code)
        self.assertIn('INTERPRETAR = []',code)
        self.assertIn('contribution_rule=False',code)
        for version in ('popw','raw'):
            domains=get_domains(version)
            self.assertEqual(len(domains['temperatura']),15)
            self.assertEqual(len(domains['nivel_vegetacion']+domains['variabilidad_vegetacion']),20)

    def test_eda_export_is_autonomous_and_has_no_destructive_setup(self):
        eda=json.loads((ROOT/'notebooks/03_eda/eda.ipynb').read_text(encoding='utf8'))
        source=next(''.join(c['source']) for c in eda['cells'] if c['cell_type']=='code'
                    and 'modeling_metadata = {' in ''.join(c['source']))
        self.assertIn('from src.paths import',source)
        self.assertIn('SPEARMAN_MODELING',source)
        self.assertIn('modeling_common_hash',source)
        self.assertIn("for version in ('popw', 'raw')",source)
        self.assertNotIn('rmtree',source)
        self.assertNotIn('prepare_eda(',source)
        self.assertNotIn('.savefig(',source)
        visual=''.join(eda['cells'][69]['source'])
        self.assertIn('display(fig_modeling_corr)',visual)
        self.assertNotIn('.to_csv(',visual)
        self.assertNotIn('.write_text(',visual)
        self.assertNotIn('.savefig(',visual)


if __name__ == '__main__':
    unittest.main()
