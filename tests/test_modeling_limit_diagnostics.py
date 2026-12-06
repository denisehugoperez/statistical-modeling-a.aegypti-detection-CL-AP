"""Controles pequeños con entradas artificiales; nunca leen datos de tesis."""
import json
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy import stats
from numpy.testing import assert_allclose

from src.modeling import (_TruncatedNB1, logseries_logpmf, fit_logseries_reference,
                          multistart_config, fit_multistart_truncated,
                          stepwise_truncated, nb_fixed_intercept, profile_nb_intercept,
                          filtrar_correlacion, UMBRAL_SPEARMAN, BLOQUE_ESTACIONAL,
                          select_domain_representatives)


# Campos que fit_truncated siempre devuelve y que el resumen del multistart copia.
CAMPOS = dict(n_parametros=3, intercepto=0., alpha=1., mu_mediana=1., media_positiva_mediana=1.)


class TestLimitDiagnostics(unittest.TestCase):
    def setUp(self):
        self.y = pd.Series([1, 1, 2, 3, 5, 8])
        self.z = pd.DataFrame({'x': [-1., -.5, 0., .4, .8, 1.]})

    def test_logseries_reference_safe_and_extreme(self):
        for tau in [-4., 0., 2., 5.]:
            theta = np.exp(-np.logaddexp(0., -tau))
            assert_allclose(logseries_logpmf(self.y, tau), stats.logser.logpmf(self.y, theta), atol=1e-12)
        for tau in [-1000., -100., 100., 1000.]:
            actual = logseries_logpmf(self.y, tau)
            self.assertTrue(np.isfinite(actual).all())
            self.assertTrue((actual <= 0).all())
        result = fit_logseries_reference(self.y)
        self.assertTrue(result['convergencia'])
        self.assertFalse(result['advertencias'])
        assert_allclose(result['media_ajustada'], self.y.mean(), rtol=3e-7)
        assert_allclose(result['media_ajustada'], stats.logser.mean(result['theta']), rtol=1e-12)
        assert_allclose(result['log_verosimilitud'], stats.logser.logpmf(self.y, result['theta']).sum(), atol=1e-11)
        assert_allclose(result['media_ajustada'], result['media_observada'], atol=1e-6)

    def test_fixed_intercept_matches_full_model_and_free_gradient(self):
        design = self.z.copy()
        design.insert(0, 'const', 1.)
        model = _TruncatedNB1(self.y, design)
        intercept, free = .2, np.array([.3, np.log(.7)])
        llf, gradient, natural = nb_fixed_intercept(model, intercept, free)
        assert_allclose(llf, model.loglike(natural))
        assert_allclose(natural, [.2, .3, .7])
        h = 1e-5
        numerical = np.array([(nb_fixed_intercept(model, intercept, free + delta)[0]
                              - nb_fixed_intercept(model, intercept, free - delta)[0]) / (2*h)
                             for delta in np.eye(len(free)) * h])
        assert_allclose(gradient, numerical, atol=2e-8)
        assert_allclose(model.predict(natural, which='mean-main'), np.exp(design.to_numpy() @ natural[:-1]))
        new_x = np.array([[1., -.2], [1., .8]])
        mu = np.exp(new_x @ natural[:-1])
        assert_allclose(model.predict(natural, exog=new_x),
                        mu / (-np.expm1(-mu / natural[-1] * np.log1p(natural[-1]))))
        self.assertFalse(model._log_alpha_fit)

    def test_scalar_profile_reoptimizes_only_log_alpha(self):
        # Búsqueda escalar pequeña exclusivamente sobre los seis conteos ficticios.
        points, attempts = profile_nb_intercept(self.y, self.z, [], [-1., 0.],
                                                 starts={'a': [-1., .5], 'b': [0., 2.]})
        self.assertEqual(len(points), 2)
        self.assertEqual(len(attempts), 4)
        self.assertTrue(np.isfinite(points.llf_perfil).all())
        for row in attempts.itertuples():
            import json
            params = json.loads(row.parametros)
            self.assertEqual(len(params), 2)  # b fijo y alpha, sin segunda constante libre.
            self.assertEqual(params[0], row.intercepto_fijo)
            self.assertGreater(params[-1], 0)

    def test_multistart_preserves_invalid_better_finite_point(self):
        starts = {'a': [0., 0., 1.], 'b': [1., 0., 2.]}
        results = [SimpleNamespace(aic=26.), None]
        rows = [dict(log_verosimilitud=-10., AIC=26., valido=True, convergencia=True,
                     motivo_rechazo='', advertencias='', parametros='[0,0,1]', **CAMPOS),
                dict(log_verosimilitud=-9., AIC=24., valido=False, convergencia=True,
                     motivo_rechazo='Sin covarianza', advertencias='', parametros='[1,0,2]', **CAMPOS)]
        with patch('src.modeling.fit_truncated', side_effect=list(zip(results, rows))) as mocked:
            best, attempts, summary = fit_multistart_truncated(self.y, self.z, ['x'], 'NB1', starts)
        self.assertIs(best, results[0])
        self.assertEqual(mocked.call_count, 2)
        self.assertEqual(summary['llf_valida'], -10.)
        self.assertEqual(summary['llf_finita'], -9.)
        self.assertEqual(summary['n_validos'], 1)
        self.assertEqual(len(attempts), 2)
        self.assertTrue(summary['supera_tolerancia_llf'])  # -9 supera a -10 por más de 1e-3.
        self.assertTrue(attempts.loc[1, 'mejor_finito'])
        for distribution, count in [('NB1',4), ('NB2',3), ('Poisson',2)]:
            self.assertEqual(len(multistart_config(self.y, ['x'], distribution)), count)

    def test_slope_profile_changes_free_parameters_not_a_fixed_slice(self):
        starts = {'a': [0., .3, .7], 'b': [0., -.2, 1.]}
        points, attempts = profile_nb_intercept(self.y, self.z, ['x'], [.2], starts=starts)
        self.assertEqual(len(attempts), 2)
        self.assertTrue(np.isfinite(points.llf_perfil).all())
        for row in attempts.itertuples():
            import json
            fitted = np.array(json.loads(row.parametros))
            self.assertEqual(fitted[0], .2)
            self.assertGreater(np.linalg.norm(fitted[1:] - np.array(starts[row.inicio][1:])), 1e-3)

    def test_tolerance_never_validates_missing_covariance(self):
        rows = [dict(log_verosimilitud=-10., AIC=26., valido=True, convergencia=True,
                     motivo_rechazo='', advertencias='', parametros='[0,0,1]', **CAMPOS),
                dict(log_verosimilitud=-9.99965, AIC=25.9993, valido=False, convergencia=True,
                     motivo_rechazo='Sin covarianza', advertencias='Hessiana', parametros='[1,0,2]', **CAMPOS)]
        valid = SimpleNamespace(aic=26.)
        with patch('src.modeling.fit_truncated', side_effect=[(valid,rows[0]),(None,rows[1])]):
            best, attempts, summary = fit_multistart_truncated(self.y,self.z,['x'],'NB2',
                                                              {'a':[0,0,1], 'b':[1,0,2]})
        self.assertIs(best, valid)
        self.assertFalse(summary['supera_tolerancia_llf'])
        self.assertEqual(summary['n_validos'], 1)
        self.assertEqual(attempts.loc[1,'motivo_rechazo'], 'Sin covarianza')
        self.assertFalse(attempts.loc[1,'valido'])
        self.assertTrue(attempts.loc[1,'mejor_finito'])
        self.assertTrue(attempts.loc[0,'mejor_valido'])

    def test_nb2_fixed_intercept_and_gradient_use_installed_likelihood(self):
        from statsmodels.discrete.truncated_model import TruncatedLFNegativeBinomialP
        design = self.z.copy()
        design.insert(0,'const',1.)
        model = TruncatedLFNegativeBinomialP(self.y,design,p=2,truncation=0)
        for intercept,slope,alpha in [(.2,.3,.7),(-.8,-.2,2.),(1.,.1,.2)]:
            free = np.array([slope,np.log(alpha)])
            llf,gradient,natural = nb_fixed_intercept(model,intercept,free)
            assert_allclose(llf,model.loglike(natural),atol=1e-12)
            h=1e-5
            numeric=np.array([(nb_fixed_intercept(model,intercept,free+d)[0]
                               -nb_fixed_intercept(model,intercept,free-d)[0])/(2*h)
                              for d in np.eye(2)*h])
            assert_allclose(gradient,numeric,atol=3e-7,rtol=1e-6)
            self.assertEqual(natural[0],intercept)
        points,attempts=profile_nb_intercept(self.y,self.z,[],[0.],
                                            starts={'a':[0.,1.]},distribution='NB2')
        self.assertEqual(len(attempts),1)
        self.assertEqual(len(json.loads(attempts.iloc[0].parametros)),2)  # b fijo y alpha.
        self.assertEqual(attempts.iloc[0].modelo,'NB2')
        self.assertTrue(np.isfinite(points.llf_perfil).all())

    def test_stepwise_audits_each_multistart_and_explores_removals(self):
        z=self.z.assign(w=[.2,.4,.5,.7,.8,1.])
        def fake_fit(y,z,columns,distribution):
            aic={():100.,('x',):97.,('w',):98.,('x','w'):94.}[tuple(columns)]
            info=dict(llf_valida=-aic/2,llf_finita=-aic/2,AIC_valido=aic)
            row=dict(AIC=aic,log_verosimilitud=-aic/2,n_parametros=len(columns)+2,
                     valido=True,convergencia=True,advertencias='',motivo_rechazo='',
                     inicio='ficticio',mejor_valido=True,mejor_finito=False)
            return SimpleNamespace(aic=aic),pd.DataFrame([row]),info
        with patch('src.modeling.fit_multistart_truncated',side_effect=fake_fit) as mocked:
            _,selected,history,_=stepwise_truncated(self.y,z,'NB2')
        self.assertEqual(selected,['x','w'])
        self.assertEqual(mocked.call_args_list[0].args[2],[])
        self.assertIn('eliminar',history.operacion.tolist())
        self.assertEqual(history.loc[history.aceptado&history.iteracion.gt(0),'variable'].tolist(),['x','w'])
        self.assertTrue(history.loc[history.iteracion.gt(0)&history.aceptado,'mejora_AIC'].gt(2).all())

    def test_stepwise_strict_gain_and_intercept_start_interface(self):
        def fake_fit(y, z, columns, distribution):
            aic = 100. if not columns else 98.  # Igual a 2: no aceptar.
            row = dict(AIC=aic, log_verosimilitud=-aic/2, valido=True,
                       convergencia=True, advertencias='', motivo_rechazo='',
                       inicio='artificial', mejor_valido=True, mejor_finito=True)
            return SimpleNamespace(aic=aic), pd.DataFrame([row]), row
        with patch('src.modeling.fit_multistart_truncated', side_effect=fake_fit) as mocked:
            _, selected, history, _ = stepwise_truncated(self.y, self.z, 'Poisson')
        self.assertEqual(mocked.call_args_list[0].args[2], [])
        self.assertEqual(selected, [])
        self.assertFalse(history.loc[history.iteracion.gt(0), 'aceptado'].any())



def synthetic_correlations(columns, pairs=(), n=24):
    rho=pd.DataFrame(np.eye(len(columns)),index=columns,columns=columns)
    counts=pd.DataFrame(n,index=columns,columns=columns)
    for a,b,value in pairs:
        rho.at[a,b]=rho.at[b,a]=value
    return rho,counts


class TestAutomaticCorrelationFilter(unittest.TestCase):
    def run_filter(self, columns, pairs, aics, **kwargs):
        rho,counts=synthetic_correlations(columns,pairs)
        return filtrar_correlacion(columns,rho,aics,**kwargs)

    def test_inclusive_boundary_negative_and_lower_aic_without_fitting(self):
        for value in [.7,-.7]:
            with self.subTest(value=value),patch('src.modeling.fit_multistart_truncated',side_effect=AssertionError('No ajustar')):
                result=self.run_filter(['A','B'],[('A','B',value)],{'A':20.,'B':10.})
            self.assertEqual(result['candidatas_habilitadas'],['B'])
            self.assertEqual(result['decisiones'].iloc[0].rho_spearman,value)
            self.assertEqual(result['decisiones'].iloc[0].conservada,'B')
        result=self.run_filter(['A','B'],[('A','B',np.nextafter(.7,0))],{'A':20.,'B':10.})
        self.assertEqual(result['candidatas_habilitadas'],['A','B'])
        self.assertEqual(UMBRAL_SPEARMAN,.7)

    def test_aic_tie_and_invalid_required_aic_remain_pending(self):
        for aics in [{'A':10.,'B':10.+5e-7},{'A':np.nan,'B':9.},
                     {'A':np.inf,'B':9.},{'B':9.},{'A':None,'B':9.}]:
            result=self.run_filter(['A','B'],[('A','B',.8)],aics,aic_atol=1e-6)
            self.assertEqual(result['estado'],'pendiente')
            self.assertIsNone(result['candidatas_habilitadas'])
            self.assertEqual(result['candidatas_provisionales'],['A','B'])
            self.assertEqual(result['decisiones'].iloc[0].estado,'pendiente')

    def test_missing_representative_never_silently_continues(self):
        result=self.run_filter(['A','B'],[],{'A':1.,'B':2.},pendientes=['Dominio sin representante: nivel_vegetacion'])
        self.assertIsNone(result['candidatas_habilitadas'])
        self.assertIn('nivel_vegetacion',result['incidencias'][0])

    def test_chain_skips_removed_candidates_without_recovery(self):
        result=self.run_filter(['A','B','C'],[('A','B',.9),('B','C',.8)],{'A':1.,'B':3.,'C':2.})
        self.assertEqual(result['candidatas_habilitadas'],['A','C'])
        self.assertEqual(result['decisiones'].estado.tolist(),['resuelto','omitido por eliminación previa'])

    def test_tied_pair_order_is_canonical_and_order_dependent(self):
        pairs=[('A','B',.8),('B','C',-.8)]
        first=self.run_filter(['A','B','C'],pairs,{'A':30.,'B':20.,'C':10.})
        second=self.run_filter(['C','B','A'],pairs,{'A':30.,'B':20.,'C':10.})
        self.assertEqual(first['candidatas_habilitadas'],['C'])
        self.assertEqual(second['candidatas_habilitadas'],['C','A'])
        self.assertEqual(first['decisiones'].iloc[0].variable_1,'A')
        self.assertEqual(first['decisiones'].iloc[0].variable_2,'B')
        repeat=self.run_filter(['A','B','C'],pairs,{'A':30.,'B':20.,'C':10.})
        pd.testing.assert_frame_equal(first['decisiones'],repeat['decisiones'])

    def test_seasonal_block_wins_or_loses_as_a_whole(self):
        sin,cos=BLOQUE_ESTACIONAL
        columns=['A',sin,cos]
        pairs=[('A',sin,.9),('A',cos,-.8)]
        winner=self.run_filter(columns,pairs,{'A':20.,'estacional':10.})
        self.assertEqual(winner['candidatas_habilitadas'],[sin,cos])
        self.assertEqual(winner['unidades_seleccion'],{'estacional':[sin,cos]})
        loser=self.run_filter(columns,pairs,{'A':10.,'estacional':20.})
        self.assertEqual(loser['candidatas_habilitadas'],['A'])
        self.assertEqual(loser['decisiones'].iloc[0].eliminada,'estacional')
        self.assertEqual(loser['decisiones'].iloc[1].estado,'omitido por eliminación previa')

    def test_later_conflict_with_removed_block_is_omitted(self):
        sin,cos=BLOQUE_ESTACIONAL
        result=self.run_filter(['A','B',sin,cos],[('A',sin,.9),('B',cos,.8)],{'A':1.,'estacional':2.})
        self.assertEqual(result['candidatas_habilitadas'],['A','B'])
        self.assertEqual(result['decisiones'].iloc[1].estado,'omitido por eliminación previa')

    def test_internal_block_conflict_is_pending_even_if_removed_earlier(self):
        sin,cos=BLOQUE_ESTACIONAL
        result=self.run_filter(['A',sin,cos],[('A',sin,.9),(sin,cos,.7)],{'A':1.,'estacional':2.})
        self.assertIsNone(result['candidatas_habilitadas'])
        self.assertTrue(any('interno' in item for item in result['incidencias']))
        result=self.run_filter(['A',sin],[],{'A':1.,'estacional':2.})
        self.assertIsNone(result['candidatas_habilitadas'])

    def test_final_pairs_and_input_membership(self):
        columns=['A','B','C',*BLOQUE_ESTACIONAL]
        rho,counts=synthetic_correlations(columns,[('A','B',.9),('C',BLOQUE_ESTACIONAL[0],-.8)])
        result=filtrar_correlacion(columns,rho,{'A':1.,'B':2.,'C':3.,'estacional':4.})
        final=result['candidatas_habilitadas']
        self.assertEqual(result['estado'],'resuelto')
        self.assertEqual(len(final),len(set(final)))
        self.assertTrue(set(final)<=set(columns))
        self.assertNotEqual(sum(c in final for c in BLOQUE_ESTACIONAL),1)
        self.assertTrue(all(abs(rho.at[a,b])<.7 for i,a in enumerate(final) for b in final[i+1:]))

    def test_response_excluded_and_average_tie_ranks(self):
        data=pd.DataFrame({'A':[1.,1.,2.,3.,3.,4.], 'B':[2.,2.,1.,5.,5.,4.],
                           'vector_findings':[1,2,8,3,5,6]})
        rho=data.corr(method='spearman')
        assert_allclose(rho,data.rank(method='average').corr(),atol=1e-14)
        result=filtrar_correlacion(['A','B'],rho,{'A':1.,'B':2.})
        self.assertNotIn('vector_findings',result['candidatas_provisionales'])
        self.assertFalse(result['decisiones'].variable_1.eq('vector_findings').any())


class TestSeasonalSelectionUnits(unittest.TestCase):
    def setUp(self):
        self.y=pd.Series([1,1,2,3,5,8])
        self.z=pd.DataFrame({'A':[-1.,-.5,0.,.4,.8,1.], 'B':[.2,.4,.5,.7,.8,1.],
            'epiweek_sin':[0.,1.,0.,-1.,.5,-.5], 'epiweek_cos':[1.,0.,-1.,0.,.5,.5]})

    def test_joint_entry_and_removal_with_real_column_counts(self):
        season=set(BLOQUE_ESTACIONAL)
        scores={frozenset():100.,frozenset(season):90.,frozenset(['A']):95.,frozenset(['B']):96.,
                frozenset(season|{'A'}):80.,frozenset(season|{'B'}):88.,
                frozenset(season|{'A','B'}):70.,frozenset(['A','B']):67.}
        def fake_fit(y,z,columns,distribution):
            self.assertEqual('epiweek_sin' in columns,'epiweek_cos' in columns)
            aic=scores[frozenset(columns)]
            k=len(columns)+1
            row=dict(AIC=aic,log_verosimilitud=(2*k-aic)/2,n_parametros=k,
                valido=True,convergencia=True,advertencias='',motivo_rechazo='',
                inicio='artificial',mejor_valido=True,mejor_finito=True)
            return SimpleNamespace(aic=aic),pd.DataFrame([row]),{'llf_valida':row['log_verosimilitud']}
        units={'A':['A'],'B':['B'],'estacional':list(BLOQUE_ESTACIONAL)}
        with patch('src.modeling.fit_multistart_truncated',side_effect=fake_fit) as mocked:
            _,selected,history,_=stepwise_truncated(self.y,self.z,'Poisson',selection_units=units)
        self.assertEqual(mocked.call_args_list[0].args[2],[])
        self.assertEqual(selected,['A','B'])
        accepted=history.loc[history.aceptado & history.iteracion.gt(0)]
        self.assertEqual(accepted.unidad.tolist(),['estacional','A','B','estacional'])
        self.assertEqual(accepted.operacion.tolist(),['agregar','agregar','agregar','eliminar'])
        self.assertTrue(accepted.mejora_AIC.gt(2).all())
        self.assertEqual(accepted.iloc[0].n_parametros,3)
        self.assertEqual(accepted.iloc[0].columnas_movimiento,'epiweek_sin | epiweek_cos')

    def test_block_gain_equal_to_two_is_not_accepted(self):
        def fake_fit(y,z,columns,distribution):
            aic=100. if not columns else 98.
            row=dict(AIC=aic,log_verosimilitud=-10.,n_parametros=len(columns)+1,
                valido=True,convergencia=True,advertencias='',motivo_rechazo='',
                inicio='artificial',mejor_valido=True,mejor_finito=True)
            return SimpleNamespace(aic=aic),pd.DataFrame([row]),row
        with patch('src.modeling.fit_multistart_truncated',side_effect=fake_fit):
            _,selected,history,_=stepwise_truncated(self.y,self.z[list(BLOQUE_ESTACIONAL)],'Poisson',
                                                    selection_units={'estacional':list(BLOQUE_ESTACIONAL)})
        self.assertEqual(selected,[])
        self.assertFalse(history.loc[history.iteracion.gt(0),'aceptado'].any())

    def test_legacy_calls_without_blocks_still_use_single_columns(self):
        def fake_fit(y,z,columns,distribution):
            score={():100.,('epiweek_sin',):80.,('epiweek_cos',):90.,
                   ('epiweek_sin','epiweek_cos'):85.}[tuple(columns)]
            row=dict(AIC=score,log_verosimilitud=-10.,valido=True,convergencia=True,
                advertencias='',motivo_rechazo='',inicio='artificial',mejor_valido=True,mejor_finito=True)
            return SimpleNamespace(aic=score),pd.DataFrame([row]),row
        with patch('src.modeling.fit_multistart_truncated',side_effect=fake_fit):
            _,selected,_,_=stepwise_truncated(self.y,self.z[list(BLOQUE_ESTACIONAL)],'Poisson')
        self.assertEqual(selected,['epiweek_sin'])
        with self.assertRaisesRegex(ValueError,'exactamente una vez'):
            stepwise_truncated(self.y,self.z,'Poisson',selection_units={'A':['A']})

    def test_comparison_adds_population_and_joint_season_without_new_domain(self):
        calls=[]
        def fake_fit(y,z,columns,distribution):
            calls.append(columns.copy())
            summary=dict(valido=True,AIC_valido=20.+len(columns),llf_valida=-9.,llf_finita=-9.,
                         n_parametros=len(columns)+1+int(distribution!='Poisson'))
            return object(),pd.DataFrame([dict(inicio='artificial',n_parametros=summary['n_parametros'])]),summary
        with patch('src.modeling.fit_multistart_truncated',side_effect=fake_fit):
            comparisons,reps,attempts=select_domain_representatives(self.y,self.z,'NB1',{'dominio':['A']},include_independents=True)
        self.assertEqual(calls,[[],['A'],['population'],list(BLOQUE_ESTACIONAL)])
        self.assertEqual(reps.dominio.tolist(),['dominio'])
        self.assertEqual(comparisons.set_index('candidata').at['estacional','n_parametros'],4)
        self.assertEqual(len(attempts),4)

    def test_units_without_individual_contribution_do_not_compete(self):
        # AIC_0=20. Dominio d1: A no aporta (20 >= 20), B aporta (19) -> B. Dominio d2: nada aporta.
        aics={():20.,('A',):20.,('B',):19.,('epiweek_sin',):25.,('population',):21.,
              ('epiweek_sin','epiweek_cos'):15.}
        def fake_fit(y,z,columns,distribution):
            aic=aics.get(tuple(columns),20.)
            summary=dict(valido=True,AIC_valido=aic,llf_valida=-9.,llf_finita=-9.,n_parametros=2)
            return object(),pd.DataFrame([dict(inicio='artificial')]),summary
        domains={'d1':['A','B'],'d2':['epiweek_sin']}
        with patch('src.modeling.fit_multistart_truncated',side_effect=fake_fit):
            comparisons,reps,_=select_domain_representatives(self.y,self.z,'NB1',domains,include_independents=True)
        reps=reps.set_index('dominio')
        self.assertEqual(reps.at['d1','representante'],'B')
        self.assertEqual(reps.at['d2','estado'],'sin_aporte')
        self.assertTrue(pd.isna(reps.at['d2','representante']))
        table=comparisons.set_index(['dominio','candidata'])
        self.assertIs(table.at[('independientes','population'),'aporta'],False)
        self.assertIs(table.at[('independientes','estacional'),'aporta'],True)
        self.assertTrue(comparisons.AIC_intercepto.eq(20.).all())

    def test_without_contribution_rule_ties_keep_canonical_order(self):
        # AIC_0=20: ninguna aporta, pero sin la regla compiten; B y A empatan -> 'empate' en orden canónico.
        def fake_fit(y,z,columns,distribution):
            aic={():20.,('B',):25.,('A',):25.+5e-7,('epiweek_sin',):30.}[tuple(columns)]
            return object(),pd.DataFrame([dict(inicio='x')]),dict(valido=True,AIC_valido=aic,n_parametros=2)
        with patch('src.modeling.fit_multistart_truncated',side_effect=fake_fit):
            _,reps,_=select_domain_representatives(self.y,self.z,'NB1',{'d1':['B','A'],'d2':['epiweek_sin']},
                                                   contribution_rule=False)
        reps=reps.set_index('dominio')
        self.assertEqual(reps.at['d1','estado'],'empate')
        self.assertEqual(reps.at['d1','candidatas_empatadas'],'B | A')
        self.assertEqual(reps.at['d2','representante'],'epiweek_sin')

    def test_fit_aic_counts_three_seasonal_betas_plus_nb_dispersion(self):
        from src.modeling import fit_truncated
        for distribution,cls in [('Poisson','TruncatedLFPoisson'),('NB1','_TruncatedNB1'),('NB2','TruncatedLFNegativeBinomialP')]:
            names=['const',*BLOQUE_ESTACIONAL]+([] if distribution=='Poisson' else ['alpha'])
            params=pd.Series([0.,.1,.2]+([] if distribution=='Poisson' else [1.]),index=names)
            covariance=pd.DataFrame(np.eye(len(names)),index=names,columns=names)
            result=SimpleNamespace(params=params,llf=-10.,aic=20.+2*len(names),
                mle_retvals={'converged':True},cov_params=lambda:covariance,
                predict=lambda which:np.repeat(1.5 if which=='mean-main' else 2.,len(self.y)))
            with patch(f'src.modeling.{cls}.fit',return_value=result),patch('src.modeling._min_eigen_information',return_value=1.):
                fitted,info=fit_truncated(self.y,self.z,list(BLOQUE_ESTACIONAL),distribution,
                                         start_params=np.r_[0.,0.,0.,[] if distribution=='Poisson' else [1.]])
            self.assertIs(fitted,result)
            self.assertEqual(info['n_parametros'],3 if distribution=='Poisson' else 4)
            self.assertEqual(info['AIC'],-2*info['log_verosimilitud']+2*info['n_parametros'])


if __name__ == '__main__':
    unittest.main()
