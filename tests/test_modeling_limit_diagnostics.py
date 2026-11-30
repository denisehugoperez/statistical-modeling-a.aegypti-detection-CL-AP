"""Controles pequeños con entradas artificiales; nunca leen datos de tesis."""
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy import stats
from numpy.testing import assert_allclose

from src.modeling import (_TruncatedNB1, logseries_logpmf, fit_logseries_reference,
                          nb1_fixed_intercept, profile_nb1_intercept,
                          multistart_config, fit_multistart_truncated,
                          stepwise_truncated, comparar_llf, TOL_LLF_NUMERICA,
                          nb_fixed_intercept, profile_nb_intercept, DOMAINS,
                          candidatas_rama, validar_rama_exploratoria,
                          interpretacion_autorizada)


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
        assert_allclose(result['diferencia_llf_scipy'], 0, atol=1e-11)
        assert_allclose(result['diferencia_media_observada'], 0, atol=1e-6)
        boundary = fit_logseries_reference(np.ones(4))
        self.assertFalse(boundary['convergencia'])
        self.assertIn('Sin máximo finito', boundary['incidencias'])

    def test_fixed_intercept_matches_full_model_and_free_gradient(self):
        design = self.z.copy()
        design.insert(0, 'const', 1.)
        model = _TruncatedNB1(self.y, design)
        intercept, free = .2, np.array([.3, np.log(.7)])
        llf, gradient, natural = nb1_fixed_intercept(model, intercept, free)
        assert_allclose(llf, model.loglike(natural))
        assert_allclose(natural, [.2, .3, .7])
        h = 1e-5
        numerical = np.array([(nb1_fixed_intercept(model, intercept, free + delta)[0]
                              - nb1_fixed_intercept(model, intercept, free - delta)[0]) / (2*h)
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
        points, attempts = profile_nb1_intercept(self.y, self.z, [], [-1., 0.],
                                                 starts={'a': [-1., .5], 'b': [0., 2.]})
        self.assertEqual(len(points), 2)
        self.assertEqual(len(attempts), 4)
        self.assertTrue(np.isfinite(points.llf_perfil).all())
        for row in attempts.itertuples():
            import json
            params = json.loads(row.parametros_alpha)
            self.assertEqual(len(params), 2)  # b fijo y alpha, sin segunda constante libre.
            self.assertEqual(params[0], row.intercepto_fijo)
            self.assertGreater(params[-1], 0)

    def test_multistart_preserves_invalid_better_finite_point(self):
        starts = {'a': [0., 0., 1.], 'b': [1., 0., 2.]}
        results = [SimpleNamespace(aic=26.), None]
        rows = [dict(log_verosimilitud=-10., AIC=26., valido=True, convergencia=True,
                     motivo_rechazo='', advertencias='', parametros_alpha='[0,0,1]'),
                dict(log_verosimilitud=-9., AIC=24., valido=False, convergencia=True,
                     motivo_rechazo='Sin covarianza', advertencias='', parametros_alpha='[1,0,2]')]
        with patch('src.modeling.fit_truncated', side_effect=list(zip(results, rows))) as mocked:
            best, attempts, summary = fit_multistart_truncated(self.y, self.z, ['x'], 'NB1', starts)
        self.assertIs(best, results[0])
        self.assertEqual(mocked.call_count, 2)
        self.assertEqual(summary['llf_valida'], -10.)
        self.assertEqual(summary['llf_finita'], -9.)
        self.assertEqual(summary['n_validos'], 1)
        self.assertEqual(len(attempts), 2)
        self.assertEqual(summary['estado_revision_humana'], 'pendiente')
        for distribution, count in [('NB1',4), ('NB2',3), ('Poisson',2)]:
            self.assertEqual(len(multistart_config(self.y, ['x'], distribution)), count)

    def test_slope_profile_changes_free_parameters_not_a_fixed_slice(self):
        starts = {'a': [0., .3, .7], 'b': [0., -.2, 1.]}
        points, attempts = profile_nb1_intercept(self.y, self.z, ['x'], [.2], starts=starts)
        self.assertEqual(len(attempts), 2)
        self.assertTrue(np.isfinite(points.llf_perfil).all())
        for row in attempts.itertuples():
            import json
            fitted = np.array(json.loads(row.parametros_alpha))
            self.assertEqual(fitted[0], .2)
            self.assertGreater(np.linalg.norm(fitted[1:] - np.array(starts[row.inicio][1:])), 1e-3)

    def test_numeric_tolerance_inside_outside_and_raw_differences(self):
        for difference in [0., 3.504e-4, -6.2e-7, TOL_LLF_NUMERICA, -TOL_LLF_NUMERICA]:
            actual = comparar_llf(difference, 0.)
            self.assertEqual(actual['diferencia_llf'], difference)
            self.assertFalse(actual['supera_tolerancia_llf'])
            self.assertEqual(actual['evaluacion_llf'], 'diferencia dentro de tolerancia numérica')
        self.assertTrue(comparar_llf(.00101, 0.)['supera_tolerancia_llf'])
        self.assertFalse(comparar_llf(-.00101, 0.)['supera_tolerancia_llf'])
        self.assertTrue(comparar_llf(0., -.00101)['supera_tolerancia_llf'])  # D negativo.
        self.assertEqual(comparar_llf(np.nan, 0.)['evaluacion_llf'], 'no comparable')

    def test_tolerance_never_validates_missing_covariance(self):
        rows = [dict(log_verosimilitud=-10., AIC=26., valido=True, convergencia=True,
                     motivo_rechazo='', advertencias='', parametros_alpha='[0,0,1]'),
                dict(log_verosimilitud=-9.99965, AIC=25.9993, valido=False, convergencia=True,
                     motivo_rechazo='Sin covarianza', advertencias='Hessiana', parametros_alpha='[1,0,2]')]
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
        self.assertEqual(attempts.iloc[0].n_parametros_libres,1)
        self.assertEqual(attempts.iloc[0].modelo,'NB2')
        self.assertTrue(np.isfinite(points.llf_perfil).all())

    def test_manual_domain_exclusion_and_independent_interpretation_gate(self):
        # Representantes artificiales: no son elecciones sobre la muestra de tesis.
        reps=pd.DataFrame([dict(dominio=d,representante=v[0],estado='seleccionado')
                           for d,v in DOMAINS.items()])
        reps.loc[reps.dominio.eq('nivel_vegetacion'),['representante','estado']]=[None,'empate']
        review={'estado':'resuelta','clasificacion':'no resuelto','justificacion':'Decisión ficticia',
                'incidencias_resueltas':True,'exclusiones_dominios':[]}
        self.assertIsNone(candidatas_rama(reps,'NB1',review)[0])
        exclusion={'dominio':'nivel_vegetacion','aprobada':False,'justificacion':'Ejemplo ficticio'}
        review['exclusiones_dominios']=[exclusion]
        self.assertIsNone(candidatas_rama(reps,'NB1',review)[0])
        exclusion['aprobada']=True
        candidates,issues=candidatas_rama(reps,'NB1',review)
        self.assertFalse(issues)
        self.assertEqual(len(candidates),8)  # Cinco dominios y tres independientes.
        self.assertFalse(validar_rama_exploratoria(reps,'NB1',review,candidates,True,['Empate revisado']))
        self.assertTrue(validar_rama_exploratoria(reps,'NB1',review,None,True,[]))
        self.assertTrue(validar_rama_exploratoria(reps,'NB1',review,candidates,False,[]))
        self.assertIsNone(candidatas_rama(reps,'NB2',review)[0])
        self.assertFalse(interpretacion_autorizada(review))
        final={'clasificacion':'indicios de borde','justificacion':'Ejemplo', 'autorizar_interpretacion':True}
        self.assertTrue(interpretacion_autorizada(final))
        self.assertFalse(interpretacion_autorizada({**final,'justificacion':''}))
        self.assertFalse(interpretacion_autorizada({**final,'autorizar_interpretacion':None}))
        self.assertFalse(interpretacion_autorizada({**final,'clasificacion':None}))

    def test_stepwise_audits_each_multistart_and_explores_removals(self):
        z=self.z.assign(w=[.2,.4,.5,.7,.8,1.])
        def fake_fit(y,z,columns,distribution):
            aic={():100.,('x',):97.,('w',):98.,('x','w'):94.}[tuple(columns)]
            info=dict(llf_valida=-aic/2,llf_finita=-aic/2+.00035,AIC_valido=aic,
                      **comparar_llf(.00035,0.))
            row=dict(AIC=aic,log_verosimilitud=-aic/2,n_parametros=len(columns)+2,
                     valido=True,convergencia=True,advertencias='',motivo_rechazo='',
                     inicio='ficticio',mejor_valido=True,mejor_finito=False)
            return SimpleNamespace(aic=aic),pd.DataFrame([row]),info
        with patch('src.modeling.fit_multistart_truncated',side_effect=fake_fit) as mocked:
            _,selected,history,_=stepwise_truncated(self.y,z,'NB2')
        self.assertEqual(selected,['x','w'])
        self.assertEqual(mocked.call_args_list[0].args[2],[])
        self.assertIn('eliminar',history.operacion.tolist())
        self.assertTrue(history.procedimiento.eq('stepwise exploratorio').all())
        self.assertFalse(history.supera_tolerancia_llf.any())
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


if __name__ == '__main__':
    unittest.main()
