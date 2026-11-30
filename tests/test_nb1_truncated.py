"""Validación de fórmulas NB1+ con datos artificiales; no lee datos ni ajusta modelos."""

from decimal import Decimal, localcontext
import json
import unittest
from unittest.mock import patch
import warnings

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from statsmodels.base.model import LikelihoodModelResults
from statsmodels.discrete.truncated_model import TruncatedLFNegativeBinomialP

from src.modeling import _TruncatedNB1, fit_truncated


def reference_log_probability(y, mu, alpha):
    """Referencia independiente: recurrencia NB ordinaria en Decimal (80 dígitos)."""
    with localcontext() as ctx:
        ctx.prec = 80
        mean, dispersion = Decimal(str(mu)), Decimal(str(alpha))
        size = mean / dispersion
        p_zero = (-size * (1 + dispersion).ln()).exp()
        probability = p_zero
        for k in range(1, int(y) + 1):
            probability *= (size + k - 1) / k * dispersion / (1 + dispersion)
        return float((probability / (1 - p_zero)).ln())


def finite_gradient(function, params, steps):
    out = np.empty(len(params))
    for j, step in enumerate(steps):
        shift = np.zeros(len(params))
        shift[j] = step
        out[j] = (function(params + shift) - function(params - shift)) / (2 * step)
    return out


class TestTruncatedNB1(unittest.TestCase):
    def setUp(self):
        # Seis observaciones ficticias, independientes de los archivos de tesis.
        self.x = pd.DataFrame({'const': np.ones(6), 'x': [-1, -.5, 0, .4, .8, 1]})
        self.y = pd.Series([1, 2, 3, 5, 8, 13])
        self.model = _TruncatedNB1(self.y, self.x)

    def test_likelihood_independent_reference_and_extremes(self):
        errors = []
        for mean, alpha in [(2, .7), (1e-12, 1e3), (1e-50, 2),
                            (2, 1e-10), (2, 1e5), (1000, .7)]:
            with self.subTest(mean=mean, alpha=alpha), warnings.catch_warnings():
                warnings.simplefilter('error', RuntimeWarning)
                params = np.array([np.log(mean), .25, alpha])
                mu = np.exp(self.x.to_numpy() @ params[:-1])
                reference = [reference_log_probability(y, m, alpha) for y, m in zip(self.y, mu)]
                actual = self.model.loglikeobs(params)
                errors.append(np.max(np.abs(actual - reference)))
                self.assertTrue(np.isfinite(actual).all())
                self.assertTrue((actual <= 0).all())
                assert_allclose(actual, reference, rtol=2e-12, atol=2e-11)
        print('Máximo error absoluto log-probabilidad frente a Decimal:', max(errors))

    def test_gradient_natural_and_log_alpha(self):
        errors, log_errors = [], []
        for mean, alpha in [(2, .7), (.1, .01), (5, 3), (1e-12, 1000)]:
            params = np.array([np.log(mean), .25, alpha])
            expected = finite_gradient(self.model.loglike, params,
                                       np.array([1e-5, 1e-5, alpha * 1e-5]))
            actual = self.model.score(params)
            errors.append(np.max(np.abs(actual - expected)))
            assert_allclose(actual, expected, rtol=2e-6, atol=2e-7)
            theta = params.copy()
            theta[-1] = np.log(alpha)
            self.model._log_alpha_fit = True
            try:
                log_score = self.model.score(theta)
                numeric = finite_gradient(self.model.loglike, theta, np.full(3, 1e-5))
                log_errors.append(np.max(np.abs(log_score - numeric)))
                assert_allclose(log_score, numeric, rtol=2e-6, atol=2e-7)
            finally:
                self.model._log_alpha_fit = False
            assert_allclose(log_score, actual * np.array([1, 1, alpha]), rtol=1e-12)
        print('Máximo error absoluto gradiente natural:', max(errors))
        print('Máximo error absoluto gradiente log(alpha):', max(log_errors))

    def test_log_alpha_gradient_near_poisson_and_machine_limits(self):
        for alpha in [1e-8, 1e-4, 1e-3]:
            theta = np.array([np.log(2), .25, np.log(alpha)])
            self.model._log_alpha_fit = True
            try:
                assert_allclose(self.model.score(theta),
                                finite_gradient(self.model.loglike, theta, np.full(3, 1e-4)),
                                rtol=2e-6, atol=2e-7)
            finally:
                self.model._log_alpha_fit = False
        for alpha in [np.exp(-700), np.exp(700)]:
            params = np.array([np.log(2), .25, alpha])
            with warnings.catch_warnings():
                warnings.simplefilter('error', RuntimeWarning)
                self.assertTrue(np.isfinite(self.model.loglikeobs(params)).all())
                self.assertTrue(np.isfinite(self.model.score_obs(params)).all())

    def test_probability_normalization_moments_and_new_exog(self):
        params = np.array([np.log(2), .25, .7])
        new_x = np.array([[1, -.3], [1, .5], [1, 1.2]])
        for exog in [None, new_x]:
            design = self.x.to_numpy() if exog is None else exog
            mu = np.exp(design @ params[:-1])
            log_p_zero = -(mu / params[-1]) * np.log1p(params[-1])
            prob_positive = -np.expm1(log_p_zero)
            predicted_mu = self.model.predict(params, exog=exog, which='mean-main')
            mean_positive = self.model.predict(params, exog=exog, which='mean')
            assert_allclose(predicted_mu, mu)
            assert_allclose(mean_positive, mu / prob_positive, rtol=1e-14)
            counts = np.arange(401)
            probabilities = self.model.predict(params, exog=exog, which='prob', y_values=counts)
            self.assertTrue(np.isfinite(probabilities).all())
            self.assertTrue(((probabilities >= 0) & (probabilities <= 1)).all())
            assert_allclose(probabilities[:, 0], 0, atol=0)
            assert_allclose(probabilities.sum(axis=1), 1, atol=2e-13)
            assert_allclose(probabilities @ counts, mean_positive, rtol=2e-13)
            variance = probabilities @ (counts**2) - mean_positive**2
            assert_allclose(self.model.predict(params, exog=exog, which='var'), variance, rtol=2e-12)
        # También comprobar la media estable cuando P(0) redondearía a uno.
        tiny = np.array([np.log(1e-50), 0, 2.0])
        assert_allclose(self.model.predict(tiny), 2 / np.log(3), rtol=1e-14)

    def test_fit_parameter_and_covariance_transformation_without_optimization(self):
        natural = np.array([np.log(2), .25, .7])
        theta = natural.copy()
        theta[-1] = np.log(natural[-1])
        covariance_theta = np.array([[.2, .01, .03], [.01, .1, -.02], [.03, -.02, .15]])

        def fixed_result(model, start_params, **kwargs):
            # Sustituto del optimizador: parámetros y covarianza conocidos, sin fit.
            self.assertTrue(model._log_alpha_fit)
            assert_allclose(start_params, theta)
            mle = LikelihoodModelResults(model, theta.copy(), covariance_theta.copy(), scale=1)
            mle.mle_retvals = {'converged': True}
            mle.mle_settings = {'optimizer': 'bfgs'}
            raw = model.result_class(model, mle)
            return model.result_class_wrapper(raw)

        with patch.object(TruncatedLFNegativeBinomialP, 'fit', fixed_result):
            result = self.model.fit(start_params=natural, method='bfgs', disp=0)
        jacobian = np.diag([1, 1, natural[-1]])
        covariance_alpha = jacobian @ covariance_theta @ jacobian.T
        self.assertFalse(self.model._log_alpha_fit)
        assert_allclose(result.params, natural)
        assert_allclose(result.cov_params(), covariance_alpha)
        assert_allclose(result.bse, np.sqrt(np.diag(covariance_alpha)))
        assert_allclose(result.llf, self.model.loglike(natural))
        assert_allclose(result.aic, -2 * result.llf + 2 * len(natural))
        assert_allclose(result.predict(), self.model.predict(natural))
        new_x = self.x.iloc[:2].copy()
        assert_allclose(result.predict(exog=new_x), self.model.predict(natural, exog=new_x))
        assert_allclose(natural, np.array([np.log(2), .25, .7]))

    def test_outside_numeric_domain_and_fit_flag_reset(self):
        self.assertTrue(np.isneginf(self.model.loglikeobs([0, 0, -1])).all())
        with self.assertRaises(ValueError):
            self.model.fit(start_params=[0, 0, -1])
        with patch.object(TruncatedLFNegativeBinomialP, 'fit', side_effect=ValueError('fallo artificial')):
            with self.assertRaises(ValueError):
                self.model.fit(start_params=[0, 0, 1])
        self.assertFalse(self.model._log_alpha_fit)

    def test_hessian_log_alpha_and_second_order_chain_rule(self):
        errors = []
        for mean, alpha in [(2, .7), (5, 3), (1e-10, 1000)]:
            natural = np.array([np.log(mean), .25, alpha])
            theta = natural.copy()
            theta[-1] = np.log(alpha)
            self.model._log_alpha_fit = True
            try:
                # Diferenciar el gradiente analítico, independiente de approx_hess(loglike).
                step = 1e-4
                shifts = np.eye(3) * step
                reference = np.column_stack([
                    (self.model.score(theta + delta) - self.model.score(theta - delta)) / (2 * step)
                    for delta in shifts])
                hessian_theta = self.model.hessian(theta)
                errors.append(np.max(np.abs(hessian_theta - reference)))
                assert_allclose(hessian_theta, reference, rtol=2e-5, atol=3e-5)
                assert_allclose(hessian_theta, hessian_theta.T, rtol=0, atol=1e-12)
            finally:
                self.model._log_alpha_fit = False
            if mean >= 1:
                jacobian = np.diag([1, 1, alpha])
                transformed = jacobian @ self.model.hessian(natural) @ jacobian.T
                # Segunda derivada de exp(tau): término adicional fuera del óptimo.
                transformed[-1, -1] += alpha * self.model.score(natural)[-1]
                assert_allclose(hessian_theta, transformed, rtol=2e-5, atol=3e-5)
        print('Máximo error absoluto Hessiana theta frente a diferencias del gradiente:', max(errors))

    def test_audit_survives_missing_or_indefinite_covariance(self):
        params = np.array([np.log(2), .25, .7])
        for covariance, message in [
            (None, 'covariance'),
            (np.array([[1., 2., 0.], [2., 1., 0.], [0., 0., 1.]]), 'definida positiva'),
        ]:
            def fixed_result(model, start_params, **kwargs):
                mle = LikelihoodModelResults(model, np.array(start_params), covariance, scale=1)
                mle.mle_retvals = {'converged': True, 'warnflag': 0, 'gopt': np.zeros(3)}
                mle.mle_settings = {'optimizer': 'bfgs'}
                return model.result_class_wrapper(model.result_class(model, mle))

            with patch.object(TruncatedLFNegativeBinomialP, 'fit', fixed_result):
                result, audit = fit_truncated(self.y, self.x[['x']], ['x'], 'NB1', start_params=params)
            self.assertIsNone(result)
            self.assertFalse(audit['valido'])
            self.assertIn(message, audit['motivo_rechazo'])
            assert_allclose(audit['intercepto'], params[0])
            assert_allclose(audit['alpha'], params[-1])
            self.assertTrue(np.isfinite(audit['norma_gradiente_total_2']))
            self.assertTrue(np.isfinite(audit['mu_mediana']))
            self.assertTrue(np.isfinite(audit['media_positiva_mediana']))
            self.assertEqual(json.loads(audit['nombres_theta']), ['const', 'x', 'log_alpha'])
            information = np.array(json.loads(audit['informacion_observada_theta']))
            assert_allclose(json.loads(audit['informacion_autovalores']), np.linalg.eigvalsh(information))
            assert_allclose(audit['norma_gradiente_promedio_inf'],
                            np.linalg.norm(self.model.score(params) * [1, 1, params[-1]] / len(self.y), ord=np.inf))
            self.assertEqual(len(json.loads(audit['mu_por_registro'])), len(self.y))
            self.assertFalse(audit['covarianza_definida_positiva'])
            self.assertEqual(audit['covarianza_disponible'], covariance is not None)


if __name__ == '__main__':
    unittest.main()
