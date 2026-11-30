"""Representantes por dominios, stepwise y diagnóstico de conteos truncados."""

import hashlib
import json
import warnings

import numpy as np
import pandas as pd
from scipy import stats, optimize
from scipy.special import exprel, gammaln
from statsmodels.discrete.truncated_model import TruncatedLFNegativeBinomialP

from src.eda_common import split_column

FAMILIES_POPW = (
    'tmean_c', 'tmin_c', 'tmax_c', 'rh_mean', 'rh_min', 'rh_max', 'tp_sum',
    'ndvi_mean', 'ndvi_max', 'ndvi_min', 'ndvi_std',
)
KEY = ['grid_id', 'year', 'epiweek']
RESPONSE = 'vector_findings'
EXCLUDED = {*KEY, RESPONSE, 'eggs', 'larvae', 'pupae', 'adults',
            'total_records', 'reporting_centers', 'confirmed_cases',
            'population_weight', 'koppen_class'}

# Cinco opciones temporales por base; la altitud no tiene transformaciones.
DOMAIN_BASES = {
    'temperatura': ('tmean_c', 'tmin_c', 'tmax_c'),
    'humedad': ('rh_mean', 'rh_min', 'rh_max'),
    'precipitacion': ('tp_sum',),
    'nivel_vegetacion': ('ndvi_mean', 'ndvi_min', 'ndvi_max'),
    'variabilidad_vegetacion': ('ndvi_std',),
}
DOMAINS = {
    domain: [f'{base}{suffix}_popw' for base in bases
             for suffix in ('', '_lag_1', '_lag_2', '_lag_4', '_rolling_mean_4')]
    for domain, bases in DOMAIN_BASES.items()
}
DOMAINS['altitud'] = ['elevation_min', 'elevation_mean', 'elevation_max']
INDEPENDENT_CANDIDATES = ['population', 'epiweek_sin', 'epiweek_cos']
DISTRIBUTIONS = ('Poisson', 'NB1', 'NB2')
# Unidades de llf TOTAL: comparación técnica, nunca inferencia ni desempate AIC.
TOL_LLF_NUMERICA = 1e-3
ESTADOS_REVISION = ('interior estable en la región explorada', 'indicios de borde', 'no resuelto')


def comparar_llf(superior, referencia):
    """Conservar la diferencia cruda y distinguir incidencias de redondeo."""
    difference = superior - referencia
    comparable = bool(np.isfinite(difference))
    within = comparable and abs(difference) <= TOL_LLF_NUMERICA
    return {'diferencia_llf': difference,
            'supera_tolerancia_llf': comparable and difference > TOL_LLF_NUMERICA,
            'evaluacion_llf': ('no comparable' if not comparable else
                'diferencia dentro de tolerancia numérica' if within else
                'incidencia para revisión' if difference > 0 else 'sin superioridad sobre la referencia')}


def candidatas_rama(representatives, distribution, revision):
    """Seis dominios completos; única excepción pendiente: nivel vegetal NB1 aprobado."""
    excluded, issues = set(), []
    for item in revision.get('exclusiones_dominios', []):
        domain = item.get('dominio')
        if (distribution != 'NB1' or domain != 'nivel_vegetacion'
                or domain in excluded):
            issues.append('Exclusión no contemplada o duplicada: ' + str(domain))
        elif item.get('aprobada') is True and item.get('justificacion', '').strip():
            excluded.add(domain)
        else:
            issues.append('Exclusión pendiente de aprobación/justificación: ' + str(domain))
    if (representatives.dominio.duplicated().any()
            or set(representatives.dominio) != set(DOMAINS)):
        return None, issues + ['Tabla de dominios incompleta o duplicada.']
    candidates = []
    for row in representatives.itertuples():
        if row.dominio in excluded:
            continue  # Dominio excluido expresamente; nunca equivale a uno sin resolver.
        if row.estado != 'seleccionado' or row.representante not in DOMAINS[row.dominio]:
            issues.append('Dominio sin resolver: ' + row.dominio)
        else:
            candidates.append(row.representante)
    return (None if issues else candidates + INDEPENDENT_CANDIDATES.copy()), issues


def validar_rama_exploratoria(representatives, distribution, revision, approved, base_valid, incidents):
    """Validar la decisión de explorar; no autoriza interpretación posterior."""
    candidates, issues = candidatas_rama(representatives, distribution, revision)
    if (revision.get('estado') != 'resuelta' or not revision.get('justificacion', '').strip()
            or revision.get('clasificacion') not in ESTADOS_REVISION):
        issues.append('Revisión manual pendiente en 4.5.')
    if incidents and revision.get('incidencias_resueltas') is not True:
        issues.append('Falta registrar la revisión explícita de incidencias.')
    if not base_valid:
        issues.append('Solo intercepto sin ajuste válido; no se cambia el inicio.')
    if not isinstance(approved, list) or any(not isinstance(c, str) for c in approved):
        issues.append('Lista de candidatas sin definir o inválida.')
    elif (len(approved) != len(set(approved))
          or (candidates is not None and not set(approved).issubset(candidates))):
        issues.append('Candidatas duplicadas o ajenas a la rama revisada.')
    return issues


def interpretacion_autorizada(revision):
    """Aprobación posterior, explícita e independiente de explorar."""
    return (revision.get('autorizar_interpretacion') is True
            and revision.get('clasificacion') in ESTADOS_REVISION
            and bool(revision.get('justificacion', '').strip()))



def candidate_columns(columns):
    """Aplicar exclusivamente las exclusiones conceptuales autorizadas."""
    return [c for c in columns if c not in EXCLUDED
            and not (split_column(c)[0] in FAMILIES_POPW and not split_column(c)[4])]


def sample_fingerprint(sample, columns):
    """Identificar valores y orden de la muestra sin guardar otro panel."""
    values = pd.util.hash_pandas_object(sample[columns], index=False)
    return hashlib.sha256(values.to_numpy().tobytes()).hexdigest()


class _TruncatedNB1(TruncatedLFNegativeBinomialP):
    """NB1+ estable; optimizar log(alpha) y devolver resultados en escala alpha."""

    def __init__(self, endog, exog, **kwargs):
        if kwargs.pop('p', 1) != 1 or kwargs.pop('truncation', 0) != 0:
            raise ValueError('La corrección local solo implementa NB1 truncada en cero.')
        super().__init__(endog, exog, p=1, truncation=0, **kwargs)
        self._log_alpha_fit = False

    def _terms(self, params, exog=None, exposure=None, offset=None):
        """Magnitudes compartidas; None indica un punto numéricamente no válido."""
        params = np.array(params, dtype=float, copy=True)
        if self._log_alpha_fit:
            params[-1] = np.exp(params[-1])
        alpha = params[-1]
        if not np.isfinite(params).all() or alpha <= 0:
            return None
        mu = super().predict(params, exog=exog, exposure=exposure, offset=offset,
                             which='mean-main')
        if not np.isfinite(mu).all() or (mu <= 0).any():
            return None
        log1p_alpha = np.log1p(alpha)
        t = mu * (log1p_alpha / alpha)  # -log_P0, sin formar mu/alpha enorme.
        h = exprel(-t)  # (1-exp(-t))/t; límite exacto h(0)=1, sin recortes.
        return params, mu, alpha, log1p_alpha, t, h

    @staticmethod
    def _log_prob(counts, mu, alpha, log1p_alpha, t, h):
        """PMF truncada: producto finito evita restar gammaln casi iguales."""
        counts = np.atleast_1d(counts)
        valid = (counts >= 1) & (counts == np.floor(counts))
        out = np.full((len(mu), len(counts)), -np.inf)
        if not valid.any():
            return out
        y = counts[valid].astype(int)
        k = np.arange(1, y.max())
        # log(mu + alpha*k), estable incluso si alpha*k desbordaría.
        factors = np.logaddexp(np.log(mu)[:, None], np.log(alpha) + np.log(k))
        products = np.column_stack([np.zeros(len(mu)), np.cumsum(factors, axis=1)])
        # Forma equivalente a log_pmf_NB1 - log(-expm1(log_P0)).
        # Cancelar analíticamente log(mu) evita inf-inf cuando mu es diminuto.
        out[:, valid] = (products[:, y - 1] - gammaln(y + 1)
                         - y * log1p_alpha - t[:, None]
                         + np.log(alpha / log1p_alpha) - np.log(h)[:, None])
        return out

    def loglikeobs(self, params):
        terms = self._terms(params)
        if terms is None:
            return np.full(len(self.endog), -np.inf)
        _, mu, alpha, log1p_alpha, t, h = terms
        values = self._log_prob(self.endog, mu, alpha, log1p_alpha, t, h)
        return values[np.arange(len(mu)), np.arange(len(mu))]

    def score_obs(self, params):
        terms = self._terms(params)
        if terms is None:
            return np.full((len(self.endog), len(params)), np.nan)
        _, mu, alpha, log1p_alpha, t, h = terms
        # B(t)=1-t/(exp(t)-1). Series local para evitar cancelar dos unos.
        b = 1 - np.exp(-t) / h
        small = t < 1e-4
        b[small] = t[small] / 2 - t[small]**2 / 12 + t[small]**4 / 720
        # v = d log(log1p(alpha)/alpha) / d log(alpha).
        v = (-alpha / 2 + 5 * alpha**2 / 12 - 3 * alpha**3 / 8
             + 251 * alpha**4 / 720) if alpha < 1e-4 else (
                 (alpha / (1 + alpha)) / log1p_alpha - 1)
        score = np.empty((len(mu), len(params)))
        for i, (y, mean) in enumerate(zip(self.endog, mu)):
            k = np.arange(1, int(y))
            log_factors = np.logaddexp(np.log(mean), np.log(alpha) + np.log(k))
            eta_score = np.exp(np.log(mean) - log_factors).sum() - t[i] + b[i]
            tau_score = (np.exp(np.log(alpha) + np.log(k) - log_factors).sum()
                         - y * (alpha / (1 + alpha)) + (b[i] - t[i] - 1) * v)
            score[i, :-1] = eta_score * self.exog[i]
            score[i, -1] = tau_score if self._log_alpha_fit else tau_score / alpha
        return score

    def predict(self, params, exog=None, exposure=None, offset=None,
                which='mean', y_values=None):
        terms = self._terms(params, exog=exog, exposure=exposure, offset=offset)
        if terms is None:
            raise ValueError('Parámetros o medias NB1 no finitos/positivos.')
        natural, mu, alpha, log1p_alpha, t, h = terms
        if which == 'mean':
            return (alpha / log1p_alpha) / h  # mu / (-expm1(log_P0)).
        if which == 'mean-main':
            return mu
        if which == 'var':
            mean_positive = (alpha / log1p_alpha) / h
            return mean_positive * (1 + alpha - mean_positive * np.exp(-t))
        if which == 'prob':
            counts = np.arange(int(self.endog.max()) + 1) if y_values is None else y_values
            return np.exp(self._log_prob(counts, mu, alpha, log1p_alpha, t, h))
        return super().predict(natural, exog=exog, exposure=exposure, offset=offset,
                               which=which, y_values=y_values)

    def fit(self, start_params=None, **kwargs):
        if start_params is None:
            start_params = np.r_[np.log(self.endog.mean()),
                                 np.zeros(self.exog.shape[1] - 1), 1.0]
        start = np.array(start_params, dtype=float, copy=True)
        if not np.isfinite(start).all() or start[-1] <= 0:
            raise ValueError('El inicio NB1 requiere alpha positivo y parámetros finitos.')
        start[-1] = np.log(start[-1])
        self._log_alpha_fit = True
        try:
            result = super().fit(start_params=start, **kwargs)
        finally:
            self._log_alpha_fit = False
        raw = result._results
        natural = raw.params.copy()
        natural[-1] = np.exp(natural[-1])
        jacobian = np.eye(len(natural))
        jacobian[-1, -1] = natural[-1]
        # Delta method: conservar también covarianzas cruzadas beta–alpha.
        if raw.normalized_cov_params is not None:
            raw.normalized_cov_params = jacobian @ raw.normalized_cov_params @ jacobian.T
        if hasattr(raw, 'cov_params_default'):
            raw.cov_params_default = jacobian @ raw.cov_params_default @ jacobian.T
        raw.params = natural
        raw._cache.clear()
        raw.mle_settings['parametrizacion_optimizacion'] = 'beta, log(alpha)'
        # mle_retvals conserva las coordenadas originales del optimizador.
        return result


def audit_truncated_result(model, result, distribution='NB1'):
    """Auditar antes del rechazo, en las coordenadas reales del optimizador."""
    n_beta = len(result.params) - int(distribution != 'Poisson')
    names = model.exog_names[:n_beta] + (['log_alpha' if distribution == 'NB1' else 'alpha']
                                        if distribution != 'Poisson' else [])
    natural = np.asarray(result.params, dtype=float)
    info = {
        'parametrizacion_diagnostico': ', '.join(names),
        'escala_informacion': 'total de log-verosimilitud; no dividida por n',
        'nombres_theta': json.dumps(names),
        'intercepto': float(natural[0]),
        'log_alpha': float(np.log(natural[-1])) if distribution != 'Poisson' and natural[-1] > 0 else np.nan,
        'pendientes': json.dumps(dict(zip(model.exog_names[1:n_beta], natural[1:n_beta].tolist()))),
        'parametros_alpha': json.dumps(natural.tolist()),
        'mu_min': np.nan, 'mu_mediana': np.nan, 'mu_max': np.nan,
        'media_positiva_min': np.nan, 'media_positiva_mediana': np.nan,
        'media_positiva_max': np.nan, 'mu_por_registro': '', 'media_positiva_por_registro': '',
        'norma_gradiente_total_2': np.nan, 'norma_gradiente_promedio_inf': np.nan,
        'informacion_autovalores': '', 'informacion_autovalor_min': np.nan,
        'informacion_autovalor_max': np.nan, 'informacion_condicion_2': np.nan,
        'informacion_definida_positiva': False, 'informacion_observada_theta': '',
        'covarianza_disponible': False, 'covarianza_finita': False,
        'covarianza_simetrica': False, 'covarianza_definida_positiva': False,
        'covarianza_autovalores': '', 'covarianza_alpha': '', 'errores_estandar_disponibles': False,
        'errores_estandar_alpha': '', 'diagnostico_incidencias': '',
        'warnflag': result.mle_retvals.get('warnflag'),
        'fcalls': result.mle_retvals.get('fcalls'), 'gcalls': result.mle_retvals.get('gcalls'),
        'gopt_registrado_theta': json.dumps(np.asarray(result.mle_retvals.get('gopt', [])).tolist()),
    }
    incidents = []
    try:
        for which, prefix, field in [('mean-main', 'mu', 'mu_por_registro'),
                                     ('mean', 'media_positiva', 'media_positiva_por_registro')]:
            values = np.asarray(result.predict(which=which))
            info.update({prefix + '_min': float(values.min()),
                         prefix + '_mediana': float(np.median(values)),
                         prefix + '_max': float(values.max()), field: json.dumps(values.tolist())})
    except (ValueError, FloatingPointError, OverflowError) as error:
        incidents.append('Predicciones: ' + str(error))

    theta = natural.copy()
    if distribution == 'NB1':
        theta[-1] = np.log(theta[-1])
    info['theta_optimizacion'] = json.dumps(theta.tolist())
    # No usar Hinv de BFGS como información observada. Recalcular -d²ell/dtheta².
    previous = getattr(model, '_log_alpha_fit', False)
    if distribution == 'NB1':
        model._log_alpha_fit = True
    try:
        gradient = model.score(theta)
        info['norma_gradiente_total_2'] = float(np.linalg.norm(gradient))
        info['norma_gradiente_promedio_inf'] = float(np.linalg.norm(gradient / len(model.endog), ord=np.inf))
        information = -model.hessian(theta)
        info['informacion_observada_theta'] = json.dumps(information.tolist())
        if np.isfinite(information).all():
            eigenvalues = np.linalg.eigvalsh(information)
            info.update(informacion_autovalores=json.dumps(eigenvalues.tolist()),
                        informacion_autovalor_min=float(eigenvalues.min()),
                        informacion_autovalor_max=float(eigenvalues.max()),
                        informacion_condicion_2=float(np.linalg.cond(information)),
                        informacion_definida_positiva=bool((eigenvalues > 0).all()))
        else:
            incidents.append('Información observada no finita')
    except (ValueError, np.linalg.LinAlgError, FloatingPointError, OverflowError) as error:
        incidents.append('Derivadas: ' + str(error))
    finally:
        if distribution == 'NB1':
            model._log_alpha_fit = previous

    # Ausencia de covarianza no impide conservar beta, mu, gradiente o información.
    try:
        covariance = np.asarray(result.cov_params())
        info['covarianza_disponible'] = True
        info['covarianza_alpha'] = json.dumps(covariance.tolist())
        info['covarianza_finita'] = bool(np.isfinite(covariance).all())
        if info['covarianza_finita']:
            info['covarianza_simetrica'] = bool(np.allclose(covariance, covariance.T))
            if info['covarianza_simetrica']:
                eigenvalues = np.linalg.eigvalsh(covariance)
                info['covarianza_autovalores'] = json.dumps(eigenvalues.tolist())
                info['covarianza_definida_positiva'] = bool((eigenvalues > 0).all())
            if (np.diag(covariance) >= 0).all():
                se = np.asarray(result.bse)
                info['errores_estandar_disponibles'] = bool(np.isfinite(se).all())
                info['errores_estandar_alpha'] = json.dumps(se.tolist())
    except (ValueError, np.linalg.LinAlgError, FloatingPointError) as error:
        incidents.append('Covarianza: ' + str(error))
    info['diagnostico_incidencias'] = '; '.join(incidents)
    return info


# Compatibilidad con la auditoría NB1 anterior; implementación única.
audit_nb1_result = audit_truncated_result


def fit_truncated(y, z, columns, distribution, *, start_params=None):
    """Ajuste común sin descartar filas; auditar también los candidatos rechazados."""
    from statsmodels.discrete.truncated_model import TruncatedLFPoisson

    if distribution not in DISTRIBUTIONS:
        raise ValueError(f'Distribución no prevista: {distribution}')
    design = z[columns].copy()
    design.insert(0, 'const', 1.0)
    info = dict(n_observaciones=len(y), variables=' | '.join(columns),
                n_parametros=design.shape[1] + int(distribution != 'Poisson'),
                rango_diseno=np.nan, convergencia=False, log_verosimilitud=np.nan,
                AIC=np.nan, alpha=np.nan, valido=False, motivo_rechazo='', advertencias='',
                intercepto=np.nan, parametros_alpha='', pendientes='',
                mu_mediana=np.nan, media_positiva_mediana=np.nan)
    result, caught = None, []
    try:
        if not y.index.equals(z.index):
            raise ValueError('Y y X no corresponden a las mismas filas y orden')
        if (not np.isfinite(y.to_numpy()).all() or (y <= 0).any()
                or not y.mod(1).eq(0).all()
                or not np.isfinite(design.to_numpy()).all()):
            raise ValueError('Conteos positivos enteros o predictores no finitos')
        info['rango_diseno'] = np.linalg.matrix_rank(design.to_numpy())
        if info['rango_diseno'] < design.shape[1]:
            raise ValueError('Diseño sin rango completo')
        nb_class = _TruncatedNB1 if distribution == 'NB1' else TruncatedLFNegativeBinomialP
        model = (TruncatedLFPoisson(y, design, truncation=0, missing='raise')
                 if distribution == 'Poisson' else nb_class(
                     y, design, truncation=0, p={'NB1': 1, 'NB2': 2}[distribution],
                     missing='raise'))
        # Inicio explícito: no ajustar una NB ordinaria como modelo alternativo.
        start = np.r_[np.log(y.mean()), np.zeros(len(columns))]
        if distribution != 'Poisson':
            start = np.r_[start, 1.0]
        if start_params is not None:
            start = np.array(start_params, dtype=float, copy=True)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            result = model.fit(start_params=start, method='bfgs', maxiter=1000, disp=0)
        info.update(convergencia=bool(result.mle_retvals['converged']),
                    log_verosimilitud=float(result.llf), n_parametros=len(result.params),
                    AIC=float(result.aic))
        if distribution != 'Poisson':
            info['alpha'] = float(result.params.iloc[-1])
        with warnings.catch_warnings(record=True) as audit_warnings:
            warnings.simplefilter('always')
            info.update(audit_truncated_result(model, result, distribution))
        caught = [*caught, *audit_warnings]
        if not info['convergencia']:
            raise ValueError('Sin convergencia')
        if not np.isfinite(result.params).all() or not np.isfinite(result.llf) or not np.isfinite(result.aic):
            raise ValueError('Parámetros, log-verosimilitud o AIC no finitos')
        # Alpha cuenta como parámetro de NB, además del intercepto y los beta.
        if not np.isclose(result.aic, -2 * result.llf + 2 * len(result.params)):
            raise ValueError('AIC incompatible con el número total de parámetros')
        if distribution != 'Poisson' and info['alpha'] <= 0:
            raise ValueError('Alpha no positivo')
        covariance = result.cov_params().to_numpy()
        if not np.isfinite(covariance).all() or (np.diag(covariance) <= 0).any():
            raise ValueError('Covarianza no válida para los coeficientes')
        if distribution == 'NB1' and not info['covarianza_definida_positiva']:
            raise ValueError('Covarianza NB1 no simétrica o no definida positiva')
        mu = result.predict(which='mean-main')
        positive_mean = result.predict(which='mean')
        if (not np.isfinite(mu).all() or (mu <= 0).any()
                or not np.isfinite(positive_mean).all() or (positive_mean < 1 - 1e-10).any()):
            raise ValueError('Media subyacente o media positiva inválida')
        info['valido'] = True
    except (ValueError, np.linalg.LinAlgError, FloatingPointError, OverflowError) as error:
        info['motivo_rechazo'] = str(error)
        result = None
    info['advertencias'] = '; '.join(sorted({str(w.message) for w in caught}))
    return result, info


def multistart_config(y, columns, distribution):
    """Inicios reproducibles, sin convertirlos en límites de parámetros."""
    if distribution not in DISTRIBUTIONS:
        raise ValueError(f'Distribución no prevista: {distribution}')
    mean = np.log(y.mean())
    if distribution == 'NB1':
        settings = {'base': (mean, 0., 1.), 'dispersion_alta': (mean, 0., 1000.),
                    'mu_baja': (-8., 0., 1000.), 'pendiente_no_nula': (0., .5, 100.)}
    elif distribution == 'NB2':
        settings = {'base': (mean, 0., 1.), 'dispersion_baja': (mean, 0., .1),
                    'pendiente_no_nula': (0., .5, 10.)}
    else:
        settings = {'base': (mean, 0., None), 'contraste': (0., .5, None)}
    return {name: np.r_[intercept, np.repeat(slope, len(columns)),
                        [] if alpha is None else [alpha]]
            for name, (intercept, slope, alpha) in settings.items()}


def fit_multistart_truncated(y, z, columns, distribution, starts=None):
    """Mejor ajuste válido y mejor punto finito separados; conservar cada intento."""
    starts = multistart_config(y, columns, distribution) if starts is None else starts
    if not starts:
        raise ValueError('Se requiere al menos un inicio explícito.')
    rows, results = [], []
    for name, start in starts.items():
        result, info = fit_truncated(y, z, columns, distribution, start_params=start)
        rows.append(dict(inicio=name, parametros_iniciales_alpha=json.dumps(np.asarray(start).tolist()), **info))
        results.append(result)
    attempts = pd.DataFrame(rows)
    finite = attempts.loc[np.isfinite(attempts.log_verosimilitud)]
    valid = attempts.loc[attempts.valido]
    best_valid = int(valid.log_verosimilitud.idxmax()) if len(valid) else None
    best_finite = int(finite.log_verosimilitud.idxmax()) if len(finite) else None
    chosen = best_valid if best_valid is not None else best_finite
    summary = rows[chosen].copy() if chosen is not None else rows[0].copy()
    summary.update(n_inicios=len(attempts), n_convergidos=int(attempts.convergencia.sum()),
                   n_validos=len(valid), valido=best_valid is not None,
                   llf_valida=np.nan if best_valid is None else rows[best_valid]['log_verosimilitud'],
                   llf_finita=np.nan if best_finite is None else rows[best_finite]['log_verosimilitud'],
                   AIC_valido=np.nan if best_valid is None else rows[best_valid]['AIC'],
                   inicio_mejor_valido=None if best_valid is None else rows[best_valid]['inicio'],
                   inicio_mejor_finito=None if best_finite is None else rows[best_finite]['inicio'],
                   parametros_mejor_valido='' if best_valid is None else rows[best_valid].get('parametros_alpha', ''),
                   parametros_mejor_finito='' if best_finite is None else rows[best_finite].get('parametros_alpha', ''),
                   amplitud_llf=float(finite.log_verosimilitud.max() - finite.log_verosimilitud.min()) if len(finite) else np.nan,
                   incidencias_inicios=' | '.join(f"{r['inicio']}: {r['motivo_rechazo']}" for r in rows if r['motivo_rechazo']),
                   estado_revision_humana='pendiente')
    summary.update(comparar_llf(summary['llf_finita'], summary['llf_valida']))
    for field in ['intercepto', 'alpha', 'mu_mediana', 'media_positiva_mediana']:
        if field in attempts:
            summary[field + '_min_inicios'] = attempts[field].min()
            summary[field + '_max_inicios'] = attempts[field].max()
    for field in ['mu_por_registro', 'media_positiva_por_registro']:
        vectors = [np.asarray(json.loads(row[field])) for row in rows if row.get(field)]
        finite_vectors = [v for v in vectors if np.isfinite(v).all()]
        summary['n_inicios_finitos_' + field] = len(finite_vectors)
        summary['amplitud_max_' + field] = (float(np.ptp(np.stack(finite_vectors), axis=0).max())
                                           if finite_vectors else np.nan)
    attempts['mejor_valido'] = attempts.index == best_valid
    attempts['mejor_finito'] = attempts.index == best_finite
    return None if best_valid is None else results[best_valid], attempts, summary


def select_domain_representatives(y, z, distribution, domains, aic_atol=1e-6, *, return_attempts=False):
    """Mínimo AIC válido por dominio; devolver incidencias sin desempatar."""
    comparisons, representatives, issues, all_attempts = [], [], [], []
    for domain, candidates in {'solo_intercepto': [None], **domains}.items():
        rows = []
        for candidate in candidates:
            _, attempts, info = fit_multistart_truncated(y, z, [] if candidate is None else [candidate], distribution)
            label = 'solo_intercepto' if candidate is None else candidate
            rows.append(dict(modelo=distribution, dominio=domain, candidata=label, **info))
            all_attempts.append(attempts.assign(modelo=distribution, dominio=domain, candidata=label))
        comparisons.extend(rows)
        if domain == 'solo_intercepto':
            continue
        valid = pd.DataFrame(rows).loc[lambda table: table.valido]
        row = dict(modelo=distribution, dominio=domain, representante=None, AIC=np.nan,
                   estado='sin_ajustes_validos')
        if valid.empty:
            issues.append(dict(modelo=distribution, dominio=domain,
                               motivo='Ninguna candidata con ajuste válido', candidatas=' | '.join(candidates)))
        else:
            minimum = valid.AIC.min()
            tied = valid.loc[np.isclose(valid.AIC, minimum, rtol=0, atol=aic_atol)]
            if len(tied) > 1:
                row.update(AIC=minimum, estado='empate')
                issues.append(dict(modelo=distribution, dominio=domain,
                                   motivo=f'Empate numérico de AIC (atol={aic_atol:g})',
                                   candidatas=' | '.join(tied.candidata)))
            else:
                row.update(representante=tied.candidata.iloc[0], AIC=minimum, estado='seleccionado')
        representatives.append(row)
    out = (pd.DataFrame(comparisons), pd.DataFrame(representatives),
           pd.DataFrame(issues, columns=['modelo', 'dominio', 'motivo', 'candidatas']))
    return (*out, pd.concat(all_attempts, ignore_index=True)) if return_attempts else out


def _movement_audit(info, distribution, columns):
    """Mejor válido/finito del movimiento; no aceptar puntos rechazados."""
    return dict(modelo=distribution, variables=' | '.join(columns),
                procedimiento='stepwise exploratorio' if distribution != 'Poisson' else 'stepwise',
                **{k: info.get(k, np.nan) for k in [
                    'llf_valida', 'llf_finita', 'AIC_valido', 'inicio_mejor_valido',
                    'inicio_mejor_finito', 'parametros_mejor_valido', 'parametros_mejor_finito',
                    'diferencia_llf', 'supera_tolerancia_llf', 'evaluacion_llf']})


def stepwise_truncated(y, z, distribution, min_aic_gain=2):
    """Búsqueda bidireccional por AIC en la misma muestra, desde intercepto."""
    history, failures = [], []
    selected = []
    current, attempts, info = fit_multistart_truncated(y, z, selected, distribution)
    for row in attempts.to_dict('records'):
        row.update(_movement_audit(info, distribution, selected))
        history.append(dict(iteracion=0, operacion='inicio', variable='const',
                            AIC_anterior=np.nan, AIC_nuevo=row['AIC'], mejora_AIC=np.nan,
                            aceptado=bool(row['mejor_valido']), **row))
        if not row['valido'] or row['advertencias']:
            failures.append(dict(iteracion=0, operacion='inicio', variable='const', **row))
    if current is None:
        return None, selected, pd.DataFrame(history), pd.DataFrame(failures)
    iteration = 1
    while True:
        moves = [('agregar', c, selected + [c]) for c in z if c not in selected]
        moves += [('eliminar', c, [v for v in selected if v != c]) for c in selected]
        valid = []
        for operation, variable, columns in moves:
            result, attempts, info = fit_multistart_truncated(y, z, columns, distribution)
            movement_rows = []
            for attempt in attempts.to_dict('records'):
                attempt.update(_movement_audit(info, distribution, columns))
                row = dict(iteracion=iteration, operacion=operation, variable=variable,
                           AIC_anterior=current.aic, AIC_nuevo=attempt['AIC'],
                           mejora_AIC=current.aic - attempt['AIC'], aceptado=False, **attempt)
                history.append(row)
                movement_rows.append(row)
                if not attempt['valido'] or attempt['advertencias']:
                    failures.append(dict(iteracion=iteration, operacion=operation, variable=variable, **attempt))
            if result is not None:
                chosen = next(r for r in movement_rows if r['mejor_valido'])
                valid.append((result.aic, result, columns, chosen))
        if not valid:
            break
        _, best, columns, row = min(valid, key=lambda item: item[0])
        if current.aic - best.aic <= min_aic_gain:
            break
        row['aceptado'] = True
        current, selected = best, columns
        iteration += 1
    return current, selected, pd.DataFrame(history), pd.DataFrame(failures)


def logseries_logpmf(y, tau):
    """Log-serie en ln(alpha), sin potencias de theta ni restar theta de uno."""
    y = np.asarray(y, dtype=float)
    if not y.size or not np.isfinite(y).all() or (y < 1).any() or (y != np.floor(y)).any():
        raise ValueError('La referencia log-serie requiere conteos positivos enteros.')
    log_theta = -np.logaddexp(0., -tau)
    log_one_minus_theta = -np.logaddexp(0., tau)
    # ln(ln(1+exp(tau)))≈tau con error inferior a epsilon en esta región.
    # Es una evaluación asintótica numérica, no un límite de búsqueda.
    log_normalizer = tau if tau < np.log(np.finfo(float).eps) else np.log(-log_one_minus_theta)
    return y * log_theta - np.log(y) - log_normalizer


def fit_logseries_reference(y, bracket=(-2., 2.), xtol=1e-10, maxiter=500):
    """Brent sin cotas estadísticas: registrar intervalo realmente explorado."""
    explored = []
    def objective(tau):
        explored.append(float(tau))
        return -logseries_logpmf(y, tau).sum()
    info = dict(tau=np.nan, theta=np.nan, alpha_equivalente=np.nan,
                log_verosimilitud=np.nan, media_ajustada=np.nan, convergencia=False,
                n_parametros=1, bracket_inicial=json.dumps(bracket), xtol=xtol,
                maxiter=maxiter, incidencias='', advertencias='', n_observaciones=len(y),
                tau_explorado_min=np.nan, tau_explorado_max=np.nan)
    logseries_logpmf(y, 0.)  # Validar el soporte antes de comenzar la búsqueda.
    if np.all(np.asarray(y) == 1):
        info['incidencias'] = 'Sin máximo finito: todos los conteos son uno; supremo cuando alpha tiende a cero.'
        return info
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        try:
            result = optimize.minimize_scalar(objective, bracket=bracket, method='brent',
                                              options={'xtol': xtol, 'maxiter': maxiter})
            tau = float(result.x)
            log_normalizer = tau if tau < np.log(np.finfo(float).eps) else np.log(np.logaddexp(0., tau))
            info.update(tau=tau, theta=float(np.exp(-np.logaddexp(0., -tau))),
                        alpha_equivalente=float(np.exp(tau)), log_verosimilitud=float(-result.fun),
                        media_ajustada=float(np.exp(tau - log_normalizer)),
                        convergencia=bool(result.success), nit=result.nit, nfev=result.nfev,
                        mensaje=str(result.message))
            info['convergencia'] &= bool(np.isfinite([info['alpha_equivalente'], info['log_verosimilitud'],
                                                      info['media_ajustada']]).all() and info['alpha_equivalente'] > 0)
            info['diferencia_media_observada'] = info['media_ajustada'] - np.mean(y)
            info['gradiente_tau'] = float(np.sum(y) * np.exp(-np.logaddexp(0., tau))
                - len(y) * np.exp(-np.logaddexp(0., -tau) - log_normalizer))
            # Referencia independiente solo en región donde theta sea representable.
            if 0 < info['theta'] < 1:
                independent = stats.logser.logpmf(np.asarray(y), info['theta'])
                if np.isfinite(independent).all():
                    info['llf_scipy_region_segura'] = float(independent.sum())
                    info['diferencia_llf_scipy'] = float(independent.sum() + result.fun)
                    info['media_scipy_region_segura'] = float(stats.logser.mean(info['theta']))
                else:
                    info['incidencias'] = 'La referencia scipy no es finita en el punto; conservar la evaluación logarítmica y revisar.'
            else:
                info['incidencias'] = 'Theta redondea a un extremo: la referencia scipy no es segura; revisar.'
        except (ValueError, RuntimeError, FloatingPointError, OverflowError) as error:
            info['incidencias'] = str(error)
    info['advertencias'] = '; '.join(sorted({str(w.message) for w in caught}))
    info['tau_explorado_min'] = min(explored) if explored else np.nan
    info['tau_explorado_max'] = max(explored) if explored else np.nan
    return info


def nb_fixed_intercept(model, intercept, free):
    """Theta=(b fijo, pendientes, ln alpha); NB2 conserva su verosimilitud instalada."""
    theta = np.r_[intercept, free]
    natural = theta.copy()
    natural[-1] = np.exp(natural[-1])
    if isinstance(model, _TruncatedNB1):
        previous = model._log_alpha_fit
        model._log_alpha_fit = True
        try:
            llf, gradient = model.loglike(theta), model.score(theta)[1:]
        finally:
            model._log_alpha_fit = previous
    else:
        # NB2 instalada evalúa beta, alpha: d ell/d ln(alpha) = alpha*d ell/d alpha.
        llf = model.loglike(natural)
        gradient = np.array(model.score(natural)[1:], copy=True)
        gradient[-1] *= natural[-1]
    return llf, gradient, natural


nb1_fixed_intercept = nb_fixed_intercept  # Compatibilidad con llamadas anteriores.


def profile_nb_intercept(y, z, columns, grid, starts=None, free_llf=np.nan,
                         xtol=1e-10, maxiter=1000, *, distribution='NB1'):
    """Reoptimizar pendientes y alpha en cada b; no exigir covarianza del perfil."""
    if distribution not in ('NB1', 'NB2'):
        raise ValueError('El perfil requiere NB1 o NB2.')
    starts = multistart_config(y, columns, distribution) if starts is None else starts
    if not len(grid) or not np.isfinite(grid).all():
        raise ValueError('La grilla del perfil debe ser finita y no vacía.')
    design = z[columns].copy()
    design.insert(0, 'const', 1.)
    attempts, points = [], []
    for intercept in np.unique(np.asarray(grid, dtype=float)):
        rows = []
        for name, start in starts.items():
            model = (_TruncatedNB1(y, design, missing='raise') if distribution == 'NB1'
                     else TruncatedLFNegativeBinomialP(y, design, p=2, truncation=0, missing='raise'))
            initial = np.asarray(start, dtype=float)[1:].copy()
            initial[-1] = np.log(initial[-1])
            row = dict(modelo=distribution, intercepto_fijo=intercept, inicio=name,
                       inicio_libre_theta=json.dumps(initial.tolist()), convergencia=False,
                       n_parametros_libres=len(initial),
                       parametrizacion_libre='pendientes estandarizadas, ln(alpha)',
                       metodo='Brent escalar' if not columns else 'BFGS', maxiter=maxiter,
                       bracket_tau=json.dumps([initial[-1] - 1, initial[-1] + 1]) if not columns else '',
                       log_verosimilitud=np.nan, mensaje='', parametros_alpha='',
                       gradiente_libre_total='', norma_gradiente_libre_total_2=np.nan,
                       norma_gradiente_libre_promedio_inf=np.nan, mu_mediana=np.nan,
                       media_positiva_mediana=np.nan, alpha=np.nan)
            def objective(free):
                llf, gradient, _ = nb_fixed_intercept(model, intercept, free)
                return -llf / len(y), -gradient / len(y)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                try:
                    if not columns:
                        result = optimize.minimize_scalar(lambda tau: objective([tau])[0],
                            bracket=(initial[-1] - 1, initial[-1] + 1), method='brent',
                            options={'xtol': xtol, 'maxiter': maxiter})
                        free = np.array([result.x])
                    else:
                        result = optimize.minimize(objective, initial, jac=True, method='BFGS',
                                                   options={'maxiter': maxiter})
                        free = result.x
                    llf, gradient, natural = nb_fixed_intercept(model, intercept, free)
                    row.update(log_verosimilitud=float(llf), mensaje=str(result.message),
                               convergencia=bool(result.success and np.isfinite(llf)
                                                 and np.isfinite(gradient).all()),
                               parametros_alpha=json.dumps(natural.tolist()),
                               gradiente_libre_total=json.dumps(gradient.tolist()),
                               norma_gradiente_libre_total_2=float(np.linalg.norm(gradient)),
                               norma_gradiente_libre_promedio_inf=float(np.linalg.norm(gradient / len(y), ord=np.inf)),
                               nit=result.nit, nfev=result.nfev, alpha=float(natural[-1]))
                    if np.isfinite(natural).all() and natural[-1] > 0:
                        row.update(mu_mediana=float(np.median(model.predict(natural, which='mean-main'))),
                                   media_positiva_mediana=float(np.median(model.predict(natural, which='mean'))))
                except (ValueError, RuntimeError, FloatingPointError, OverflowError) as error:
                    row['mensaje'] = str(error)
            row['advertencias'] = '; '.join(sorted({str(w.message) for w in caught}))
            rows.append(row)
        attempts.extend(rows)
        finite = [r for r in rows if np.isfinite(r['log_verosimilitud'])]
        converged = [r for r in finite if r['convergencia']]
        best = max(converged, key=lambda r: r['log_verosimilitud']) if converged else None
        finite_best = max(finite, key=lambda r: r['log_verosimilitud']) if finite else None
        llf = np.nan if best is None else best['log_verosimilitud']
        finite_llf = np.nan if finite_best is None else finite_best['log_verosimilitud']
        points.append(dict(intercepto_fijo=intercept, llf_perfil=llf,
                           mejor_llf_finita=finite_llf, n_intentos=len(rows),
                           n_convergidos=len(converged), inicio_mejor=None if best is None else best['inicio'],
                           inicio_mejor_finito=None if finite_best is None else finite_best['inicio'],
                           perfil_supera_libre=comparar_llf(finite_llf, free_llf)['supera_tolerancia_llf'],
                           evaluacion_libre=comparar_llf(finite_llf, free_llf)['evaluacion_llf'],
                           mejora_sobre_libre=finite_llf - free_llf,
                           modelo=distribution,
                           estado='máximo local explorado' if best is not None else 'no resuelto'))
    return pd.DataFrame(points), pd.DataFrame(attempts)


profile_nb1_intercept = profile_nb_intercept  # Nombre anterior, algoritmo único.


def coefficient_table(result, selected, scaling):
    """Transformar también la covarianza: el intercepto depende de todos los beta."""
    names = ['const', *selected]
    beta = result.params.loc[names]
    covariance = result.cov_params().loc[names, names]
    transform = np.eye(len(names))
    if selected:
        sd = scaling.loc[selected, 'sd'].to_numpy()
        transform[0, 1:] = -scaling.loc[selected, 'media'].to_numpy() / sd
        transform[1:, 1:] = np.diag(1 / sd)
    original = transform @ beta.to_numpy()
    se_original = np.sqrt(np.diag(transform @ covariance.to_numpy() @ transform.T))
    se = result.bse.loc[names]
    table = pd.DataFrame({
        'Variable': names, 'Estimate': beta.to_numpy(), 'Std. Error': se.to_numpy(),
        'p-value': result.pvalues.loc[names].to_numpy(),
        'IRR_por_DE': np.exp(beta.to_numpy()),
        'IC95_IRR_inferior': np.exp((beta - 1.96 * se).to_numpy()),
        'IC95_IRR_superior': np.exp((beta + 1.96 * se).to_numpy()),
        'Beta_original': original, 'SE_beta_original': se_original,
    })
    table.loc[0, ['IRR_por_DE', 'IC95_IRR_inferior', 'IC95_IRR_superior']] = np.nan
    return table


def truncated_diagnostics(result, y, distribution, rng):
    """PIT aleatorizado y dispersión usando la distribución condicionada a Y>0."""
    mu = np.asarray(result.predict(which='mean-main'))
    mean_positive = np.asarray(result.predict(which='mean'))
    if distribution == 'Poisson':
        base = stats.poisson(mu)
        variance = mu
    else:
        alpha = result.params.iloc[-1]
        power = {'NB1': 1, 'NB2': 2}[distribution]
        size = mu ** (2 - power) / alpha
        base = stats.nbinom(size, size / (size + mu))
        variance = mu + alpha * mu ** power
    # sf evita restar CDF casi iguales cuando la probabilidad de cero es alta.
    prob_positive = base.sf(0)
    lower = np.clip(1 - base.sf(np.asarray(y) - 1) / prob_positive, 0, 1)
    upper = np.clip(1 - base.sf(np.asarray(y)) / prob_positive, 0, 1)
    pit = rng.uniform(lower, upper)
    variance_positive = (variance + mu**2) / prob_positive - mean_positive**2
    if (not np.isfinite(variance_positive).all() or (variance_positive <= 0).any()
            or not np.isfinite(mean_positive).all()):
        raise ValueError('Momentos truncados no válidos para diagnóstico')
    pearson = (np.asarray(y) - mean_positive) / np.sqrt(variance_positive)
    degrees = len(y) - len(result.params)
    summary = {
        'dispersion_Pearson_descriptiva': np.sum(pearson**2) / degrees if degrees > 0 else np.nan,
        'min_PIT': pit.min(), 'max_PIT': pit.max(),
        'max_abs_residuo_Pearson': np.max(np.abs(pearson)),
        'MAE': np.mean(np.abs(np.asarray(y) - mean_positive)),
        'RMSE': np.sqrt(np.mean((np.asarray(y) - mean_positive)**2)),
    }
    return mu, mean_positive, pit, pearson, summary
