import numpy as np
import pytest
from types import SimpleNamespace
import importlib

import pergamon
from pergamon.main import retr_llik_corr


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('angles', [[.1, .2, .4, .8], [.2, .2, .2], [.1, np.nan, .8]])
def test_slope_summary_reuses_scalar_percentiles(dtype, angles):
    import ast
    from pathlib import Path
    from unittest.mock import Mock
    from tdpy.statistics import scalar_percentiles

    module = importlib.import_module('pergamon.main')
    source = Path(module.__file__)
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    names = {'postslop', 'medislop', 'lower_slop', 'lowrslop', 'upprslop', 'titl'}
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and any(isinstance(target, ast.Name) and target.id in names for target in node.targets)
                   or isinstance(node, ast.Assign) and any(
                       isinstance(target, ast.Tuple) and any(isinstance(element, ast.Name)
                           and element.id == 'lower_slop' for element in target.elts)
                       for target in node.targets)]
    assignments.sort(key=lambda node: node.lineno)
    assert len(assignments) == 6
    samples = np.column_stack((np.asarray(angles, dtype=dtype), np.zeros(len(angles), dtype=dtype)))
    original = samples.copy()
    shared = Mock(wraps=scalar_percentiles)
    namespace = {'np': np, 'featpost': samples, 'listcoef': np.array([[.25]]),
                 'n': 0, 'm': 0, 'scalar_percentiles': shared}
    with np.errstate(invalid='ignore'):
        postslop = -1. / np.tan(samples[:, 0])
        median = np.median(postslop)
        lower = np.median(postslop) - np.percentile(postslop, 16)
        upper = np.percentile(postslop, 84) - np.median(postslop)
        title = r'PCC = %.3g, Slope: %.3g $\substack{+%.2g \\ -%.2g}$' % (.25, median, upper, lower)
        exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    for key, expected in (('postslop', postslop), ('medislop', median),
                          ('lowrslop', lower), ('upprslop', upper)):
        np.testing.assert_equal(namespace[key], expected)
        assert np.asarray(namespace[key]).dtype == np.asarray(expected).dtype
    assert namespace['titl'] == title
    np.testing.assert_equal(samples, original)
    shared.assert_called_once()
    np.testing.assert_equal(shared.call_args.args[0], postslop)
    assert shared.call_args.args[1] == (16, 84)


@pytest.mark.parametrize('dtype', [np.int16, np.float32, np.float64])
@pytest.mark.parametrize('container', ['array', 'masked', 'series'])
@pytest.mark.parametrize('empty', [False, True])
def test_archived_correlation_reuses_ordered_product(dtype, container, empty, monkeypatch):
    import sys
    from pathlib import Path
    from unittest.mock import Mock
    import pandas as pd
    from tdpy.statistics import sum_of_products

    archive = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli'
    monkeypatch.syspath_prepend(str(archive))
    monkeypatch.delitem(sys.modules, 'rahvar', raising=False)
    monkeypatch.delitem(sys.modules, 'mock_light_curves', raising=False)
    model = importlib.import_module('mock_light_curves')
    first = np.array([1., 2., 4.], dtype=dtype)
    second = np.array([2., 3., 5.], dtype=dtype)
    if empty:
        first, second = first[:0], second[:0]
    if container == 'masked':
        first = np.ma.array(first, mask=np.arange(first.size) == 1)
    elif container == 'series':
        first, second = pd.Series(first), pd.Series(second)
    originals = first.copy(), second.copy()
    expected = np.sum(first * second)
    assert model.sum_of_products is sum_of_products
    shared = Mock(wraps=sum_of_products)
    monkeypatch.setattr(model, 'sum_of_products', shared)
    actual = model.correlation(first, second)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected) and np.asarray(actual).dtype == np.asarray(expected).dtype
    if container == 'series':
        pd.testing.assert_series_equal(first, originals[0])
        pd.testing.assert_series_equal(second, originals[1])
    else:
        np.testing.assert_equal(first, originals[0])
        np.testing.assert_equal(second, originals[1])
    assert shared.call_count == 1 and shared.call_args.args[0] is first and shared.call_args.args[1] is second


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_archived_rahvar_model_preserves_original_formula(dtype, scalar, monkeypatch):
    import sys
    from pathlib import Path
    from unittest.mock import Mock

    archive = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli'
    monkeypatch.syspath_prepend(str(archive))
    monkeypatch.delitem(sys.modules, 'rahvar', raising=False)
    model = importlib.import_module('rahvar')
    constant = Mock(wraps=model.gravitational_constant_au3_per_solar_mass_day2)
    monkeypatch.setattr(model, 'gravitational_constant_au3_per_solar_mass_day2', constant)

    time = dtype(.1) if scalar else np.array([-2.5, -.1, 0., .1, 2.5], dtype=dtype)
    original = time.copy()
    epoch, angle, mass, star_mass, axis = 0., 1.59989e-6, 8.5, .35, 17.
    speed, gravity = 173.145, .000295913010
    radius = (2 * mass * gravity) / speed**2
    crossing = ((2 * axis) / speed) * np.sqrt(mass / (star_mass + mass)) * 1 / 24
    impact = np.sqrt(angle * (axis / (2 * radius)))
    separation = np.sqrt(impact**2 + ((time - epoch) / crossing)**2)
    expected = (2 / np.pi) * ((1 + 1 / separation**2)
                             * np.arcsin(1 / np.sqrt(1 + 1 / separation**2)) + 1 / separation)
    actual = model.rahvar_main(time, epoch, angle, mass, star_mass, axis)
    constant.assert_called_once_with()
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    np.testing.assert_array_equal(time, original)


def test_archived_rahvar_import_supports_light_curve_caller(monkeypatch):
    import math
    import sys
    from pathlib import Path
    from unittest.mock import Mock
    import matplotlib.pyplot as plt
    from tdpy.exoplanet import semimajor_axis_from_gravitational_parameter

    archive = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli'
    monkeypatch.syspath_prepend(str(archive))
    monkeypatch.delitem(sys.modules, 'rahvar', raising=False)
    monkeypatch.delitem(sys.modules, 'mock_light_curves', raising=False)
    monkeypatch.setattr(plt, 'show', lambda: pytest.fail('Import unexpectedly displayed a figure'))
    model = importlib.import_module('rahvar')
    caller = importlib.import_module('mock_light_curves')
    assert caller.rahvar is model
    assert np.isfinite(model.rahvar_main(.1, 0., 1.59989e-6, 8.5, .35, 17.))
    gravity = model.gravitational_constant_au3_per_solar_mass_day2()
    assert gravity == 0.000295913010 and type(gravity) is float
    shared = Mock(wraps=model.gravitational_constant_au3_per_solar_mass_day2)
    monkeypatch.setattr(model, 'gravitational_constant_au3_per_solar_mass_day2', shared)
    assert caller.semimajor_axis_from_gravitational_parameter is semimajor_axis_from_gravitational_parameter
    shared_axis = Mock(wraps=semimajor_axis_from_gravitational_parameter)
    monkeypatch.setattr(caller, 'semimajor_axis_from_gravitational_parameter', shared_axis)
    period, inclination, mass, star, radius, density = 10., .5, 8.5, .35, .8, 1.4
    expected = (
        .0189 * math.sin(inclination)**2 * period**(-2) * (1 / density) * (1 / (1 + star / mass)),
        .0028 * math.sin(inclination) * period**(-1/3) * (mass + star)**(-2/3) * mass,
        7.15 * 10**(-5) * radius**(-2) * period**(2/3) * mass * (mass + star)**(1/3),
        .075 * math.pi/4 * period**(1/3) * (mass + star)**(-1/3) * radius,
        (0.000295913010 * period**2 * (mass + star) / (4 * np.pi**2))**(1/3),
    )
    actual = caller.get_amplitudes(period, inclination, mass, star, radius, density)
    np.testing.assert_array_equal(actual, expected)
    shared.assert_called_once_with()
    shared_axis.assert_called_once_with(gravity, period, parameter_factors=(mass + star,))


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_archived_light_curve_axis_preserves_kepler_arithmetic(dtype, monkeypatch):
    import sys
    from pathlib import Path

    archive = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli'
    monkeypatch.syspath_prepend(str(archive))
    monkeypatch.delitem(sys.modules, 'rahvar', raising=False)
    monkeypatch.delitem(sys.modules, 'mock_light_curves', raising=False)
    caller = importlib.import_module('mock_light_curves')
    period, mass, star = dtype(10.), dtype(8.5), dtype(.35)
    gravity = caller.rahvar.gravitational_constant_au3_per_solar_mass_day2()
    expected = (gravity * period**2 * (mass + star) / (4 * np.pi**2))**(1/3)
    actual = caller.get_amplitudes(period, dtype(.5), mass, M_S=star)[-1]
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)


def test_archived_rahvar_comparison_uses_shared_model(monkeypatch):
    import runpy
    import sys
    from pathlib import Path
    from unittest.mock import Mock
    import matplotlib.pyplot as plt
    from tdpy import exoplanet

    archive = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli'
    monkeypatch.syspath_prepend(str(archive))
    monkeypatch.delitem(sys.modules, 'rahvar', raising=False)
    model = importlib.import_module('rahvar')
    original_constant = model.gravitational_constant_au3_per_solar_mass_day2
    calls = []

    def constant():
        calls.append(None)
        return original_constant()

    monkeypatch.setattr(model, 'gravitational_constant_au3_per_solar_mass_day2', constant)
    shared_period = Mock(wraps=exoplanet.orbital_period_from_gravitational_parameter)
    monkeypatch.setattr(exoplanet, 'orbital_period_from_gravitational_parameter', shared_period)
    show = Mock()
    monkeypatch.setattr(plt, 'show', show)
    try:
        print(f'Reading from {archive / "util.py"}...')
        result = runpy.run_path(str(archive / 'util.py'))
        assert result['rahvar_main'] is model.rahvar_main
        assert result['gravitational_constant_au3_per_solar_mass_day2'] is constant
        assert len(calls) == 100001
        expected_periods = (2 * np.pi) * np.sqrt(result['orbradius_vals']**3 / (2 * 0.000295913010))
        np.testing.assert_array_equal(result['orbperiod_vals'], expected_periods)
        shared_period.assert_called_once()
        np.testing.assert_array_equal(shared_period.call_args.args[0], result['orbradius_vals'])
        assert shared_period.call_args.args[1] == 2 * 0.000295913010
        assert shared_period.call_args.kwargs == {'factor_outside_root': True}
        indices = np.array([0, 1000, 49999, 50000, 99000, 99999])
        expected = model.rahvar_main(result['t_vals1'][indices], result['t_02'], result['φ'],
                                     result['M'], result['m_star'], result['a'])
        np.testing.assert_array_equal(result['amp_vals1'][indices], expected)
        show.assert_called_once_with()
    finally:
        plt.close('all')


def test_archived_rahvar_standalone_example_uses_documented_values(monkeypatch):
    import runpy
    from pathlib import Path
    from unittest.mock import Mock
    import matplotlib.pyplot as plt

    source = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli' / 'rahvar.py'
    show = Mock()
    monkeypatch.setattr(plt, 'show', show)
    try:
        print(f'Reading from {source}...')
        result = runpy.run_path(str(source), run_name='__main__')
        assert (result['t_0'], result['φ'], result['M'], result['m_star'], result['a']) == (
            0., 1.59989e-6, 8.5, .35, 17,
        )
        assert result['amp_vals'].shape == (100000,)
        assert np.isfinite(result['amp_vals']).all()
        show.assert_called_once_with()
    finally:
        plt.close('all')


def test_archived_light_curve_reuses_orbital_variations_without_changing_random_draws(monkeypatch):
    import math
    import sys
    from pathlib import Path
    from unittest.mock import Mock

    archive = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli'
    monkeypatch.syspath_prepend(str(archive))
    monkeypatch.delitem(sys.modules, 'rahvar', raising=False)
    monkeypatch.delitem(sys.modules, 'mock_light_curves', raising=False)
    model = importlib.import_module('mock_light_curves')
    helper = model.orbital_variation_components
    def original(time, period, ellipsoidal_amplitude, beaming_amplitude):
        return (-ellipsoidal_amplitude * math.cos(4 * math.pi * time / period),
                beaming_amplitude * math.sin(2 * math.pi * time / period))

    parameters = dict(P=10., i=.5, M_BH=8.5, M_S=.35, R_S=.8, rho_S=1.4, std=.001)
    state = np.random.get_state()
    try:
        np.random.seed(42)
        monkeypatch.setattr(model, 'orbital_variation_components', original)
        expected = model.generate_light_curve(**parameters)
        expected_next = np.random.random()
        np.random.seed(42)
        shared = Mock(wraps=helper)
        monkeypatch.setattr(model, 'orbital_variation_components', shared)
        actual = model.generate_light_curve(**parameters)
        actual_next = np.random.random()
    finally:
        np.random.set_state(state)
    for observed, reference in zip(actual, expected):
        np.testing.assert_array_equal(observed, reference)
    assert actual_next == expected_next
    assert shared.call_count == 19440


def test_archived_light_curve_uses_supplied_stellar_parameters(monkeypatch):
    import math
    import sys
    from pathlib import Path
    from unittest.mock import Mock

    archive = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli'
    monkeypatch.syspath_prepend(str(archive))
    monkeypatch.delitem(sys.modules, 'rahvar', raising=False)
    monkeypatch.delitem(sys.modules, 'mock_light_curves', raising=False)
    model = importlib.import_module('mock_light_curves')
    parameters = dict(P=10., i=.5, M_BH=8.5, M_S=.35, R_S=.8, rho_S=1.4, std=0.)
    ellipsoidal, beaming, _, _, semimajor_axis = model.get_amplitudes(10., .5, 8.5, .35, .8, 1.4)
    amplitudes = Mock(wraps=model.get_amplitudes)
    lensing = Mock(wraps=model.rahvar.rahvar_main)
    monkeypatch.setattr(model, 'get_amplitudes', amplitudes)
    monkeypatch.setattr(model.rahvar, 'rahvar_main', lensing)
    state = np.random.get_state()
    try:
        np.random.seed(42)
        signal, ellipsoidal_curve, beaming_curve, lensing_curve = model.generate_light_curve(**parameters)
    finally:
        np.random.set_state(state)
    amplitudes.assert_called_once_with(10., .5, 8.5, M_S=.35, R_S=.8, rho_S=1.4)
    assert lensing.call_count == 19440
    for call in (lensing.call_args_list[0], lensing.call_args_list[-1]):
        assert call.args[2:] == (.5, 8.5, .35, semimajor_axis)
    times = []
    time = 0
    for _ in range(19440):
        times.append(time)
        time += 27 / 19440
    expected_ellipsoidal = np.array([-ellipsoidal * math.cos(4 * math.pi * value / 10.) for value in times]) + 1
    expected_beaming = np.array([beaming * math.sin(2 * math.pi * value / 10.) for value in times]) + 1
    np.testing.assert_array_equal(ellipsoidal_curve, expected_ellipsoidal)
    np.testing.assert_array_equal(beaming_curve, expected_beaming)
    flattened = model.flatten(signal, 10., .5, 8.5, M_S=.35, R_S=.8, rho_S=1.4)
    np.testing.assert_allclose(flattened, lensing_curve, rtol=0., atol=3e-16)


def test_archived_light_curve_default_parameters_preserve_previous_outputs(monkeypatch):
    import sys
    from pathlib import Path

    archive = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli'
    monkeypatch.syspath_prepend(str(archive))
    monkeypatch.delitem(sys.modules, 'rahvar', raising=False)
    monkeypatch.delitem(sys.modules, 'mock_light_curves', raising=False)
    model = importlib.import_module('mock_light_curves')
    amplitude = model.get_amplitudes
    def previous(period, inclination, mass, **kwargs):
        return amplitude(period, inclination, mass, M_S=1, R_S=1, rho_S=1.41)

    state = np.random.get_state()
    try:
        np.random.seed(42)
        monkeypatch.setattr(model, 'get_amplitudes', previous)
        expected = model.generate_light_curve(10., .5, 8.5)
        expected_next = np.random.random()
        np.random.seed(42)
        monkeypatch.setattr(model, 'get_amplitudes', amplitude)
        actual = model.generate_light_curve(10., .5, 8.5)
        actual_next = np.random.random()
    finally:
        np.random.set_state(state)
    for observed, reference in zip(actual, expected):
        np.testing.assert_array_equal(observed, reference)
    assert actual_next == expected_next


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_archived_flatten_reuses_orbital_variations(dtype, monkeypatch):
    import math
    import sys
    from pathlib import Path
    from unittest.mock import Mock

    archive = Path(__file__).resolve().parents[1] / 'pergamon' / 'archive' / 'kartik_eli'
    monkeypatch.syspath_prepend(str(archive))
    monkeypatch.delitem(sys.modules, 'rahvar', raising=False)
    monkeypatch.delitem(sys.modules, 'mock_light_curves', raising=False)
    model = importlib.import_module('mock_light_curves')
    values = np.linspace(.9, 1.1, 17, dtype=dtype)
    original = values.copy()
    parameters = dict(P=10., i=.5, M_BH=8.5, M_S=.35, R_S=.8, rho_S=1.4, num_days=27)
    ellipsoidal, beaming, _, _, _ = model.get_amplitudes(10., .5, 8.5, .35, .8, 1.4)
    expected = values.copy()
    time = 0
    for index in range(len(values)):
        variation = -ellipsoidal * math.cos(4 * math.pi * time / 10.) + beaming * math.sin(2 * math.pi * time / 10.)
        expected[index] -= variation
        time += 27 / len(values)
    shared = Mock(wraps=model.orbital_variation_components)
    monkeypatch.setattr(model, 'orbital_variation_components', shared)
    actual = model.flatten(values, **parameters)
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(values, original)
    assert actual.dtype == expected.dtype
    assert shared.call_count == len(values)


def test_correlation_likelihood_normalizes_uncertain_data():
    state = SimpleNamespace(
        tempfrst=np.array([0., 1.]), tempseco=np.zeros(2),
        tempfrststdv=np.ones(2), tempsecostdv=np.ones(2),
    )
    np.testing.assert_allclose(retr_llik_corr(np.array([np.pi / 2., 0.]), state),
                               -np.log(2. * np.pi))
    assert retr_llik_corr(np.array([np.pi / 2., 1.]), state) < -np.log(2. * np.pi)


def test_optional_correlation_search_calls_pcat_backed_sampler(monkeypatch, tmp_path):
    monkeypatch.setenv('PERGAMON_PATH', str(tmp_path))
    module = importlib.import_module('pergamon.main')
    calls = []

    def fake_sampler(*args, **kwargs):
        calls.append(args)
        return {'angle': np.full(20, np.pi / 2.), 'intercept': np.zeros(20)}

    monkeypatch.setattr(module, 'sample_posterior', fake_sampler)
    pergamon.init(
        typeanls='defa', dictpopl={'pop': {'radistar': np.array([1., 1.2, 1.4]),
                                           'massstar': np.array([1., 1.1, 1.3])}},
        boolsrchcorr=True, boolmakeplot=False, booldiag=False,
    )
    assert calls


def test_init_accepts_flattened_array_population():
    dictpopl = {
        'pop': {
            'radistar': np.array([1.0, 1.2]),
            'massstar': np.array([1.0, 1.1]),
            'amplbeammodl': np.array([1.5, 2.5]),
            'ampellimodl': np.array([3.5, 4.5]),
            'amplslenmodl': np.array([5.5, 6.5]),
        }
    }

    result = pergamon.init(
        typeanls='defa',
        dictpopl=dictpopl,
        boolmakeplot=False,
        booldiag=False,
    )

    assert 'pop' in result
    np.testing.assert_allclose(result['pop']['radistar'][0], np.array([1.0, 1.2]))
    np.testing.assert_allclose(result['pop']['massstar'][0], np.array([1.0, 1.1]))
    np.testing.assert_allclose(result['pop']['amplbeammodl'][0], np.array([1.5, 2.5]))
    np.testing.assert_allclose(result['pop']['ampellimodl'][0], np.array([3.5, 4.5]))
    np.testing.assert_allclose(result['pop']['amplslenmodl'][0], np.array([5.5, 6.5]))


def test_init_uses_repository_runtime_paths(monkeypatch, tmp_path):
    monkeypatch.setenv('PERGAMON_PATH', str(tmp_path))

    dictpopl = {
        'pop': {
            'radistar': np.array([1.0, 1.2]),
            'massstar': np.array([1.0, 1.1]),
        }
    }

    result = pergamon.init(
        typeanls='defa',
        dictpopl=dictpopl,
        boolmakeplot=False,
        booldiag=False,
    )

    assert 'pop' in result
    np.testing.assert_allclose(result['pop']['radistar'][0], np.array([1.0, 1.2]))
    assert (tmp_path / 'data' / 'defa').is_dir()
    assert (tmp_path / 'visuals' / 'defa').is_dir()


def test_retr_subp_accepts_python_list_indices():
    dictpopl = {'pop': {'radistar': [np.array([1.0, 2.0, 3.0]), '']}}
    dictnumbsamp = {}
    dictindxsamp = {}

    pergamon.retr_subp(dictpopl, 'pop', 'small', [0, 2], dictnumbsamp, dictindxsamp)

    np.testing.assert_array_equal(dictpopl['small']['radistar'][0], np.array([1.0, 3.0]))
    np.testing.assert_array_equal(dictindxsamp['pop']['small'], np.array([0, 2]))
    assert dictnumbsamp['small'] == 2


def test_classified_population_partition_preserves_target_ids():
    relevant = [7, 2]
    groups = pergamon.partition_classified_population(
        relevant=relevant, irrelevant=[5, 9], positive=[7, 5], negative=[2, 9],
    )
    expected = {
        're': [7, 2], 'ir': [5, 9], 'po': [7, 5], 'ne': [2, 9],
        'trpo': [7], 'trne': [9], 'flpo': [5], 'flne': [2],
    }
    assert set(groups) == set(expected)
    assert groups['re'] is relevant
    for name, indices in expected.items():
        np.testing.assert_array_equal(groups[name], indices)


def test_occurrence_rate_accounts_for_target_detection_efficiency():
    detections = [1, 0, 0]
    efficiencies = [1.0, 0.5, 0.5]
    assert pergamon.estimate_occurrence_rate(detections, efficiencies) == pytest.approx(2 / 3, abs=1e-5)
    assert pergamon.log_likelihood_occurrence_rate(0.5, [1, 0], [1.0, 0.5]) == pytest.approx(
        np.log(0.5 * 0.75)
    )
    assert pergamon.estimate_occurrence_rate([0, 0], [1.0, 0.5]) == 0.0
    assert pergamon.estimate_occurrence_rate([1, 1], [1.0, 0.5]) == 1.0


def test_occurrence_rate_accounts_for_inverted_control_false_alarms():
    detections = [1, 0, 0]
    efficiencies = [0.8, 0.5, 0.4]
    false_alarm_probabilities = [0.1, 0.1, 0.1]

    likelihood_with_control = pergamon.log_likelihood_occurrence_rate(
        0.5, detections, efficiencies, false_alarm_probabilities
    )
    likelihood_without_control = pergamon.log_likelihood_occurrence_rate(
        0.5, detections, efficiencies
    )

    assert np.isfinite(likelihood_with_control)
    assert likelihood_with_control != likelihood_without_control
    assert pergamon.estimate_occurrence_rate(
        detections, efficiencies, false_alarm_probabilities
    ) < pergamon.estimate_occurrence_rate(detections, efficiencies)
    rate_grid = np.array([0.0, 0.5, 1.0])
    grid_likelihood = pergamon.log_likelihood_occurrence_rate(
        rate_grid, detections, efficiencies, false_alarm_probabilities
    )
    scalar_likelihood = np.array([
        pergamon.log_likelihood_occurrence_rate(
            rate, detections, efficiencies, false_alarm_probabilities
        )
        for rate in rate_grid
    ])
    np.testing.assert_allclose(grid_likelihood, scalar_likelihood)


@pytest.mark.parametrize('bad_position', [None, 0, 1])
@pytest.mark.parametrize('invalid_kind', ['masked', 'complex'])
def test_detection_performance_reuses_shared_validation(bad_position, invalid_kind, monkeypatch):
    from unittest.mock import Mock
    from tdpy.numerics import has_masked_or_complex_values
    import pergamon.occurrence as occurrence

    values = [np.array([1., 1., 0., 0.]), np.array([1., 0., 1., 0.])]
    if bad_position is not None:
        values[bad_position] = (np.ma.array(values[bad_position], mask=[False, True, False, False])
                                if invalid_kind == 'masked' else values[bad_position].astype(complex))
    shared = Mock(wraps=has_masked_or_complex_values)
    if bad_position is None:
        monkeypatch.setattr(occurrence, 'has_masked_or_complex_values',
                            lambda value: np.ma.is_masked(value) or np.iscomplexobj(value))
        expected = occurrence.estimate_detection_performance(*values)
        monkeypatch.setattr(occurrence, 'has_masked_or_complex_values', shared)
        assert occurrence.estimate_detection_performance(*values) == expected
    else:
        monkeypatch.setattr(occurrence, 'has_masked_or_complex_values', shared)
        with pytest.raises(ValueError, match='classification labels must be unmasked real values'):
            occurrence.estimate_detection_performance(*values)
    checked = values if bad_position is None else values[:bad_position + 1]
    assert len(shared.call_args_list) == len(checked)
    assert all(call.args[0] is value for call, value in zip(shared.call_args_list, checked))


def test_simulated_classification_corrects_occurrence_for_recovery_and_false_alarms():
    true_labels = [1, 1, 1, 0, 0, 0, 0, 0, 0, 0]
    recovered_labels = [1, 1, 0, 1, 0, 0, 0, 0, 0, 0]
    detected = [1, 0, 0]

    result = pergamon.estimate_occurrence_rate_from_simulated_labels(
        detected, true_labels, recovered_labels
    )

    assert result["completeness"] == pytest.approx(2 / 3)
    assert result["false_discovery_rate"] == pytest.approx(1 / 3)
    assert result["false_positive_rate"] == pytest.approx(1 / 7)
    assert result["estimated_true_detections"] == pytest.approx(2 / 3)
    assert result["occurrence_rate"] == pytest.approx(1 / 3)


def test_simulated_classification_rejects_occurrence_above_one():
    with pytest.raises(ValueError, match="occurrence above one"):
        pergamon.estimate_occurrence_rate_from_simulated_labels(
            [1], [1, 1, 0], [1, 0, 0]
        )


@pytest.mark.parametrize("true_labels, recovered_labels, message", [
    ([0, 0], [0, 0], "positive truth"),
    ([1, 1], [0, 0], "recovered positive"),
    ([1, 1], [1, 1], "negative truth"),
    ([1, 0], [1], "matching nonempty binary"),
    ([1, 2], [1, 0], "matching nonempty binary"),
    (np.ma.array([1, 0], mask=[True, False]), [1, 0], "unmasked real"),
    ([1.0 + 0.1j, 0.0], [1, 0], "unmasked real"),
])
def test_simulated_classification_requires_defined_binary_metrics(
    true_labels, recovered_labels, message
):
    with pytest.raises(ValueError, match=message):
        pergamon.estimate_detection_performance(true_labels, recovered_labels)


def test_compact_object_occurrence_rate_reads_precomputed_miletos_signatures():
    signatures = {
        'amplbeammodl': np.array([1.0, 2.0, 3.0]),
        'ampellimodl': np.array([4.0, 5.0, 6.0]),
        'amplslenmodl': np.array([7.0, 8.0, 9.0]),
    }
    received = {}

    def recovery_model(population_signatures):
        received.update(population_signatures)
        return np.array([1.0, 0.5, 0.5])

    occurrence_rate = pergamon.estimate_compact_object_occurrence_rate(
        [1, 0, 0], signatures, recovery_model
    )

    assert occurrence_rate == pytest.approx(2 / 3, abs=1e-5)
    for name, values in signatures.items():
        np.testing.assert_array_equal(received[name], values)


@pytest.mark.parametrize("masked_name", ["detected", "amplbeammodl", "ampellimodl", "amplslenmodl"])
def test_compact_object_occurrence_rejects_masks_before_recovery(masked_name):
    detected = np.array([1, 0])
    signatures = {name: np.array([1.0, 2.0]) for name in ("amplbeammodl", "ampellimodl", "amplslenmodl")}
    if masked_name == "detected":
        detected = np.ma.array(detected, mask=[True, False])
    else:
        signatures[masked_name] = np.ma.array(signatures[masked_name], mask=[True, False])
    with pytest.raises(ValueError, match="unmasked"):
        pergamon.estimate_compact_object_occurrence_rate(
            detected, signatures, lambda values: pytest.fail("must reject before recovery"),
        )


@pytest.mark.parametrize("masked_index", range(3))
def test_occurrence_rejects_masked_survey_inputs(masked_index):
    arguments = [np.array([1, 0]), np.array([1.0, 0.5]), np.array([0.0, 0.0])]
    arguments[masked_index] = np.ma.array(arguments[masked_index], mask=[True, False])
    with pytest.raises(ValueError, match="unmasked"):
        pergamon.estimate_occurrence_rate(*arguments)


def test_unmasked_survey_arrays_preserve_the_occurrence_estimate():
    expected = pergamon.estimate_occurrence_rate([1, 0, 0], [1.0, 0.5, 0.5])
    actual = pergamon.estimate_occurrence_rate(
        np.ma.array([1, 0, 0], mask=False), np.ma.array([1.0, 0.5, 0.5], mask=False),
    )
    assert actual == expected


def test_compact_object_occurrence_rate_rejects_missing_or_misaligned_signatures():
    signatures = {
        'amplbeammodl': np.array([1.0, 2.0]),
        'ampellimodl': np.array([3.0, 4.0]),
    }
    with pytest.raises(ValueError, match="missing compact-object amplitudes"):
        pergamon.estimate_compact_object_occurrence_rate(
            [1, 0], signatures, lambda values: np.ones(2)
        )

    signatures['amplslenmodl'] = np.array([5.0])
    with pytest.raises(ValueError, match="finite per-target arrays"):
        pergamon.estimate_compact_object_occurrence_rate(
            [1, 0], signatures, lambda values: np.ones(2)
        )


def test_occurrence_rate_rejects_uninformative_or_invalid_survey_data():
    assert pergamon.log_likelihood_occurrence_rate(1.1, [0], [1.0]) == -np.inf
    with pytest.raises(ValueError, match="probabilities"):
        pergamon.estimate_occurrence_rate([0], [1.1])
    with pytest.raises(ValueError, match="positive detection efficiency"):
        pergamon.estimate_occurrence_rate([0], [0.0])
    with pytest.raises(ValueError, match="zero detection efficiency"):
        pergamon.estimate_occurrence_rate([1], [0.0])
    with pytest.raises(ValueError, match="zeros and ones"):
        pergamon.estimate_occurrence_rate([2], [1.0])


def test_compact_object_model_functions_are_not_population_package_exports():
    assert not hasattr(pergamon, 'compute_photometric_signatures')
    assert not hasattr(pergamon, 'derive_compact_object_features')
