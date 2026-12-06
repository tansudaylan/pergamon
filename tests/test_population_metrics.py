import numpy as np
import pytest
from pergamon import catalogs
from pergamon import emission_spectroscopy as metrics


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_exoplanet_archive_uncertainty_uses_shared_arithmetic(dtype):
    import ast
    from pathlib import Path
    from unittest.mock import Mock
    import pandas as pd
    from tdpy.statistics import mean_signed_uncertainty
    from tdpy.verbosity import print

    source = Path(catalogs.__file__)
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
                   and node.targets[0].id == 'stdv' and isinstance(node.value, ast.Call)
                   and isinstance(node.value.func, ast.Name) and node.value.func.id == 'mean_signed_uncertainty']
    assert len(assignments) == 1
    table = pd.DataFrame({'pl_radeerr1': np.array([0.4, np.nan, 0.0], dtype=dtype),
                          'pl_radeerr2': np.array([-0.2, -0.3, 0.0], dtype=dtype)})
    original = table.copy(deep=True)
    shared = Mock(wraps=mean_signed_uncertainty)
    namespace = {'objtexar': table, 'strgvarbexar': 'pl_rade', 'indx': np.array([2, 1, 0]),
                 'mean_signed_uncertainty': shared}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    expected = (table['pl_radeerr1'][namespace['indx']].values - table['pl_radeerr2'][namespace['indx']].values) / 2.
    np.testing.assert_equal(namespace['stdv'], expected)
    assert namespace['stdv'].dtype == expected.dtype
    assert catalogs.mean_signed_uncertainty is mean_signed_uncertainty
    shared.assert_called_once()
    assert shared.call_args.kwargs == {'divisor': 2.}
    pd.testing.assert_frame_equal(table, original)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('container', ['array', 'masked', 'quantity'])
def test_equilibrium_temperature_uncertainty_reuses_quadrature(dtype, container, monkeypatch):
    from astropy import units as u
    from unittest.mock import Mock
    from tdpy.numerics import quadrature_pair

    values = [np.array(value, dtype=dtype) for value in (
        [1000., 800., 500.], [6000., 5000., 0.], [300., 200., 100.],
        [1., 0.8, 0.], [0.1, 0.04, 0.1],
    )]
    if container == 'masked':
        values[2] = np.ma.array(values[2], mask=[False, True, False])
    elif container == 'quantity':
        values = [value * unit for value, unit in zip(values, (u.K, u.K, u.K, u.R_sun, u.R_sun))]
    originals = [value.copy() for value in values]
    assert catalogs.quadrature_pair is quadrature_pair
    shared = Mock(wraps=quadrature_pair)
    monkeypatch.setattr(catalogs, 'quadrature_pair', shared)
    with np.errstate(all='ignore'):
        expected = values[0] * np.sqrt((values[2] / values[1])**2 + (0.5 * values[4] / values[3])**2)
        actual = catalogs._propagate_equilibrium_temperature_uncertainty(*values)
    np.testing.assert_equal(actual, expected)
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    assert type(actual) is type(expected) and actual.dtype == expected.dtype
    shared.assert_called_once()
    with np.errstate(all='ignore'):
        np.testing.assert_equal(shared.call_args.args[0], values[2] / values[1])
        np.testing.assert_equal(shared.call_args.args[1], 0.5 * values[4] / values[3])
    for value, original in zip(values, originals):
        np.testing.assert_equal(value, original)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_stellar_luminosity_uses_shared_scaling(dtype):
    import ast
    from pathlib import Path
    from types import SimpleNamespace
    from unittest.mock import Mock
    from tdpy.stellar import stellar_luminosity_from_radius_temperature

    path = Path(catalogs.__file__)
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text(), filename=str(path))
    matches = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
               and isinstance(node.func, ast.Attribute) and node.func.attr == 'setp_dict'
               and len(node.args) >= 3 and isinstance(node.args[1], ast.Constant)
               and node.args[1].value == 'lumistar']
    assert len(matches) == 1 and catalogs.stellar_luminosity_from_radius_temperature is stellar_luminosity_from_radius_temperature
    radius = np.array([.5, 1., 2.], dtype=dtype)
    temperature = np.array([3000., 5778., 7000.], dtype=dtype)
    originals = radius.copy(), temperature.copy()
    table = {'radistar': [radius], 'tmptstar': [temperature]}
    capture = Mock()
    shared = Mock(wraps=stellar_luminosity_from_radius_temperature)
    namespace = {'tdpy': SimpleNamespace(setp_dict=capture), 'dicttoii': table,
                 'stellar_luminosity_from_radius_temperature': shared}
    exec(compile(ast.Expression(matches[0]), str(path), 'eval'), namespace)
    capture.assert_called_once()
    np.testing.assert_array_equal(capture.call_args.args[2], radius**2 * (temperature / 5778.)**4)
    assert capture.call_args.args[2].dtype == dtype
    shared.assert_called_once_with(radius, temperature)
    np.testing.assert_array_equal(radius, originals[0])
    np.testing.assert_array_equal(temperature, originals[1])


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('container', ['array', 'masked', 'quantity'])
def test_stellar_luminosity_uncertainty_reuses_quadrature(dtype, container):
    import ast
    from astropy import units as u
    from pathlib import Path
    from types import SimpleNamespace
    from unittest.mock import Mock
    from tdpy.numerics import quadrature_pair

    path = Path(catalogs.__file__)
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text(), filename=str(path))
    matches = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
               and isinstance(node.func, ast.Attribute) and node.func.attr == 'setp_dict'
               and len(node.args) >= 3 and isinstance(node.args[1], ast.Constant)
               and node.args[1].value == 'stdvlumistar']
    assert len(matches) == 1 and catalogs.quadrature_pair is quadrature_pair
    values = {name: np.array(data, dtype=dtype) for name, data in {
        'lumistar': [1., 2., 3.], 'stdvradistar': [.1, .2, .3], 'radistar': [1., 2., 0.],
        'stdvtmptstar': [100., 200., 300.], 'tmptstar': [5000., 6000., 0.],
    }.items()}
    if container == 'masked':
        values['stdvradistar'] = np.ma.array(values['stdvradistar'], mask=[False, True, False])
    elif container == 'quantity':
        for name, unit in {'lumistar': u.L_sun, 'stdvradistar': u.R_sun, 'radistar': u.R_sun,
                           'stdvtmptstar': u.K, 'tmptstar': u.K}.items():
            values[name] = values[name] * unit
    original = {name: value.copy() for name, value in values.items()}
    table = {name: [value] for name, value in values.items()}
    capture = Mock()
    shared = Mock(wraps=quadrature_pair)
    namespace = {'tdpy': SimpleNamespace(setp_dict=capture), 'dicttoii': table, 'quadrature_pair': shared}
    with np.errstate(all='ignore'):
        expected = values['lumistar'] * np.sqrt(
            (2 * values['stdvradistar'] / values['radistar'])**2
            + (4 * values['stdvtmptstar'] / values['tmptstar'])**2)
        exec(compile(ast.Expression(matches[0]), str(path), 'eval'), namespace)
    capture.assert_called_once()
    assert capture.call_args.args[:2] == (table, 'stdvlumistar')
    actual = capture.call_args.args[2]
    np.testing.assert_equal(actual, expected)
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    assert type(actual) is type(expected) and actual.dtype == expected.dtype
    shared.assert_called_once()
    for name in values:
        np.testing.assert_equal(values[name], original[name])


def test_equilibrium_temperature_uncertainty_is_absolute_kelvin():
    stellar_temperature = 6000.0
    stellar_temperature_uncertainty = 300.0
    stellar_radius = 1.0
    stellar_radius_uncertainty = 0.1
    radius_over_semimajor_axis = 0.1
    equilibrium_temperature = stellar_temperature * np.sqrt(0.5 * radius_over_semimajor_axis)
    expected_uncertainty = equilibrium_temperature * np.sqrt(
        (stellar_temperature_uncertainty / stellar_temperature) ** 2
        + (0.5 * stellar_radius_uncertainty / stellar_radius) ** 2
    )

    actual = catalogs._propagate_equilibrium_temperature_uncertainty(
        equilibrium_temperature,
        stellar_temperature_k=stellar_temperature,
        stellar_temperature_uncertainty_k=stellar_temperature_uncertainty,
        stellar_radius_solar=stellar_radius,
        stellar_radius_uncertainty_solar=stellar_radius_uncertainty,
    )

    np.testing.assert_allclose(actual, expected_uncertainty, rtol=1e-12)
    assert actual > 1.0

    rng = np.random.default_rng(42)
    temperature_draws = rng.normal(stellar_temperature, stellar_temperature_uncertainty, 100000)
    radius_draws = rng.normal(stellar_radius, stellar_radius_uncertainty, 100000)
    monte_carlo_draws = temperature_draws * np.sqrt(0.5 * radius_over_semimajor_axis * radius_draws)
    np.testing.assert_allclose(actual, np.std(monte_carlo_draws, ddof=1), rtol=0.01)


def test_missing_planet_metrics_remain_nan_without_runtime_warning():
    values = {
        'masscomp': [1.0, 1.0],
        'radicomp': [2.0, 2.0],
        'tmptcomp': [800.0, np.nan],
        'radistar': [1.0, 1.0],
        'magtsystJbnd': [10.0, 10.0],
        'magtsystKbnd': [10.0, 10.0],
        'tmptstar': [5700.0, 5700.0],
    }
    population = {name: [np.asarray(data)] for name, data in values.items()}

    with np.errstate(all='raise'):
        metrics.calc_tsmmesmm(population)

    for name in ('tsmm', 'stdvtsmm', 'esmm', 'stdvesmm'):
        assert np.isfinite(population[name][0][0])
        assert np.isnan(population[name][0][1])
