"""Synthetic catalog rows exercise enrichment without pretending to be observations."""

from datetime import datetime, timezone
import sys
from urllib.parse import parse_qs, urlparse

import numpy as np
import pandas as pd
import pytest

from pergamon.exoplanet_catalog import (
    add_aegis_radio_predictions,
    add_measured_host_features,
    add_measured_orbit_orientation,
    add_energy_limited_loss_timescale,
    attach_atmosphere_observations,
    build_exoplanet_catalogs,
    build_planet_pair_catalog,
    build_system_catalog,
    enrich_exoplanets,
    load_confirmed_exoplanets,
    load_mast_spectra,
)


def example_planets():
    return pd.DataFrame({
        "pl_name": ["Test c", "Test b", "Test d", "Other b"],
        "hostname": ["Test", "Test", "Test", "Other"],
        "ra": [266.4051, 266.4051, 266.4051, np.nan],
        "dec": [-28.936175, -28.936175, -28.936175, np.nan],
        "pl_orbper": [2.0, 1.0, 4.0, 10.0],  # [day]
        "pl_masse": [2.0, 1.0, np.nan, np.nan],  # [Earth mass]
        "pl_rade": [1.2, 1.0, 1.5, 1.0],  # [Earth radius]
        "st_mass": [1.0, 1.0, 1.0, 1.0],  # [solar mass]
        "st_rad": [1.0, 1.0, 1.0, 1.0],  # [solar radius]
        "st_rotp": [20.0, 20.0, 20.0, np.nan],  # [day]
        "pl_orbeccen": [0.1, 0.0, np.nan, np.nan],
        "sy_pnum": [3, 3, 3, 1],
    })


def test_catalog_builder_accepts_sourced_rubin_host_spectra():
    import pergamon.exoplanet_catalog as catalog

    planets = example_planets()
    wavelengths = np.array([4000., 5000., 6000.])
    spectra = {'Test': {'wavelength_angstrom': wavelengths, 'flux_lambda': np.full(3, 1e-14),
                        'source_reference': 'test spectrum'}}
    passbands = {'g': (wavelengths, np.array([0., 1., 0.]))}
    expected = catalog.add_rubin_host_magnitudes(catalog.enrich_exoplanets(planets), spectra, passbands,
                                                 throughput_reference='test throughput')
    actual = catalog.build_exoplanet_catalogs(planets, rubin_host_spectra=spectra,
                                               rubin_passbands=passbands,
                                               rubin_throughput_reference='test throughput')['planets']
    pd.testing.assert_series_equal(actual['host_rubin_g_ab_mag'], expected['host_rubin_g_ab_mag'])
    assert actual.loc[0, 'host_rubin_spectrum_source'] == 'test spectrum'
    assert actual.loc[0, 'host_rubin_throughput_source'] == 'test throughput'
    assert pd.isna(actual.loc[3, 'host_rubin_g_ab_mag'])
    assert 'host_rubin_g_ab_mag' not in planets


@pytest.mark.parametrize('provided', [
    {'rubin_host_spectra': {}},
    {'rubin_passbands': {}},
    {'rubin_throughput_reference': 'source'},
    {'rubin_host_spectra': {}, 'rubin_passbands': {}},
    {'rubin_host_spectra': {}, 'rubin_throughput_reference': 'source'},
    {'rubin_passbands': {}, 'rubin_throughput_reference': 'source'},
])
def test_catalog_builder_requires_complete_rubin_inputs(provided):
    with pytest.raises(ValueError, match='requires spectra, passbands, and a throughput reference'):
        build_exoplanet_catalogs(example_planets(), **provided)
    assert 'host_rubin_g_ab_mag' not in build_exoplanet_catalogs(example_planets())['planets']


@pytest.mark.parametrize('grid_name', ['passband', 'spectrum'])
@pytest.mark.parametrize('case', ['increasing', 'duplicate', 'descending', 'nan'])
def test_rubin_host_magnitudes_reuse_wavelength_order_check(grid_name, case, monkeypatch):
    from unittest.mock import Mock
    import pergamon.exoplanet_catalog as catalog
    from tdpy.statistics import has_nonpositive_adjacent_difference

    planets = example_planets()
    original_planets = planets.copy(deep=True)
    band_grid = np.array([4000., 5000., 6000.])  # [Angstrom]
    spectrum_grid = band_grid.copy()
    target = band_grid if grid_name == 'passband' else spectrum_grid
    if case == 'duplicate':
        target[1] = target[0]
    elif case == 'descending':
        target[:] = target[::-1]
    elif case == 'nan':
        target[1] = np.nan
    original_grids = band_grid.copy(), spectrum_grid.copy()
    spectra = {'Test': {'wavelength_angstrom': spectrum_grid, 'flux_lambda': np.full(3, 1e-15),
                        'source_reference': 'synthetic spectrum'}}
    passbands = {'g': (band_grid, np.array([0., 1., 0.]))}
    arguments = (planets, spectra, passbands)
    assert catalog.has_nonpositive_adjacent_difference is has_nonpositive_adjacent_difference
    monkeypatch.setattr(catalog, 'has_nonpositive_adjacent_difference',
                        lambda values: np.any(np.diff(values) <= 0))
    if case == 'increasing':
        expected = catalog.add_rubin_host_magnitudes(*arguments, throughput_reference='synthetic')
    else:
        with pytest.raises(ValueError) as expected_error:
            catalog.add_rubin_host_magnitudes(*arguments, throughput_reference='synthetic')
    shared = Mock(wraps=has_nonpositive_adjacent_difference)
    monkeypatch.setattr(catalog, 'has_nonpositive_adjacent_difference', shared)
    if case == 'increasing':
        actual = catalog.add_rubin_host_magnitudes(*arguments, throughput_reference='synthetic')
        pd.testing.assert_frame_equal(actual, expected, check_exact=True)
    else:
        with pytest.raises(ValueError) as actual_error:
            catalog.add_rubin_host_magnitudes(*arguments, throughput_reference='synthetic')
        assert str(actual_error.value) == str(expected_error.value)
    assert shared.call_count == (2 if case == 'increasing' else (grid_name == 'spectrum') + (case != 'nan'))
    pd.testing.assert_frame_equal(planets, original_planets)
    np.testing.assert_equal(band_grid, original_grids[0])
    np.testing.assert_equal(spectrum_grid, original_grids[1])


def test_rubin_host_magnitudes_use_supplied_spectra_and_keep_missing_hosts(monkeypatch):
    from astropy.constants import c
    from unittest.mock import Mock
    import pergamon.exoplanet_catalog as catalog
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes
    from tdpy.astro import ab_reference_flux_jansky
    from tdpy.spectral import photon_weighted_flux_jansky

    planets = example_planets()
    original = planets.copy(deep=True)
    wavelength = np.linspace(3000.0, 11000.0, 8001)
    flux = 3631e-23 * c.to_value('Angstrom/s') / wavelength**2
    spectra = {'Test': {'wavelength_angstrom': wavelength, 'flux_lambda': flux,
                        'source_reference': 'synthetic flat AB spectrum'}}
    passbands = {'g': (np.array([4000., 4500., 5500., 6000.]), np.array([0., 1., 1., 0.])),
                 'r': (np.array([6000., 6500., 7500., 8000.]), np.array([0., 1., 1., 0.]))}

    shared = Mock(wraps=catalog.magnitude_from_flux_ratio)
    assert catalog.ab_reference_flux_jansky is ab_reference_flux_jansky
    reference_flux = Mock(wraps=ab_reference_flux_jansky)
    assert catalog.photon_weighted_flux_jansky is photon_weighted_flux_jansky
    band_flux = Mock(wraps=photon_weighted_flux_jansky)
    monkeypatch.setattr(catalog, 'magnitude_from_flux_ratio', shared)
    monkeypatch.setattr(catalog, 'ab_reference_flux_jansky', reference_flux)
    monkeypatch.setattr(catalog, 'photon_weighted_flux_jansky', band_flux)
    result = add_rubin_host_magnitudes(planets, spectra, passbands, throughput_reference='synthetic filters')

    pd.testing.assert_frame_equal(planets, original)
    assert result.loc[:2, 'host_rubin_g_ab_mag'].to_numpy() == pytest.approx(np.zeros(3), abs=1e-5)
    assert result.loc[:2, 'host_rubin_r_ab_mag'].to_numpy() == pytest.approx(np.zeros(3), abs=1e-5)
    assert pd.isna(result.loc[3, 'host_rubin_g_ab_mag'])
    assert result.loc[0, 'host_rubin_spectrum_source'] == 'synthetic flat AB spectrum'
    assert result.loc[0, 'host_rubin_throughput_source'] == 'synthetic filters'
    assert pd.isna(result.loc[3, 'host_rubin_spectrum_source'])
    assert shared.call_count == 2
    assert reference_flux.call_count == 2
    assert band_flux.call_count == 2
    assert all(call.kwargs == {'conversion_order': 'integral'} for call in band_flux.call_args_list)
    for band, invocation in zip(('g', 'r'), shared.call_args_list, strict=True):
        mean, reference = invocation.args
        assert reference == 3631.0
        assert type(reference) is float
        assert result.loc[0, f'host_rubin_{band}_ab_mag'] == -2.5 * np.log10(mean / reference)


def test_rubin_host_magnitudes_use_tdpy():
    import subprocess

    code = '''
import numpy as np
import pandas as pd
from astropy.constants import c
from scipy.integrate import trapezoid
import tdpy.astro
import tdpy.spectral
assert callable(tdpy.astro.magnitude_from_flux_ratio)
assert callable(tdpy.astro.ab_reference_flux_jansky)
assert callable(tdpy.spectral.photon_weighted_flux_jansky)
from pergamon.exoplanet_catalog import add_rubin_host_magnitudes, photon_weighted_flux_jansky
planets = pd.DataFrame({'hostname': ['Test']})
spectra = {'Test': {'wavelength_angstrom': [4000., 5000., 6000.],
                    'flux_lambda': [1e-15, 2e-15, 1e-15], 'source_reference': 'test'}}
passbands = {'g': ([4000., 5000., 6000.], [0., 1., 0.])}
result = add_rubin_host_magnitudes(planets, spectra, passbands, throughput_reference='test')
wavelength = np.array([4000., 5000., 6000.])
flux = np.array([1e-15, 2e-15, 1e-15])
response = np.array([0., 1., 0.])
fnu = flux * wavelength**2 / c.to_value('Angstrom/s') * 1e23
per_sample = trapezoid(fnu * response / wavelength, wavelength) / trapezoid(response / wavelength, wavelength)
assert photon_weighted_flux_jansky(wavelength, flux, response) == per_sample
mean_fnu = trapezoid(flux * response * wavelength, wavelength) / trapezoid(response / wavelength, wavelength) / c.to_value('Angstrom/s') / 1e-23
assert photon_weighted_flux_jansky(wavelength, flux, response, conversion_order='integral') == mean_fnu
assert result.loc[0, 'host_rubin_g_ab_mag'] == -2.5 * np.log10(mean_fnu / 3631.)
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_rubin_host_magnitudes_leave_uncovered_bands_missing():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectra = {'Test': {'wavelength_angstrom': [4000., 5000., 6000.],
                        'flux_lambda': [1e-15, 1e-15, 1e-15], 'source_reference': 'example'}}
    passbands = {'g': ([4000., 5000., 6000.], [0., 1., 0.]),
                 'r': ([5500., 6000., 7000.], [0., 1., 0.])}
    result = add_rubin_host_magnitudes(example_planets(), spectra, passbands, throughput_reference='filters')
    assert np.isfinite(result.loc[0, 'host_rubin_g_ab_mag'])
    assert pd.isna(result.loc[0, 'host_rubin_r_ab_mag'])


def test_rubin_host_magnitude_error_tracks_original_spectrum_samples():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    wavelength = np.array([4000., 5000., 6000.])
    flux = np.array([1.e-15, 2.e-15, 1.e-15])
    error = np.array([1.e-16, 2.e-16, 1.e-16])
    spectrum = {'wavelength_angstrom': wavelength, 'flux_lambda': flux,
                'flux_error_lambda': error, 'source_reference': 'synthetic spectrum'}
    bands = {'g': ([4000., 4500., 5000., 5500., 6000.], [0., 1., 1., 1., 0.])}
    result = add_rubin_host_magnitudes(example_planets(), {'Test': spectrum}, bands,
                                       throughput_reference='synthetic filter')
    without_error = {name: value for name, value in spectrum.items() if name != 'flux_error_lambda'}
    baseline = add_rubin_host_magnitudes(example_planets(), {'Test': without_error}, bands,
                                         throughput_reference='synthetic filter')
    np.testing.assert_array_equal(result['host_rubin_g_ab_mag'], baseline['host_rubin_g_ab_mag'])
    assert 'host_rubin_g_ab_mag_error' not in baseline
    contributions = []
    for index in range(len(flux)):
        delta = np.zeros_like(flux)
        delta[index] = error[index] * 1.e-4
        magnitudes = []
        for sign in (-1., 1.):
            trial = {**spectrum, 'flux_lambda': flux + sign * delta}
            value = add_rubin_host_magnitudes(example_planets(), {'Test': trial}, bands,
                                              throughput_reference='synthetic filter')
            magnitudes.append(value.loc[0, 'host_rubin_g_ab_mag'])
        contributions.append((magnitudes[1] - magnitudes[0]) / (2.e-4))
    expected = np.linalg.norm(contributions)
    assert result.loc[0, 'host_rubin_g_ab_mag_error'] == pytest.approx(expected, rel=1.e-7)
    assert pd.isna(result.loc[3, 'host_rubin_g_ab_mag_error'])
    np.testing.assert_array_equal(spectrum['flux_lambda'], flux)
    np.testing.assert_array_equal(spectrum['flux_error_lambda'], error)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('uncertainty_kind', ['independent', 'covariance'])
def test_rubin_host_magnitude_uncertainty_reuses_ordered_sum(dtype, uncertainty_kind, monkeypatch):
    from unittest.mock import Mock
    from pergamon import exoplanet_catalog as catalog
    from tdpy.statistics import sum_of_products

    wavelength = np.array([4000., 5000., 6000.], dtype=dtype)
    flux = np.array([1.e-15, 2.e-15, 1.e-15], dtype=dtype)
    error = np.array([1.e-16, 2.e-16, 1.e-16], dtype=dtype)
    spectrum = {'wavelength_angstrom': wavelength, 'flux_lambda': flux, 'source_reference': 'synthetic'}
    if uncertainty_kind == 'independent':
        spectrum['flux_error_lambda'] = error
    else:
        spectrum['flux_covariance_lambda'] = np.diag(error.astype(float)**2)
    snapshots = {name: value.copy() for name, value in spectrum.items() if isinstance(value, np.ndarray)}
    bands = {'g': ([4000., 4500., 5000., 5500., 6000.], [0., 1., 1., 1., 0.])}
    assert catalog.sum_of_products is sum_of_products
    monkeypatch.setattr(catalog, 'sum_of_products', lambda first, second: np.sum(first * second))
    expected = catalog.add_rubin_host_magnitudes(example_planets(), {'Test': spectrum}, bands,
                                                 throughput_reference='filters')
    shared = Mock(wraps=sum_of_products)
    monkeypatch.setattr(catalog, 'sum_of_products', shared)
    actual = catalog.add_rubin_host_magnitudes(example_planets(), {'Test': spectrum}, bands,
                                               throughput_reference='filters')
    pd.testing.assert_frame_equal(actual, expected, check_exact=True)
    shared.assert_called_once()
    assert shared.call_args.args[0].shape == shared.call_args.args[1].shape
    for name, snapshot in snapshots.items():
        np.testing.assert_array_equal(spectrum[name], snapshot)


def test_rubin_host_magnitude_error_propagates_spectral_covariance():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    wavelength = np.array([4000., 5000., 6000.])
    flux = np.array([1.e-15, 2.e-15, 1.e-15])
    error = np.array([1.e-16, 2.e-16, 1.e-16])
    correlation = np.array([[1., 0.4, 0.2], [0.4, 1., 0.3], [0.2, 0.3, 1.]])
    covariance = np.outer(error, error) * correlation
    original = covariance.copy()
    spectrum = {'wavelength_angstrom': wavelength, 'flux_lambda': flux,
                'flux_covariance_lambda': covariance, 'source_reference': 'synthetic spectrum'}
    bands = {'g': ([4000., 4500., 5000., 5500., 6000.], [0., 1., 1., 1., 0.])}
    result = add_rubin_host_magnitudes(example_planets(), {'Test': spectrum}, bands,
                                       throughput_reference='synthetic filter')
    sensitivities = []
    for index in range(len(flux)):
        delta = np.zeros_like(flux)
        delta[index] = error[index] * 1.e-4
        magnitudes = []
        for sign in (-1., 1.):
            trial = {key: value for key, value in spectrum.items() if key != 'flux_covariance_lambda'}
            trial['flux_lambda'] = flux + sign * delta
            value = add_rubin_host_magnitudes(example_planets(), {'Test': trial}, bands,
                                              throughput_reference='synthetic filter')
            magnitudes.append(value.loc[0, 'host_rubin_g_ab_mag'])
        sensitivities.append((magnitudes[1] - magnitudes[0]) / (2.e-4))
    expected = np.sqrt(np.asarray(sensitivities) @ correlation @ np.asarray(sensitivities))
    assert result.loc[0, 'host_rubin_g_ab_mag_error'] == pytest.approx(expected, rel=1.e-7)
    assert pd.isna(result.loc[3, 'host_rubin_g_ab_mag_error'])
    np.testing.assert_array_equal(covariance, original)


def test_rubin_host_magnitude_covariance_diagonal_matches_independent_errors():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectrum = {'wavelength_angstrom': [4000., 5000., 6000.],
                'flux_lambda': [1.e-15, 2.e-15, 1.e-15], 'source_reference': 'synthetic'}
    error = np.array([1.e-16, 2.e-16, 1.e-16])
    bands = {'g': ([4000., 4500., 5000., 5500., 6000.], [0., 1., 1., 1., 0.])}
    independent = add_rubin_host_magnitudes(example_planets(),
        {'Test': {**spectrum, 'flux_error_lambda': error}}, bands, throughput_reference='filters')
    covariance = add_rubin_host_magnitudes(example_planets(),
        {'Test': {**spectrum, 'flux_covariance_lambda': np.diag(error**2)}},
        bands, throughput_reference='filters')
    np.testing.assert_array_equal(independent['host_rubin_g_ab_mag'], covariance['host_rubin_g_ab_mag'])
    np.testing.assert_allclose(independent['host_rubin_g_ab_mag_error'],
                               covariance['host_rubin_g_ab_mag_error'], rtol=1.e-14, equal_nan=True)


@pytest.mark.parametrize('covariance', [np.zeros((3, 3)), np.ones((3, 3)) * 1.e-32])
def test_rubin_host_magnitude_covariance_accepts_singular_matrices(covariance):
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectrum = {'wavelength_angstrom': [4000., 5000., 6000.], 'flux_lambda': [1.e-15] * 3,
                'flux_covariance_lambda': covariance, 'source_reference': 'synthetic'}
    result = add_rubin_host_magnitudes(example_planets(), {'Test': spectrum},
        {'g': ([4000., 5000., 6000.], [0., 1., 0.])}, throughput_reference='filters')
    assert np.isfinite(result.loc[0, 'host_rubin_g_ab_mag_error'])
    assert result.loc[0, 'host_rubin_g_ab_mag_error'] == pytest.approx(
        0. if not covariance.any() else 2.5 / np.log(10.) * 0.1)


@pytest.mark.parametrize('covariance', [
    np.eye(2), np.array([[1., 2., 0.], [0., 1., 0.], [0., 0., 1.]]),
    np.array([[1., 2., 0.], [2., 1., 0.], [0., 0., 1.]]),
    np.array([[1., 1. + 1.e-13, 0.], [1. + 1.e-13, 1., 0.], [0., 0., 1.]]),
    np.diag([1., -1.e-14, 1.]), np.diag([1., np.nan, 1.]),
    np.eye(3, dtype=complex), np.ma.array(np.eye(3), mask=np.eye(3, dtype=bool)),
    [['bad'] * 3] * 3,
])
def test_rubin_host_magnitude_rejects_invalid_spectral_covariance(covariance):
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectrum = {'wavelength_angstrom': [4000., 5000., 6000.], 'flux_lambda': [1.e-15] * 3,
                'flux_covariance_lambda': covariance, 'source_reference': 'synthetic'}
    with pytest.raises(ValueError, match='covariance'):
        add_rubin_host_magnitudes(example_planets(), {'Test': spectrum},
            {'g': ([4000., 5000., 6000.], [0., 1., 0.])}, throughput_reference='filters')


def test_rubin_host_magnitude_rejects_ambiguous_uncertainty_inputs():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectrum = {'wavelength_angstrom': [4000., 5000., 6000.], 'flux_lambda': [1.e-15] * 3,
                'flux_error_lambda': [1.e-16] * 3, 'flux_covariance_lambda': np.eye(3) * 1.e-32,
                'source_reference': 'synthetic'}
    with pytest.raises(ValueError, match='either'):
        add_rubin_host_magnitudes(example_planets(), {'Test': spectrum},
            {'g': ([4000., 5000., 6000.], [0., 1., 0.])}, throughput_reference='filters')


def test_rubin_host_magnitude_errors_preserve_missing_and_uncovered_bands():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    planets = example_planets()
    original = planets.copy(deep=True)
    spectra = {
        'Test': {'wavelength_angstrom': [4000., 5000., 6000.], 'flux_lambda': [1.e-15] * 3,
                 'flux_error_lambda': [0., 0., 0.], 'source_reference': 'synthetic'},
        'Other': {'wavelength_angstrom': [4000., 5000., 6000.], 'flux_lambda': [1.e-15] * 3,
                  'source_reference': 'synthetic'},
    }
    bands = {'g': ([4000., 5000., 6000.], [0., 1., 0.]),
             'r': ([5500., 6000., 7000.], [0., 1., 0.])}
    result = add_rubin_host_magnitudes(planets, spectra, bands, throughput_reference='synthetic')
    np.testing.assert_array_equal(result.loc[:2, 'host_rubin_g_ab_mag_error'], [0., 0., 0.])
    assert pd.isna(result.loc[3, 'host_rubin_g_ab_mag_error'])
    assert result['host_rubin_r_ab_mag_error'].isna().all()
    pd.testing.assert_frame_equal(planets, original)


@pytest.mark.parametrize('error', [[1.e-16, -1.e-16, 1.e-16], [1.e-16, np.nan, 1.e-16],
                                   [1.e-16, 1.e-16], [1.e-16, 1.e-16 + 0j, 1.e-16],
                                   np.ma.array([1.e-16] * 3, mask=[False, True, False])])
def test_rubin_host_magnitudes_reject_invalid_spectral_errors(error):
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectrum = {'wavelength_angstrom': [4000., 5000., 6000.], 'flux_lambda': [1.e-15] * 3,
                'flux_error_lambda': error, 'source_reference': 'synthetic'}
    with pytest.raises(ValueError, match='uncertainty'):
        add_rubin_host_magnitudes(example_planets(), {'Test': spectrum},
                                  {'g': ([4000., 5000., 6000.], [0., 1., 0.])},
                                  throughput_reference='synthetic')


def test_rubin_host_magnitudes_do_not_replace_existing_error_columns():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    planets = example_planets().assign(host_rubin_g_ab_mag_error=0.1)
    spectrum = {'wavelength_angstrom': [4000., 5000., 6000.], 'flux_lambda': [1.e-15] * 3,
                'flux_error_lambda': [1.e-16] * 3, 'source_reference': 'synthetic'}
    with pytest.raises(ValueError, match='already contains'):
        add_rubin_host_magnitudes(planets, {'Test': spectrum},
                                  {'g': ([4000., 5000., 6000.], [0., 1., 0.])},
                                  throughput_reference='synthetic')


def test_rubin_host_magnitudes_reject_unrepresentable_uncertainty():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectrum = {'wavelength_angstrom': [4000., 5000., 6000.], 'flux_lambda': [1.e-15] * 3,
                'flux_error_lambda': [1.e308] * 3, 'source_reference': 'synthetic'}
    with np.errstate(all='raise'), pytest.raises(ValueError, match='uncertainty'):
        add_rubin_host_magnitudes(example_planets(), {'Test': spectrum},
                                  {'g': ([4000., 5000., 6000.], [0., 1., 0.])},
                                  throughput_reference='synthetic')


def test_rubin_host_magnitudes_ignore_zero_response_padding():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectra = {'Test': {'wavelength_angstrom': [4000., 5000., 6000.],
                        'flux_lambda': [1e-15, 1e-15, 1e-15], 'source_reference': 'example'}}
    passbands = {'g': ([3000., 4000., 5000., 6000., 7000.], [0., 0., 1., 0., 0.])}
    result = add_rubin_host_magnitudes(example_planets(), spectra, passbands, throughput_reference='filters')
    assert np.isfinite(result.loc[0, 'host_rubin_g_ab_mag'])


def test_rubin_host_magnitudes_scale_flux_and_refuse_column_replacement():
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectra = {
        'Test': {'wavelength_angstrom': [4000., 5000., 6000.],
                 'flux_lambda': [1e-15, 2e-15, 1e-15], 'source_reference': 'example'},
        'Other': {'wavelength_angstrom': [4000., 5000., 6000.],
                  'flux_lambda': [1e-14, 2e-14, 1e-14], 'source_reference': 'example'},
    }
    passbands = {'g': ([4000., 5000., 6000.], [0., 1., 0.])}
    result = add_rubin_host_magnitudes(example_planets(), spectra, passbands, throughput_reference='filters')
    assert result.loc[3, 'host_rubin_g_ab_mag'] == pytest.approx(result.loc[0, 'host_rubin_g_ab_mag'] - 2.5)
    with pytest.raises(ValueError, match='already contains'):
        add_rubin_host_magnitudes(result, spectra, passbands, throughput_reference='filters')


@pytest.mark.parametrize('bad_flux', [[1e-15, np.nan, 1e-15],
                                       np.ma.array([1e-15, 1e-15, 1e-15], mask=[0, 1, 0]),
                                       [1e-15, 1e-15 + 0j, 1e-15], [0., 0., 0.]])
def test_rubin_host_magnitudes_reject_bad_flux(bad_flux):
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    spectra = {'Test': {'wavelength_angstrom': [4000., 5000., 6000.],
                        'flux_lambda': bad_flux, 'source_reference': 'example'}}
    with pytest.raises(ValueError):
        add_rubin_host_magnitudes(example_planets(), spectra,
                                  {'g': ([4000., 5000., 6000.], [0., 1., 0.])},
                                  throughput_reference='filters')


@pytest.mark.parametrize('response', [[0., -1., 0.], [0., 0., 0.], [0., np.nan, 0.]])
def test_rubin_host_magnitudes_reject_invalid_passbands(response):
    from pergamon.exoplanet_catalog import add_rubin_host_magnitudes

    with pytest.raises(ValueError):
        add_rubin_host_magnitudes(example_planets(), {},
                                  {'g': ([4000., 5000., 6000.], response)},
                                  throughput_reference='filters')


def test_archive_query_uses_default_solutions_and_limits(monkeypatch):
    captured = []
    monkeypatch.setattr(pd, "read_csv", lambda url, **kwargs: captured.append(url) or pd.DataFrame())
    load_confirmed_exoplanets(limit=2)
    query = parse_qs(urlparse(captured[0]).query)["query"][0]
    assert "top 2" in query and "from ps where default_flag=1" in query
    assert "pl_masse" in query and "pl_bmassprov" in query
    assert "st_radlim" in query and "st_rotplim" in query
    with pytest.raises(ValueError, match="positive integer"):
        load_confirmed_exoplanets(limit=0)


def test_archive_reader_preserves_large_gaia_identifiers_with_missing_rows(monkeypatch):
    from io import StringIO

    identifier = '5853498713190525696'
    original_read_csv = pd.read_csv

    def read_csv(url, **kwargs):
        assert kwargs['dtype'] == {'gaia_dr3_id': 'string'}
        return original_read_csv(StringIO(f'pl_name,gaia_dr3_id\nTest b,{identifier}\nOther b,\n'), **kwargs)

    monkeypatch.setattr(pd, 'read_csv', read_csv)
    result = load_confirmed_exoplanets()
    assert result['gaia_dr3_id'].iloc[0] == identifier
    assert pd.isna(result['gaia_dr3_id'].iloc[1])


def test_orbital_features_require_true_mass_and_preserve_missing_values():
    from astropy import units as u
    from astropy.constants import G

    catalog = enrich_exoplanets(example_planets())
    first = catalog.set_index("pl_name").loc["Test c"]
    assert abs(first["galactic_longitude_deg"]) < 1.0  # [deg]
    assert first["hill_radius_au"] > 0
    escape_speed_squared = 2 * G * first['pl_masse'] * u.M_earth / (first['pl_rade'] * u.R_earth)
    orbital_speed_squared = G * first['st_mass'] * u.M_sun / (first['kepler_semimajor_axis_au'] * u.au)
    assert first["safronov_number"] == pytest.approx((escape_speed_squared / (2 * orbital_speed_squared)).decompose().value)
    assert first["eccentricity_amd_lower_bound_kg_m2_s"] > 0
    assert np.isnan(catalog.set_index("pl_name").loc["Test d", "hill_radius_au"])
    assert np.isnan(catalog.set_index("pl_name").loc["Other b", "galactic_latitude_deg"])
    assert bool(catalog.set_index("pl_name").loc["Test c", "has_inner_companion"])
    assert bool(catalog.set_index("pl_name").loc["Test c", "has_outer_companion"])
    assert not bool(catalog.set_index("pl_name").loc["Test b", "has_inner_companion"])


def test_catalog_coordinates_reuse_finite_pair_mask(monkeypatch):
    from unittest.mock import Mock
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    import pergamon.exoplanet_catalog as catalog
    from tdpy.statistics import finite_pair_mask

    planets = pd.concat([example_planets().iloc[[0]]] * 8, ignore_index=True)
    planets['pl_name'] = [f'Test {index} b' for index in range(len(planets))]
    planets['hostname'] = [f'Test {index}' for index in range(len(planets))]
    planets['ra'] = [0., 360., 12., 13., 'missing', np.inf, 3., 4.]
    planets['dec'] = [-90., 90., 90.00001, -90.00001, 0., 0., np.nan, np.inf]
    original = planets.copy(deep=True)
    monkeypatch.setattr(catalog, 'finite_pair_mask',
                        lambda first, second: np.isfinite(first) & np.isfinite(second))
    expected = catalog.enrich_exoplanets(planets)
    shared = Mock(wraps=finite_pair_mask)
    monkeypatch.setattr(catalog, 'finite_pair_mask', shared)
    actual = catalog.enrich_exoplanets(planets)

    pd.testing.assert_frame_equal(actual, expected)
    pd.testing.assert_frame_equal(planets, original)
    shared.assert_called_once()
    np.testing.assert_equal(shared.call_args.args[0], [0., 360., 12., 13., np.nan, np.inf, 3., 4.])
    np.testing.assert_equal(shared.call_args.args[1], planets['dec'].to_numpy())
    coordinates = SkyCoord(ra=[0., 360.] * u.deg, dec=[-90., 90.] * u.deg).galactic
    np.testing.assert_array_equal(actual['galactic_longitude_deg'].iloc[:2], coordinates.l.deg)
    np.testing.assert_array_equal(actual['galactic_latitude_deg'].iloc[:2], coordinates.b.deg)
    assert actual[['galactic_longitude_deg', 'galactic_latitude_deg']].iloc[2:].isna().all().all()


def test_catalog_kepler_kernel_preserves_valid_rows_and_original_values(monkeypatch):
    from astropy import units as u
    from astropy.constants import G
    from unittest.mock import Mock
    import pergamon.exoplanet_catalog as catalog
    from tdpy.exoplanet import retr_radihill
    from tdpy.exoplanet import semimajor_axis_from_gravitational_parameter

    assert catalog._semimajor_axis_kernel is semimajor_axis_from_gravitational_parameter
    assert catalog._hill_radius_kernel is retr_radihill
    shared = Mock(wraps=catalog._semimajor_axis_kernel)
    hill = Mock(wraps=catalog._hill_radius_kernel)
    monkeypatch.setattr(catalog, '_semimajor_axis_kernel', shared)
    monkeypatch.setattr(catalog, '_hill_radius_kernel', hill)
    planets = example_planets()
    original = planets.copy(deep=True)
    result = catalog.enrich_exoplanets(planets)
    selected = planets['pl_masse'].notna()
    period = planets.loc[selected, 'pl_orbper'].to_numpy() * u.day
    planet_mass = planets.loc[selected, 'pl_masse'].to_numpy() * u.M_earth
    stellar_mass = planets.loc[selected, 'st_mass'].to_numpy() * u.M_sun
    expected = (G * (stellar_mass + planet_mass) * period**2 / (4 * np.pi**2))**(1 / 3)
    np.testing.assert_array_equal(result.loc[selected, 'kepler_semimajor_axis_au'], expected.to_value(u.au))
    expected_hill = expected * (planet_mass / (3 * stellar_mass))**(1 / 3)
    np.testing.assert_array_equal(result.loc[selected, 'hill_radius_au'], expected_hill.to_value(u.au))
    assert result.loc[~selected, 'kepler_semimajor_axis_au'].isna().all()
    assert result.loc[~selected, 'hill_radius_au'].isna().all()
    shared.assert_called_once()
    hill.assert_called_once()
    pd.testing.assert_frame_equal(planets, original)


def test_catalog_kepler_kernel_uses_tdpy():
    import subprocess

    code = '''
import numpy as np
import tdpy.exoplanet
assert callable(tdpy.exoplanet.semimajor_axis_from_gravitational_parameter)
from pergamon.exoplanet_catalog import _semimajor_axis_kernel
parameter, period = 1e15, 100.
assert _semimajor_axis_kernel(parameter, period) == (parameter * period**2 / (4 * np.pi**2))**(1 / 3)
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_reported_mass_limit_cannot_generate_derived_hill_radii():
    planets = example_planets().iloc[:2].copy()
    planets["pl_masselim"] = [1, 0]
    assert np.isnan(enrich_exoplanets(planets).loc[planets.index[0], "hill_radius_au"])
    assert np.isnan(build_planet_pair_catalog(planets).loc[0, "mutual_hill_separation"])


def test_eccentricity_bound_is_not_a_measured_angular_momentum_deficit():
    planets = example_planets().iloc[:1].copy()
    planets["pl_orbeccenlim"] = [1]
    enriched = enrich_exoplanets(planets)
    assert np.isnan(enriched["eccentricity_amd_lower_bound_kg_m2_s"].iloc[0])
    oriented = add_measured_orbit_orientation(enriched, pd.DataFrame({
        "pl_name": ["Test c"], "inclination_invariable_plane_deg": [0.0],
        "source_reference": ["orbital fit"],
    }))
    assert np.isnan(oriented["angular_momentum_deficit_kg_m2_s"].iloc[0])


def test_orbit_orientation_reuses_finite_mask_with_original_bounds(monkeypatch):
    from unittest.mock import Mock
    from astropy import units as units
    from astropy.constants import G
    import pergamon.exoplanet_catalog as catalog
    from tdpy.statistics import finite_values_mask

    names = [f'planet {index}' for index in range(16)]
    inclinations = np.array([0., 180., -1., 181., 'invalid', np.inf, 30., 30.,
                             30., 30., 30., 30., 30., 30., 30., 30.], dtype=object)
    inclination_values = pd.to_numeric(pd.Series(inclinations), errors='coerce').to_numpy(dtype=float)
    eccentricities = np.array([0., .9, .1, .1, .1, .1, -0.1, 1., np.nan, .1, .1, .1, .1, .1, .1, .1])
    semimajor = np.array([1., 1., 1., 1., 1., 1., 1., 1., 1., 0., -1., np.nan, 1., 1., 1., 1.])
    mass = np.array([1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 0., np.nan, 1., 1.])
    stellar_mass = np.array([1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., -1., np.inf])
    planets = pd.DataFrame({'pl_name': names, 'pl_orbeccen': eccentricities,
                            'kepler_semimajor_axis_au': semimajor, 'pl_masse': mass, 'st_mass': stellar_mass})
    measurements = pd.DataFrame({'pl_name': names, 'inclination_invariable_plane_deg': inclinations,
                                 'source_reference': ['test'] * len(names)})
    original_planets, original_measurements = planets.copy(deep=True), measurements.copy(deep=True)
    expected_mask = (np.isfinite(inclination_values) & (inclination_values >= 0) & (inclination_values <= 180)
                     & np.isfinite(eccentricities) & (eccentricities >= 0) & (eccentricities < 1)
                     & np.isfinite(semimajor) & (semimajor > 0)
                     & np.isfinite(mass) & (mass > 0) & np.isfinite(stellar_mass) & (stellar_mass > 0))
    shared = Mock(wraps=finite_values_mask)
    monkeypatch.setattr(catalog, 'finite_values_mask', shared)
    result = catalog.add_measured_orbit_orientation(planets, measurements)
    actual = result['angular_momentum_deficit_kg_m2_s'].to_numpy()
    np.testing.assert_array_equal(np.isfinite(actual), expected_mask)
    angular_momentum = mass[expected_mask] * units.M_earth * np.sqrt(
        G * stellar_mass[expected_mask] * units.M_sun * semimajor[expected_mask] * units.au)
    expected = (angular_momentum * catalog._angular_momentum_deficit_fraction(
        eccentricities[expected_mask], inclination_values[expected_mask])).to_value(units.kg * units.m**2 / units.s)
    np.testing.assert_array_equal(actual[expected_mask], expected)
    shared.assert_called_once()
    for argument, reference in zip(shared.call_args.args,
                                   (inclination_values, eccentricities, semimajor, mass,
                                    np.where(np.isfinite(stellar_mass), stellar_mass, np.nan)), strict=True):
        np.testing.assert_equal(argument, reference)
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(measurements, original_measurements)


@pytest.mark.parametrize('eccentricity, inclination', [(1e-10, 0.0), (0.0, 1e-8), (1e-10, 1e-8)])
def test_tiny_orbital_deficits_remain_positive(eccentricity, inclination):
    from astropy import constants, units

    planets = example_planets().iloc[:1].copy()
    planets['pl_orbeccen'] = eccentricity
    enriched = enrich_exoplanets(planets)
    oriented = add_measured_orbit_orientation(enriched, pd.DataFrame({
        'pl_name': ['Test c'], 'inclination_invariable_plane_deg': [inclination],
        'source_reference': ['synthetic invariant-plane fit'],
    }))
    semimajor_axis = enriched['kepler_semimajor_axis_au'].iloc[0] * units.au
    momentum = (2 * units.M_earth * np.sqrt(constants.G * units.M_sun * semimajor_axis)).to_value(
        units.kg * units.m**2 / units.s)
    small_angle_fraction = (eccentricity**2 + np.deg2rad(inclination)**2) / 2
    actual = oriented['angular_momentum_deficit_kg_m2_s'].iloc[0]
    assert actual > 0
    assert actual == pytest.approx(momentum * small_angle_fraction, rel=1e-12)
    assert enriched['eccentricity_amd_lower_bound_kg_m2_s'].iloc[0] == pytest.approx(
        momentum * eccentricity**2 / 2, rel=1e-12, abs=0)


@pytest.mark.parametrize('eccentricity, inclination', [(0.0, 0.0), (0.1, 20.0), (0.8, 90.0), (0.9, 180.0)])
def test_orbital_deficit_fraction_preserves_ordinary_formula(eccentricity, inclination):
    from pergamon.exoplanet_catalog import _angular_momentum_deficit_fraction

    actual = _angular_momentum_deficit_fraction(np.array([eccentricity]), inclination)[0]
    expected = 1 - np.sqrt(1 - eccentricity**2) * np.cos(np.deg2rad(inclination))
    assert actual == pytest.approx(expected, rel=1e-13, abs=1e-15)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_orbital_deficit_fraction_reuses_elliptical_axis_ratio(dtype, monkeypatch):
    from unittest.mock import Mock
    import pergamon.exoplanet_catalog as catalog
    from tdpy.dynamics import elliptical_axis_ratio

    eccentricity = np.array([0., .1, .9, 1.], dtype=dtype)
    inclination = np.array([0., 20., 90., 180.], dtype=dtype)
    original = eccentricity.copy()
    root = np.sqrt(1 - eccentricity**2)
    expected = eccentricity**2 / (1 + root) + 2 * root * np.sin(np.deg2rad(inclination) / 2)**2
    assert catalog.elliptical_axis_ratio is elliptical_axis_ratio
    shared = Mock(wraps=elliptical_axis_ratio)
    monkeypatch.setattr(catalog, 'elliptical_axis_ratio', shared)
    actual = catalog._angular_momentum_deficit_fraction(eccentricity, inclination)
    np.testing.assert_array_equal(actual, expected)
    assert actual.dtype == expected.dtype
    np.testing.assert_array_equal(eccentricity, original)
    shared.assert_called_once_with(eccentricity)


def test_partial_system_does_not_assert_absent_companions():
    catalog = enrich_exoplanets(example_planets().iloc[:2])
    assert pd.isna(catalog.set_index("pl_name").loc["Test b", "has_inner_companion"])
    assert bool(catalog.set_index("pl_name").loc["Test b", "has_outer_companion"])
    assert not bool(build_system_catalog(catalog).loc[0, "system_complete"])


@pytest.mark.parametrize('invalid_period', [np.inf, -np.inf, np.nan])
def test_unknown_periods_do_not_create_companion_order_or_complete_neighbors(invalid_period):
    planets = example_planets().iloc[:3].copy()
    planets.loc[planets['pl_name'] == 'Test d', 'pl_orbper'] = invalid_period
    before = planets.copy(deep=True)

    enriched = enrich_exoplanets(planets).set_index('pl_name')
    pairs = build_planet_pair_catalog(planets)

    assert pd.isna(enriched.loc['Test b', 'has_inner_companion'])
    assert bool(enriched.loc['Test b', 'has_outer_companion'])
    assert bool(enriched.loc['Test c', 'has_inner_companion'])
    assert pd.isna(enriched.loc['Test c', 'has_outer_companion'])
    assert pd.isna(enriched.loc['Test d', 'has_inner_companion'])
    assert pd.isna(enriched.loc['Test d', 'has_outer_companion'])
    assert len(pairs) == 3
    assert pairs['are_neighbors'].isna().all()
    assert build_planet_pair_catalog(planets, neighbors_only=True).empty
    unknown_pairs = pairs[(pairs['planet_a'] == 'Test d') | (pairs['planet_b'] == 'Test d')]
    assert len(unknown_pairs) == 2
    assert unknown_pairs[['inner_planet', 'outer_planet', 'period_ratio', 'mutual_hill_separation']].isna().all().all()
    finite_pair = pairs[(pairs['inner_planet'] == 'Test b') & (pairs['outer_planet'] == 'Test c')].iloc[0]
    assert finite_pair['period_ratio'] == 2.0
    assert finite_pair['mutual_hill_separation'] > 0.0
    pd.testing.assert_frame_equal(planets, before)
    pd.testing.assert_series_equal(enriched['pl_orbper'].reset_index(drop=True), before['pl_orbper'].reset_index(drop=True))


def test_pairs_preserve_all_members_and_measure_only_supported_hill_separations():
    from astropy import units as u
    from astropy.constants import G
    from ephesos.models import mutual_hill_separations

    catalog = example_planets()
    original = catalog.copy(deep=True)
    systems = build_system_catalog(catalog)
    assert systems.set_index("hostname").loc["Test", "downloaded_planet_count"] == 3
    pairs = build_planet_pair_catalog(catalog)
    test_pairs = pairs[pairs["hostname"] == "Test"]
    assert len(test_pairs) == 3
    assert len(build_planet_pair_catalog(catalog, neighbors_only=True)) == 2
    assert test_pairs.set_index(["inner_planet", "outer_planet"]).loc[("Test b", "Test c"),
                                                                      "mutual_hill_separation"] > 0
    pair_bc = test_pairs.set_index(["inner_planet", "outer_planet"]).loc[("Test b", "Test c")]
    axes = (G * u.M_sun * (np.array([1., 2.]) * u.day)**2 / (4 * np.pi**2))**(1 / 3)
    expected_radius = (np.mean(axes) * ((3 * u.M_earth) / (3 * u.M_sun))**(1 / 3)).to_value(u.au)
    assert pair_bc['mutual_hill_radius_au'] == pytest.approx(expected_radius, rel=1e-14)
    assert pair_bc['mutual_hill_separation'] == mutual_hill_separations(np.array([1., 2.]), np.array([1., 2.]), 1.)[0]
    assert np.isnan(test_pairs.set_index(["inner_planet", "outer_planet"]).loc[("Test c", "Test d"),
                                                                               "mutual_hill_separation"])
    assert np.isnan(test_pairs.set_index(["inner_planet", "outer_planet"]).loc[("Test c", "Test d"),
                                                                               "mutual_hill_radius_au"])
    unordered = catalog.iloc[:2].copy()
    unordered.loc[unordered.index[0], "pl_orbper"] = np.nan
    pair = build_planet_pair_catalog(unordered).iloc[0]
    assert pd.isna(pair["inner_planet"]) and pd.isna(pair["outer_planet"])
    assert {pair["planet_a"], pair["planet_b"]} == {"Test b", "Test c"}
    assert np.isnan(pair['mutual_hill_radius_au'])
    pd.testing.assert_frame_equal(catalog, original)


@pytest.mark.parametrize('stellar_masses', [(1., 2.), (2., 1.)])
def test_pair_conflicting_host_masses_do_not_produce_hill_quantities(stellar_masses, monkeypatch):
    import pergamon.exoplanet_catalog as catalog_module

    planets = example_planets().iloc[:2].copy()
    planets['st_mass'] = stellar_masses
    original = planets.copy(deep=True)
    monkeypatch.setattr(catalog_module, 'mutual_hill_separations',
                        lambda *args: pytest.fail('A conflicting host mass was used'))
    monkeypatch.setattr(catalog_module, '_hill_radius_kernel',
                        lambda *args: pytest.fail('A conflicting host mass was used'))
    pair = catalog_module.build_planet_pair_catalog(planets).iloc[0]
    assert pd.isna(pair['host_mass_used_solar'])
    assert pd.isna(pair['mutual_hill_radius_au'])
    assert pd.isna(pair['mutual_hill_separation'])
    assert pair['period_ratio'] == 2.
    pd.testing.assert_frame_equal(planets, original)


@pytest.mark.parametrize('storage', ['float64', 'Float64'])
@pytest.mark.parametrize(('stellar_masses', 'limits'), [
    ((1., 1.), (0, 0)), ((1., np.nan), (0, 0)), ((np.nan, 1.), (0, 0)),
    ((1., 2.), (0, 1)), ((2., 1.), (1, 0)),
])
def test_pair_consistent_or_single_measured_host_mass_is_preserved(stellar_masses, limits, storage):
    planets = example_planets().iloc[:2].copy()
    planets['st_mass'] = pd.Series(stellar_masses, index=planets.index, dtype=storage)
    planets['st_masslim'] = limits
    original = planets.copy(deep=True)
    pair = build_planet_pair_catalog(planets).iloc[0]
    assert pair['host_mass_used_solar'] == 1.
    assert pair['mutual_hill_radius_au'] > 0.
    assert pair['mutual_hill_separation'] > 0.
    pd.testing.assert_frame_equal(planets, original)


@pytest.mark.parametrize('masses', [(2., 1.), (2., pd.NA)])
def test_pair_nullable_planet_masses_keep_missing_values(masses):
    planets = example_planets().iloc[:2].copy()
    planets['pl_masse'] = pd.Series(masses, index=planets.index, dtype='Float64')
    original = planets.copy(deep=True)
    pair = build_planet_pair_catalog(planets).iloc[0]
    assert pd.isna(pair['mutual_hill_radius_au']) == pd.isna(masses[1])
    assert pd.isna(pair['mutual_hill_separation']) == pd.isna(masses[1])
    pd.testing.assert_frame_equal(planets, original)


@pytest.mark.parametrize('reference', ['', ' ', '\t\n'])
@pytest.mark.parametrize('measurement_kind', ['host', 'orientation'])
def test_measured_features_reject_blank_provenance(reference, measurement_kind):
    planets = enrich_exoplanets(example_planets())
    if measurement_kind == 'host':
        measurements = pd.DataFrame({
            'hostname': ['Test'], 'source_reference': [reference],
            'host_convective_turnover_days': [10.0],  # [day]
        })
        attach = add_measured_host_features
    else:
        measurements = pd.DataFrame({
            'pl_name': ['Test c'], 'source_reference': [reference],
            'inclination_invariable_plane_deg': [0.0],  # [deg]
        })
        attach = add_measured_orbit_orientation
    original_planets = planets.copy(deep=True)
    original_measurements = measurements.copy(deep=True)
    with pytest.raises(ValueError, match='source reference|provenance'):
        attach(planets, measurements)
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(measurements, original_measurements)


def test_xuv_flux_uses_shared_inverse_square_with_existing_selection(monkeypatch):
    from unittest.mock import Mock
    from astropy import units as u
    import pergamon.exoplanet_catalog as catalog
    from tdpy.astro import isotropic_flux_from_luminosity
    from tdpy.statistics import finite_pair_mask

    planets = pd.DataFrame({'hostname': ['positive', 'zero', 'negative', 'bad_axis', 'nonfinite', 'missing',
                                         'nan_axis', 'inf_axis', 'negative_axis'],
                            'kepler_semimajor_axis_au': [1., .1, .3, 0., .2, .5, np.nan, np.inf, -1.]})
    hosts = pd.DataFrame({'hostname': ['positive', 'zero', 'negative', 'bad_axis', 'nonfinite',
                                       'nan_axis', 'inf_axis', 'negative_axis'],
                          'source_reference': ['measured'] * 8,
                          'host_xuv_luminosity_erg_s': [1e28, 0., -1., 1e28, np.inf, 1e28, 1e28, 1e28]})
    original_planets, original_hosts = planets.copy(deep=True), hosts.copy(deep=True)
    assert catalog.isotropic_flux_from_luminosity is isotropic_flux_from_luminosity
    shared = Mock(wraps=isotropic_flux_from_luminosity)
    monkeypatch.setattr(catalog, 'isotropic_flux_from_luminosity', shared)
    assert catalog.finite_pair_mask is finite_pair_mask
    pair = Mock(wraps=finite_pair_mask)
    monkeypatch.setattr(catalog, 'finite_pair_mask', pair)
    result = add_measured_host_features(planets, hosts)
    expected = (np.array([1e28, 0.]) * u.erg / u.s / (4 * np.pi * (np.array([1., .1]) * u.au)**2))
    np.testing.assert_array_equal(result['xuv_flux_erg_s_cm2'][:2], expected.to_value(u.erg / (u.s * u.cm**2)))
    assert result['xuv_flux_erg_s_cm2'][2:].isna().all()
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(hosts, original_hosts)
    shared.assert_called_once()
    pair.assert_called_once()
    np.testing.assert_array_equal(pair.call_args.args[0], [1e28, 0., -1., 1e28, np.inf, np.nan, 1e28, 1e28, 1e28])
    np.testing.assert_array_equal(pair.call_args.args[1], planets['kepler_semimajor_axis_au'])


def test_measured_features_require_provenance_and_valid_inputs():
    planets = enrich_exoplanets(example_planets())
    hosts = pd.DataFrame({"hostname": ["Test"], "source_reference": [" measured source "],
                          "host_xuv_luminosity_erg_s": [1e28],
                          "host_convective_turnover_days": [10.0],
                          "host_alfven_radius_stellar_radii": [10.0],
                          "host_flare_rate_per_day": [0.2]})
    joined = add_measured_host_features(planets, hosts)
    first = joined.set_index("pl_name").loc["Test c"]
    assert first["host_rossby_number"] == 2.0
    assert first["xuv_flux_erg_s_cm2"] > 0
    assert first["host_alfven_radius_au"] > 0
    assert first["host_flare_rate_per_day"] == 0.2
    assert first["host_source_reference"] == " measured source "
    oriented = add_measured_orbit_orientation(joined, pd.DataFrame({
        "pl_name": ["Test c"], "inclination_invariable_plane_deg": [0.0],
        "source_reference": [" orbital fit "],
    }))
    first = oriented.set_index("pl_name").loc["Test c"]
    assert first["orientation_source_reference"] == " orbital fit "
    assert first["angular_momentum_deficit_kg_m2_s"] == pytest.approx(
        first["eccentricity_amd_lower_bound_kg_m2_s"]
    )
    assert pd.isna(oriented.set_index("pl_name").loc["Test b", "angular_momentum_deficit_kg_m2_s"])
    with pytest.raises(ValueError, match="unique"):
        add_measured_host_features(planets, pd.concat([hosts, hosts], ignore_index=True))


@pytest.mark.parametrize('existing_column', [
    'host_source_reference', 'host_xuv_luminosity_erg_s', 'xuv_flux_erg_s_cm2',
    'host_convective_turnover_days', 'host_rossby_number',
    'host_alfven_radius_stellar_radii', 'host_alfven_radius_au', 'host_flare_rate_per_day',
])
def test_measured_host_features_reject_existing_columns(existing_column):
    planets = enrich_exoplanets(example_planets())
    planets[existing_column] = 'preserve existing value'
    hosts = pd.DataFrame({
        'hostname': ['Test'], 'source_reference': ['source'],
        'host_xuv_luminosity_erg_s': [1e28], 'host_convective_turnover_days': [10.],
        'host_alfven_radius_stellar_radii': [10.], 'host_flare_rate_per_day': [.2],
    })
    original_planets, original_hosts = planets.copy(deep=True), hosts.copy(deep=True)
    with pytest.raises(ValueError, match='already exist'):
        add_measured_host_features(planets, hosts)
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(hosts, original_hosts)


def test_measured_host_features_preserve_unrelated_existing_columns():
    planets = enrich_exoplanets(example_planets())
    planets['host_rossby_number'] = 7.
    planets['host_alfven_radius_au'] = .02
    hosts = pd.DataFrame({'hostname': ['Test'], 'source_reference': ['source'],
                          'host_xuv_luminosity_erg_s': [1e28]})
    original_planets, original_hosts = planets.copy(deep=True), hosts.copy(deep=True)
    joined = add_measured_host_features(planets, hosts)
    np.testing.assert_array_equal(joined['host_rossby_number'], planets['host_rossby_number'])
    np.testing.assert_array_equal(joined['host_alfven_radius_au'], planets['host_alfven_radius_au'])
    assert joined['xuv_flux_erg_s_cm2'].notna().any()
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(hosts, original_hosts)


def test_wright2018_rossby_uses_only_sourced_main_sequence_hosts_and_valid_measurements():
    import pergamon.exoplanet_catalog as catalog

    planets = pd.DataFrame({
        'hostname': ['sun', 'red', 'lower', 'upper', 'unknown', 'mass_limit', 'rotation_limit'],
        'st_mass': [1., .2, .08, 1.36, 1., 1., 1.],
        'st_masslim': [0, 0, 0, 0, 0, 1, 0],
        'st_rotp': [20., 40., 20., 20., 20., 20., 20.],
        'st_rotplim': [0, 0, 0, 0, 0, 0, -1],
        'host_rossby_number': [7.] * 7,
    })
    hosts = pd.DataFrame({'hostname': ['sun', 'red', 'lower', 'upper', 'mass_limit', 'rotation_limit'],
                          'source_reference': ['stellar classification'] * 6})
    original_planets, original_hosts = planets.copy(deep=True), hosts.copy(deep=True)
    result = catalog.add_wright2018_rossby(planets, hosts)
    expected_turnover = 10 ** (2.33 - 1.50 * np.array([1., .2]) + .31 * np.array([1., .2])**2)
    np.testing.assert_allclose(result['host_turnover_wright2018_days'].iloc[:2], expected_turnover)
    np.testing.assert_allclose(result['host_rossby_wright2018'].iloc[:2], [20., 40.] / expected_turnover)
    assert result['host_turnover_wright2018_days'].iloc[2:6].isna().all()
    assert result['host_rossby_wright2018'].iloc[2:].isna().all()
    assert result['host_main_sequence_source_reference'].iloc[0] == 'stellar classification'
    assert pd.isna(result['host_main_sequence_source_reference'].iloc[4])
    np.testing.assert_array_equal(result['host_rossby_number'], np.full(7, 7.))
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(hosts, original_hosts)


def test_wright2018_rossby_is_optional_in_catalog_builder():
    planets = example_planets().assign(st_masslim=0, st_rotplim=0)
    hosts = pd.DataFrame({'hostname': ['Test'], 'source_reference': ['classification source']})
    baseline = build_exoplanet_catalogs(planets)['planets']
    enriched = build_exoplanet_catalogs(planets, main_sequence_hosts=hosts)['planets']
    assert 'host_rossby_wright2018' not in baseline
    np.testing.assert_allclose(enriched['host_rossby_wright2018'].iloc[:3], 20. / 10**1.14)
    assert pd.isna(enriched['host_rossby_wright2018'].iloc[3])
    assert enriched['host_rossby_number'].isna().all()


def test_wright2018_rossby_cli_writes_separate_estimates(monkeypatch, tmp_path):
    import pergamon.exoplanet_catalog as catalog

    hosts = tmp_path / 'hosts.csv'
    pd.DataFrame({'hostname': ['Test'], 'source_reference': ['classification source']}).to_csv(hosts, index=False)
    monkeypatch.setattr(catalog, 'load_confirmed_exoplanets',
                        lambda limit: example_planets().assign(st_masslim=0, st_rotplim=0))
    monkeypatch.setattr(catalog, 'utc_second_timestamp', lambda: '20261129_120000')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path),
                                     '--main-sequence-hosts', str(hosts)])
    catalog.main()
    result = pd.read_csv(tmp_path / 'exoplanet_planets_20261129_120000.csv').set_index('pl_name')
    assert result.loc['Test b', 'host_rossby_wright2018'] == pytest.approx(20. / 10**1.14)
    assert result.loc['Test b', 'host_main_sequence_source_reference'] == 'classification source'
    assert pd.isna(result.loc['Test b', 'host_rossby_number'])


@pytest.mark.parametrize('hosts', [
    pd.DataFrame({'hostname': ['Test'], 'source_reference': ['  ']}),
    pd.DataFrame({'hostname': ['Test', 'Test'], 'source_reference': ['a', 'b']}),
    pd.DataFrame({'hostname': ['Test'], 'source_reference': [None]}),
    pd.DataFrame({'hostname': ['Test']}),
])
def test_wright2018_rossby_rejects_unqualified_hosts(hosts):
    import pergamon.exoplanet_catalog as catalog

    planets = example_planets().assign(st_masslim=0, st_rotplim=0)
    with pytest.raises(ValueError):
        catalog.add_wright2018_rossby(planets, hosts)


def test_energy_limited_loss_timescale_uses_explicit_inputs_and_measured_catalog_values():
    from astropy import units as u
    from astropy.constants import G

    planets = add_measured_host_features(enrich_exoplanets(example_planets()), pd.DataFrame({
        'hostname': ['Test'], 'source_reference': ['measured stellar XUV luminosity'],
        'host_xuv_luminosity_erg_s': [1e28],
    }))
    parameters = pd.DataFrame({
        'pl_name': ['Test c'], 'envelope_mass_fraction': [0.01],
        'xuv_radius_ratio': [1.1], 'heating_efficiency': [0.1],
        'roche_lobe_correction': [0.8], 'source_reference': ['explicit model inputs'],
    })
    original_planets, original_parameters = planets.copy(deep=True), parameters.copy(deep=True)

    result = add_energy_limited_loss_timescale(planets, parameters)

    indexed = result.set_index('pl_name')
    planet = indexed.loc['Test c']
    mass = 2.0 * u.M_earth
    radius = 1.2 * u.R_earth
    xuv_radius = radius * 1.1
    flux = planet['xuv_flux_erg_s_cm2'] * u.erg / (u.s * u.cm**2)
    mass_loss_rate = 0.1 * np.pi * xuv_radius**2 * flux * radius / (G * mass * 0.8)
    expected = (0.01 * mass / mass_loss_rate).to_value(u.Gyr)
    assert planet['energy_limited_atmosphere_loss_timescale_gyr'] == pytest.approx(expected)
    assert planet['atmospheric_loss_source_reference'] == 'explicit model inputs'
    assert pd.isna(indexed.loc['Test d', 'energy_limited_atmosphere_loss_timescale_gyr'])
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(parameters, original_parameters)

    zero_flux = planets.copy()
    zero_flux['xuv_flux_erg_s_cm2'] = 0.0
    zero_result = add_energy_limited_loss_timescale(zero_flux, parameters)
    assert np.isinf(zero_result.set_index('pl_name').loc[
        'Test c', 'energy_limited_atmosphere_loss_timescale_gyr'])
    no_flux = planets.drop(columns='xuv_flux_erg_s_cm2')
    no_flux_result = add_energy_limited_loss_timescale(no_flux, parameters)
    assert pd.isna(no_flux_result.set_index('pl_name').loc[
        'Test c', 'energy_limited_atmosphere_loss_timescale_gyr'])


def test_energy_limited_loss_reuses_finite_values_mask(monkeypatch):
    from unittest.mock import Mock
    import pergamon.exoplanet_catalog as catalog
    from tdpy.statistics import finite_values_mask

    planets = pd.DataFrame({
        'pl_name': ['a', 'b', 'c', 'd', 'e'],
        'pl_masse': [1., 2., 3., 4., np.nan],
        'pl_rade': [1., 2., 1., 1., 1.],
        'xuv_flux_erg_s_cm2': [100., 0., -1., 10., 10.],
    })
    parameters = pd.DataFrame({
        'pl_name': ['a', 'b', 'c', 'e'],
        'envelope_mass_fraction': [0.01, 0.02, 0.03, 0.04],
        'xuv_radius_ratio': [1.1, 1.2, 1.3, 1.4],
        'heating_efficiency': [0.1, 0.2, 0.3, 0.4],
        'roche_lobe_correction': [0.8, 0.7, 0.6, 0.5],
        'source_reference': ['model'] * 4,
    })
    original_planets, original_parameters = planets.copy(deep=True), parameters.copy(deep=True)
    monkeypatch.setattr(catalog, 'finite_values_mask',
                        lambda first, second, *remaining: np.logical_and.reduce(
                            [np.isfinite(values) for values in (first, second, *remaining)]))
    expected = catalog.add_energy_limited_loss_timescale(planets, parameters)
    shared = Mock(wraps=finite_values_mask)
    monkeypatch.setattr(catalog, 'finite_values_mask', shared)
    actual = catalog.add_energy_limited_loss_timescale(planets, parameters)

    pd.testing.assert_frame_equal(actual, expected)
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(parameters, original_parameters)
    assert shared.call_count == 2
    parameter_call, planet_call = shared.call_args_list
    np.testing.assert_equal(parameter_call.args[0], [0.01, 0.02, 0.03, np.nan, 0.04])
    np.testing.assert_equal(parameter_call.args[1], [1.1, 1.2, 1.3, np.nan, 1.4])
    np.testing.assert_equal(parameter_call.args[2], [0.1, 0.2, 0.3, np.nan, 0.4])
    np.testing.assert_equal(parameter_call.args[3], [0.8, 0.7, 0.6, np.nan, 0.5])
    np.testing.assert_equal(planet_call.args[0], [1., 2., 3., 4., np.nan])
    np.testing.assert_equal(planet_call.args[1], [1., 2., 1., 1., 1.])
    np.testing.assert_equal(planet_call.args[2], [100., 0., -1., 10., 10.])
    result = actual['energy_limited_atmosphere_loss_timescale_gyr']
    assert np.isfinite(result.iloc[0]) and np.isinf(result.iloc[1])
    assert result.iloc[2:].isna().all()


@pytest.mark.parametrize(('column', 'value'), [
    ('envelope_mass_fraction', 0.0), ('envelope_mass_fraction', 1.1),
    ('xuv_radius_ratio', np.nan), ('heating_efficiency', 0.0),
    ('heating_efficiency', 1.1), ('roche_lobe_correction', 0.0),
    ('roche_lobe_correction', 1.1),
])
def test_energy_limited_loss_rejects_invalid_model_parameters(column, value):
    planets = enrich_exoplanets(example_planets())
    parameters = pd.DataFrame({
        'pl_name': ['Test c'], 'envelope_mass_fraction': [0.01],
        'xuv_radius_ratio': [1.1], 'heating_efficiency': [0.1],
        'roche_lobe_correction': [0.8], 'source_reference': ['explicit model inputs'],
    })
    parameters.loc[0, column] = value
    with pytest.raises(ValueError, match='physical ranges'):
        add_energy_limited_loss_timescale(planets, parameters)


def test_catalog_builder_exports_energy_limited_loss_timescale():
    hosts = pd.DataFrame({
        'hostname': ['Test'], 'source_reference': ['measured stellar XUV luminosity'],
        'host_xuv_luminosity_erg_s': [1e28],
    })
    parameters = pd.DataFrame({
        'pl_name': ['Test c'], 'envelope_mass_fraction': [0.01],
        'xuv_radius_ratio': [1.1], 'heating_efficiency': [0.1],
        'roche_lobe_correction': [0.8], 'source_reference': ['explicit model inputs'],
    })
    tables = build_exoplanet_catalogs(
        example_planets(), host_measurements=hosts,
        atmospheric_loss_parameters=parameters,
    )
    planets = tables['planets'].set_index('pl_name')
    assert np.isfinite(planets.loc['Test c', 'energy_limited_atmosphere_loss_timescale_gyr'])
    assert pd.isna(planets.loc['Test d', 'energy_limited_atmosphere_loss_timescale_gyr'])
    without_inputs = build_exoplanet_catalogs(example_planets())
    assert without_inputs['planets']['energy_limited_atmosphere_loss_timescale_gyr'].isna().all()


def test_aegis_radio_predictions_join_by_planet_and_keep_provenance():
    catalog = pd.DataFrame({'pl_name': ['Test b', 'Test c'], 'Name': ['legacy b', 'legacy c']})
    predictions = pd.DataFrame({
        'Name': ['Test c'], 'Max. Frequency [MHz]': [5.0],
        'Max. Flux Density [Jy]': [1.2],
        'Max. Flux Density Lower Uncertainty [Jy]': [0.8],
        'Max. Flux Density Upper Uncertainty [Jy]': [2.0],
    })
    original_catalog, original_predictions = catalog.copy(deep=True), predictions.copy(deep=True)

    result = add_aegis_radio_predictions(
        catalog, predictions, 'Aegis all.csv sha256:example',
    ).set_index('pl_name')

    assert result.loc['Test c', 'aegis_max_frequency_mhz'] == 5.0
    assert result.loc['Test c', 'aegis_max_flux_density_jy'] == 1.2
    assert result.loc['Test c', 'aegis_max_flux_density_lower_uncertainty_jy'] == 0.8
    assert result.loc['Test c', 'aegis_max_flux_density_upper_uncertainty_jy'] == 2.0
    assert result.loc['Test c', 'aegis_prediction_source_reference'] == 'Aegis all.csv sha256:example'
    assert result.loc['Test c', 'Name'] == 'legacy c'
    assert pd.isna(result.loc['Test b', 'aegis_max_flux_density_jy'])
    pd.testing.assert_frame_equal(catalog, original_catalog)
    pd.testing.assert_frame_equal(predictions, original_predictions)


@pytest.mark.parametrize('case', ['unmatched', 'duplicate', 'invalid_flux', 'blank_reference'])
def test_aegis_radio_predictions_reject_invalid_joins_and_values(case):
    catalog = pd.DataFrame({'pl_name': ['Test b', 'Test c']})
    predictions = pd.DataFrame({
        'Name': ['Test c'], 'Max. Frequency [MHz]': [5.0],
        'Max. Flux Density [Jy]': [1.2],
    })
    source_reference = 'Aegis predictions sha256:example'
    if case == 'unmatched':
        predictions.loc[0, 'Name'] = 'Unknown b'
    elif case == 'duplicate':
        predictions = pd.concat([predictions, predictions], ignore_index=True)
    elif case == 'invalid_flux':
        predictions.loc[0, 'Max. Flux Density [Jy]'] = 0.0
    elif case == 'blank_reference':
        source_reference = '  '
    with pytest.raises(ValueError):
        add_aegis_radio_predictions(catalog, predictions, source_reference)


@pytest.mark.parametrize('uncertainty', ['invalid', 'NaN', '--', np.inf, -0.5])
def test_aegis_radio_predictions_reject_nonnumeric_uncertainty(uncertainty):
    catalog = pd.DataFrame({'pl_name': ['Test b']})
    predictions = pd.DataFrame({
        'Name': ['Test b'], 'Max. Frequency [MHz]': [5.0],
        'Max. Flux Density [Jy]': [1.2],
        'Max. Flux Density Lower Uncertainty [Jy]': [uncertainty],
    })
    original_catalog, original_predictions = catalog.copy(deep=True), predictions.copy(deep=True)

    with pytest.raises(ValueError, match='uncertainty'):
        add_aegis_radio_predictions(catalog, predictions, 'Aegis predictions')

    pd.testing.assert_frame_equal(catalog, original_catalog)
    pd.testing.assert_frame_equal(predictions, original_predictions)


@pytest.mark.parametrize('uncertainty,expected', [
    (None, np.nan), (np.nan, np.nan), ('', np.nan), ('   ', np.nan), ('0.5', 0.5), (0., 0.),
])
def test_aegis_radio_predictions_accept_missing_and_numeric_uncertainties(uncertainty, expected):
    catalog = pd.DataFrame({'pl_name': ['Test b']})
    predictions = pd.DataFrame({
        'Name': ['Test b'], 'Max. Frequency [MHz]': [5.0],
        'Max. Flux Density [Jy]': [1.2],
        'Max. Flux Density Lower Uncertainty [Jy]': [uncertainty],
    })
    original_predictions = predictions.copy(deep=True)

    result = add_aegis_radio_predictions(catalog, predictions, 'Aegis predictions')

    actual = result.loc[0, 'aegis_max_flux_density_lower_uncertainty_jy']
    assert pd.isna(actual) if pd.isna(expected) else actual == expected
    pd.testing.assert_frame_equal(predictions, original_predictions)


def test_catalog_builder_exports_aegis_radio_predictions():
    predictions = pd.DataFrame({
        'Name': ['Test c'], 'Max. Frequency [MHz]': [5.0],
        'Max. Flux Density [Jy]': [1.2],
    })
    tables = build_exoplanet_catalogs(
        example_planets(), aegis_radio_predictions=predictions,
        aegis_radio_source_reference='Aegis predictions sha256:example',
    )
    planets = tables['planets'].set_index('pl_name')
    assert planets.loc['Test c', 'aegis_max_flux_density_jy'] == 1.2
    assert planets.loc['Test c', 'aegis_prediction_source_reference'] == 'Aegis predictions sha256:example'
    assert pd.isna(planets.loc['Test b', 'aegis_max_flux_density_jy'])


@pytest.mark.parametrize('dtype', ['float64', 'object', 'Float64'])
def test_host_features_reuse_finite_pair_mask_without_changing_results(dtype, monkeypatch):
    from unittest.mock import Mock
    import pergamon.exoplanet_catalog as catalog
    from tdpy.statistics import finite_pair_mask

    names = [f'Host {index}' for index in range(8)]
    planets = pd.DataFrame({
        'hostname': names, 'kepler_semimajor_axis_au': np.ones(8),
        'st_rotp': pd.Series([20., 10., np.nan, np.inf, -1., 0., 20., 20.], dtype=dtype),
        'st_rotplim': [0, 0, 0, 0, 0, 0, 1, 0],
        'st_rad': pd.Series([1., 2., np.nan, np.inf, -1., 0., 1., 1.], dtype=dtype),
        'st_radlim': [0, 0, 0, 0, 0, 0, -1, 0],
    })
    measurements = pd.DataFrame({
        'hostname': names, 'source_reference': ['measured'] * 8,
        'host_convective_turnover_days': pd.Series([10., 5., 10., 10., 10., 10., 10., np.inf], dtype=dtype),
        'host_alfven_radius_stellar_radii': pd.Series([10., 5., 10., 10., 10., 10., 10., np.inf], dtype=dtype),
    })
    original_planets, original_measurements = planets.copy(deep=True), measurements.copy(deep=True)
    assert catalog.finite_pair_mask is finite_pair_mask
    monkeypatch.setattr(catalog, 'finite_pair_mask', lambda first, second: np.isfinite(first) & np.isfinite(second))
    expected = catalog.add_measured_host_features(planets, measurements)
    shared = Mock(wraps=finite_pair_mask)
    monkeypatch.setattr(catalog, 'finite_pair_mask', shared)
    actual = catalog.add_measured_host_features(planets, measurements)

    pd.testing.assert_frame_equal(actual, expected)
    np.testing.assert_array_equal(actual['host_rossby_number'].iloc[:2], [2., 2.])
    assert actual['host_rossby_number'].iloc[2:].isna().all()
    assert actual['host_alfven_radius_au'].iloc[:2].notna().all()
    assert actual['host_alfven_radius_au'].iloc[2:].isna().all()
    assert shared.call_count == 2
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(measurements, original_measurements)


@pytest.mark.parametrize('column, value, derived', [
    ('st_rotplim', 1, 'host_rossby_number'), ('st_radlim', -1, 'host_alfven_radius_au'),
    ('st_rotp', np.inf, 'host_rossby_number'), ('st_rad', np.inf, 'host_alfven_radius_au'),
])
def test_host_feature_derivations_exclude_limits_and_nonfinite_stellar_values(column, value, derived):
    planets = enrich_exoplanets(example_planets().iloc[:1].copy())
    planets[column] = value
    before = planets.copy(deep=True)
    measurements = pd.DataFrame({'hostname': ['Test'], 'source_reference': ['synthetic measurements'],
                                 'host_convective_turnover_days': [10.0],
                                 'host_alfven_radius_stellar_radii': [10.0]})
    result = add_measured_host_features(planets, measurements)
    assert np.isnan(result[derived].iloc[0])
    pd.testing.assert_frame_equal(planets, before)


@pytest.mark.parametrize('field', ['pl_name', 'source', 'observation_id', 'source_url'])
@pytest.mark.parametrize('blank', [' ', '\t\n'])
def test_atmosphere_observations_reject_whitespace_provenance(field, blank):
    planets = example_planets()
    observations = pd.DataFrame({
        'pl_name': ['Test b'], 'source': ['synthetic supplied source'],
        'observation_id': ['synthetic-spectrum'],
        'source_url': ['https://example.org/synthetic-spectrum'],
    })
    observations[field] = blank
    original_planets = planets.copy(deep=True)
    original_observations = observations.copy(deep=True)
    with pytest.raises(ValueError, match='cannot be empty'):
        attach_atmosphere_observations(planets, observations)
    pd.testing.assert_frame_equal(planets, original_planets)
    pd.testing.assert_frame_equal(observations, original_observations)


@pytest.mark.parametrize('second_planet', ['Test c', 'Test b'])
def test_atmosphere_observations_keep_multiple_and_unmatched_sources(monkeypatch, second_planet):
    class Response:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def read(self):
            return b'{"filenames":["spectrum1.txt","spectrum2.txt"]}'

    import pergamon.exoplanet_catalog as module
    monkeypatch.setattr(module, "urlopen", lambda url, timeout: Response())
    spectra = load_mast_spectra("Test b")
    assert len(spectra) == 2 and spectra["source_url"].str.contains("/file/").all()
    second = load_mast_spectra(second_planet)
    assert spectra['observation_id'].tolist() == second['observation_id'].tolist()
    extra = pd.DataFrame({"pl_name": ["Unknown b"], "source": ["EAOT"],
                          "observation_id": ["eaot-1"], "source_url": ["https://example.org/observation"]})
    planets = example_planets()
    supplied = pd.concat([spectra, second, extra], ignore_index=True)
    planet_snapshot, observation_snapshot = planets.copy(deep=True), supplied.copy(deep=True)
    if second_planet == 'Test b':
        with pytest.raises(ValueError, match='unique'):
            attach_atmosphere_observations(planets, supplied)
    else:
        assert not spectra['source_url'].equals(second['source_url'])
        enriched, observations = attach_atmosphere_observations(planets, supplied)
        counts = enriched.set_index('pl_name')['atmosphere_observation_count']
        assert counts['Test b'] == counts['Test c'] == 2
        assert pd.isna(counts['Test d']) and pd.isna(counts['Other b'])
        assert len(observations) == 5 and not observations.loc[4, 'matched_archive_planet']
        assert observations.loc[:3, 'matched_archive_planet'].all()
        assert observations['source_url'].tolist() == supplied['source_url'].tolist()
    pd.testing.assert_frame_equal(planets, planet_snapshot)
    pd.testing.assert_frame_equal(supplied, observation_snapshot)


def test_empty_atmosphere_records_do_not_imply_zero_observations():
    planets = example_planets()
    original = planets.copy(deep=True)
    observations = pd.DataFrame(columns=['pl_name', 'source', 'observation_id', 'source_url'])
    enriched, records = attach_atmosphere_observations(planets, observations)
    assert enriched['atmosphere_observation_count'].isna().all()
    assert str(enriched['atmosphere_observation_count'].dtype) == 'Int64'
    assert records.empty
    pd.testing.assert_frame_equal(planets, original)


def test_exoatmospheres_table_preserves_distinct_reported_statuses():
    pytest.importorskip('bs4')
    import json
    from pergamon.exoplanet_catalog import parse_exoatmospheres_table

    html = b'''<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead>
    <tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=Test%20b">Test b</a>
    <div style="display:none">Alias b</div><div style="display: none">Alias-b</div><div style="display:none"></div></td><td>
    <span title="Detection">H2O</span><span title="No detection">H2O</span>
    <span title="Upper limit">He</span><span title="">H</span></td></tr>
    <tr><td><a href="/proyecto/exoatmospheres/view.php?name=Test%20c">Test c</a></td><td></td></tr>
    </tbody></table>'''
    summary, entries = parse_exoatmospheres_table(html)
    assert summary['exoatmospheres_listed_features'].tolist() == [4, 0]
    assert json.loads(summary.loc[0, 'exoatmospheres_aliases']) == ['Alias b', 'Alias-b']
    assert json.loads(summary.loc[1, 'exoatmospheres_aliases']) == []
    assert entries['feature'].tolist() == ['H2O', 'H2O', 'He', 'H']
    assert entries['reported_status'].tolist() == ['Detection', 'No detection', 'Upper limit', '']
    assert entries['exoatmospheres_planet_url'].str.startswith('https://research.iac.es/').all()


@pytest.mark.parametrize('html', [b'<html></html>',
    b'<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead><tbody><tr><td>missing</td></tr></tbody></table>',
    b'<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead><tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=x">x</a></td><td><span title="new status">H</span></td></tr></tbody></table>'])
def test_exoatmospheres_rejects_changed_or_malformed_table(html):
    pytest.importorskip('bs4')
    from pergamon.exoplanet_catalog import parse_exoatmospheres_table
    with pytest.raises(ValueError, match='ExoAtmospheres'):
        parse_exoatmospheres_table(html)


def test_exoatmospheres_snapshot_preserves_statuses_and_source(monkeypatch, tmp_path):
    pytest.importorskip('bs4')
    from hashlib import sha256
    from io import BytesIO
    import pergamon.exoplanet_catalog as module

    payload = b'''<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead>
    <tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=Test%20b">Test b</a></td><td>
    <span title="Detection">H2O</span><span title="No detection">H2O</span></td></tr>
    <tr><td><a href="/proyecto/exoatmospheres/view.php?name=Outside%20b">Outside b</a></td><td>
    <span title="">H</span></td></tr></tbody></table>'''
    monkeypatch.setattr(module, 'urlopen', lambda url, timeout: BytesIO(payload))
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path), '--exoatmospheres'])
    module.main()
    planets = pd.read_csv(tmp_path / 'exoplanet_planets_20261126_120000.csv').set_index('pl_name')
    features = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_features_20261126_120000.csv', keep_default_na=False)
    query = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_query_20261126_120000.csv').iloc[0]
    assert planets.loc['Test b', 'exoatmospheres_listed_features'] == 2
    assert pd.isna(planets.loc['Test c', 'exoatmospheres_listed_features'])
    assert features['reported_status'].tolist() == ['Detection', 'No detection', '']
    assert features['matched_archive_planet'].tolist() == [True, True, False]
    assert query['sha256'] == sha256(payload).hexdigest()
    assert query['source_planets'] == 2 and query['matched_planets'] == 1 and query['listed_features'] == 3
    assert (tmp_path / 'exoatmospheres_table_20261126_120000.html').read_bytes() == payload
    with pytest.raises(FileExistsError):
        module.main()


def test_nasa_alias_parser_distinguishes_planets_from_systems():
    import json
    from pergamon.exoplanet_catalog import parse_nasa_planet_alias

    response = {'manifest': {'requested_name': 'Alias b', 'resolved_name': 'Host b', 'lookup_status': 'OK'},
                'system': {'objects': {'planet_set': {'planets': {
                    'Host b': {'requested_object': 'True', 'alias_set': {'default_name': 'Host b'}},
                    'Host c': {'alias_set': {'default_name': 'Host c'}},
                }}}}}
    assert parse_nasa_planet_alias(json.dumps(response).encode(), 'Alias b') == ('Host b', 'planet')
    response['system']['objects']['planet_set']['planets']['Host b'].pop('requested_object')
    assert parse_nasa_planet_alias(json.dumps(response).encode(), 'Alias b') == (None, 'not_planet')
    response['manifest'] = {'requested_name': 'Alias b', 'lookup_status': 'System Not Found'}
    assert parse_nasa_planet_alias(json.dumps(response).encode(), 'Alias b') == (None, 'system_not_found')


def test_exoatmospheres_alternate_queries_preserve_source_names():
    import json
    from pergamon.exoplanet_catalog import exoatmospheres_alternate_queries

    aliases = ['HD 185603 b, MASCARA-2 b', 'HD185603b%2CMASCARA-2b',
               'MASCARA-2 b', '"Name, with comma", Other b', 'MASCARA-2 b/KELT-20 b']
    result = exoatmospheres_alternate_queries('MASCARA-2 b/KELT-20 b', json.dumps(aliases))
    assert result == ['HD 185603 b', 'MASCARA-2 b', 'Name, with comma', 'Other b']
    assert aliases[0] == 'HD 185603 b, MASCARA-2 b'


@pytest.mark.parametrize('case', ['wrong_request', 'bad_status', 'two_requested', 'wrong_default', 'missing_planets', 'numeric_marker'])
def test_nasa_alias_parser_rejects_unreliable_responses(case):
    import json
    from pergamon.exoplanet_catalog import parse_nasa_planet_alias

    response = {'manifest': {'requested_name': 'Alias b', 'resolved_name': 'Host b', 'lookup_status': 'OK'},
                'system': {'objects': {'planet_set': {'planets': {
                    'Host b': {'requested_object': 'True', 'alias_set': {'default_name': 'Host b'}},
                    'Host c': {'alias_set': {'default_name': 'Host c'}},
                }}}}}
    if case == 'wrong_request':
        response['manifest']['requested_name'] = 'Other b'
    elif case == 'bad_status':
        response['manifest']['lookup_status'] = 'error'
    elif case == 'two_requested':
        response['system']['objects']['planet_set']['planets']['Host c']['requested_object'] = 'True'
    elif case == 'wrong_default':
        response['system']['objects']['planet_set']['planets']['Host b']['alias_set']['default_name'] = 'Other b'
    elif case == 'numeric_marker':
        response['system']['objects']['planet_set']['planets']['Host b']['requested_object'] = 1
    else:
        response['system']['objects']['planet_set'].pop('planets')
    with pytest.raises(ValueError, match='NASA alias'):
        parse_nasa_planet_alias(json.dumps(response).encode(), 'Alias b')


def test_exoatmospheres_alias_matching_requires_unique_source_and_target():
    from pergamon.exoplanet_catalog import attach_exoatmospheres
    import json

    planets = example_planets()
    original = planets.copy(deep=True)
    names = ['Test b', 'Old d', 'Ambiguous one', 'Ambiguous two', 'Direct conflict', 'No match']
    aliases = [[], ['Test d'], ['Test c', 'Other b'], ['Other b'], ['Test b'], ['Absent']]
    summary = pd.DataFrame({'pl_name': names, 'exoatmospheres_aliases': [json.dumps(value) for value in aliases],
                            'exoatmospheres_planet_url': ['https://example.org'] * len(names),
                            'exoatmospheres_listed_features': [1] * len(names)})
    entries = pd.DataFrame({'pl_name': names, 'feature': ['H2O'] * len(names),
                            'reported_status': ['Detection'] * len(names),
                            'exoatmospheres_planet_url': ['https://example.org'] * len(names)})
    summary_copy, entries_copy = summary.copy(deep=True), entries.copy(deep=True)
    enriched, sources, features = attach_exoatmospheres(planets, summary, entries, 'source')
    by_source = sources.set_index('pl_name')
    assert by_source.loc['Test b', 'match_method'] == 'exact'
    assert by_source.loc['Old d', 'match_method'] == 'source_alias'
    assert by_source.loc['Old d', 'archive_planet_name'] == 'Test d'
    assert by_source.loc[['Ambiguous one', 'Ambiguous two', 'Direct conflict'], 'match_method'].tolist() == ['ambiguous'] * 3
    assert by_source.loc['No match', 'match_method'] == 'unmatched'
    assert features.set_index('pl_name').loc['Old d', 'archive_planet_name'] == 'Test d'
    assert enriched.set_index('pl_name').loc['Test d', 'exoatmospheres_source_name'] == 'Old d'
    assert pd.isna(enriched.set_index('pl_name').loc['Other b', 'exoatmospheres_source_name'])
    pd.testing.assert_frame_equal(planets, original)
    pd.testing.assert_frame_equal(summary, summary_copy)
    pd.testing.assert_frame_equal(entries, entries_copy)


def test_exoatmospheres_nasa_resolver_requires_unique_unclaimed_planets():
    import json
    from pergamon.exoplanet_catalog import attach_exoatmospheres

    planets = example_planets()
    names = ['Old b', 'Old c', 'Duplicate c', 'Host only', 'Absent']
    summary = pd.DataFrame({'pl_name': names, 'exoatmospheres_aliases': ['[]'] * len(names),
                            'exoatmospheres_planet_url': ['https://example.org'] * len(names),
                            'exoatmospheres_listed_features': [1] * len(names)})
    entries = pd.DataFrame({'pl_name': names, 'feature': ['H2O'] * len(names),
                            'reported_status': ['Detection'] * len(names),
                            'exoatmospheres_planet_url': ['https://example.org'] * len(names)})
    def resolved(name, target):
        return json.dumps({'manifest': {'requested_name': name, 'resolved_name': target, 'lookup_status': 'OK'},
                           'system': {'objects': {'planet_set': {'planets': {
                               target: {'requested_object': 'True', 'alias_set': {'default_name': target}}
                           }}}}}).encode()
    responses = {'Old b': resolved('Old b', 'Test b'), 'Old c': resolved('Old c', 'Test c'),
                 'Duplicate c': resolved('Duplicate c', 'Test c'),
                 'Host only': json.dumps({'manifest': {'requested_name': 'Host only', 'resolved_name': 'Host', 'lookup_status': 'OK'},
                                          'system': {'objects': {'planet_set': {'planets': {}}}}}).encode(),
                 'Absent': json.dumps({'manifest': {'requested_name': 'Absent', 'lookup_status': 'System Not Found'}}).encode()}
    result, sources, features = attach_exoatmospheres(planets, summary, entries, 'source', nasa_alias_responses=responses)
    sources = sources.set_index('pl_name')
    assert sources.loc['Old b', 'archive_planet_name'] == 'Test b'
    assert sources.loc['Old b', 'match_method'] == 'nasa_resolver'
    assert sources.loc[['Old c', 'Duplicate c'], 'match_method'].tolist() == ['ambiguous', 'ambiguous']
    assert sources.loc['Host only', 'match_method'] == 'nasa_not_planet'
    assert sources.loc['Absent', 'match_method'] == 'nasa_system_not_found'
    assert features.set_index('pl_name').loc['Old b', 'archive_planet_name'] == 'Test b'
    assert result.set_index('pl_name').loc['Test b', 'exoatmospheres_source_name'] == 'Old b'


def test_exoatmospheres_nasa_alternates_preserve_conflicts():
    import json
    from pergamon.exoplanet_catalog import attach_exoatmospheres

    names = ['IAC one', 'IAC two', 'IAC three', 'IAC mixed']
    aliases = [['Alt one'], ['Alt two'], ['Alt three'], ['Alt four, Alt five']]
    summary = pd.DataFrame({'pl_name': names, 'exoatmospheres_aliases': [json.dumps(a) for a in aliases],
                            'exoatmospheres_planet_url': ['https://example.org'] * 4,
                            'exoatmospheres_listed_features': [1] * 4})
    entries = pd.DataFrame({'pl_name': names, 'feature': ['H'] * 4, 'reported_status': ['Detection'] * 4,
                            'exoatmospheres_planet_url': ['https://example.org'] * 4})
    def missing(name):
        return json.dumps({'manifest': {'requested_name': name, 'lookup_status': 'System Not Found'}}).encode()
    def resolved(name, target):
        return json.dumps({'manifest': {'requested_name': name, 'resolved_name': target, 'lookup_status': 'OK'},
                           'system': {'objects': {'planet_set': {'planets': {
                               target: {'requested_object': 'True', 'alias_set': {'default_name': target}}
                           }}}}}).encode()
    primary = {name: missing(name) for name in names}
    alternatives = {'IAC one': {'Alt one': resolved('Alt one', 'Test b')},
                    'IAC two': {'Alt two': resolved('Alt two', 'Test c')},
                    'IAC three': {'Alt three': resolved('Alt three', 'Test c')},
                    'IAC mixed': {'Alt four': resolved('Alt four', 'Test d'),
                                  'Alt five': resolved('Alt five', 'Outside b')}}
    result, sources, features = attach_exoatmospheres(example_planets(), summary, entries, 'source',
        nasa_alias_responses=primary, nasa_alternate_responses=alternatives)
    sources = sources.set_index('pl_name')
    assert sources.loc['IAC one', 'archive_planet_name'] == 'Test b'
    assert sources.loc['IAC one', 'match_method'] == 'nasa_alternate'
    assert sources.loc[['IAC two', 'IAC three', 'IAC mixed'], 'match_method'].tolist() == ['ambiguous'] * 3
    assert features.set_index('pl_name').loc['IAC one', 'archive_planet_name'] == 'Test b'
    assert result.set_index('pl_name').loc['Test b', 'exoatmospheres_source_name'] == 'IAC one'
    with pytest.raises(ValueError, match='IAC-listed'):
        attach_exoatmospheres(example_planets(), summary, entries, 'source', nasa_alias_responses=primary,
                              nasa_alternate_responses={'IAC one': {'not listed': missing('not listed')}})


@pytest.mark.parametrize('existing_source', ['exact', 'source_alias'])
def test_exoatmospheres_nasa_resolver_never_replaces_existing_match(existing_source):
    import json
    from pergamon.exoplanet_catalog import attach_exoatmospheres

    original_name = 'Test b' if existing_source == 'exact' else 'IAC b'
    aliases = [] if existing_source == 'exact' else ['Test b']
    summary = pd.DataFrame({'pl_name': [original_name, 'Other old b'],
                            'exoatmospheres_aliases': [json.dumps(aliases), '[]'],
                            'exoatmospheres_planet_url': ['https://example.org'] * 2,
                            'exoatmospheres_listed_features': [1, 1]})
    entries = pd.DataFrame({'pl_name': [original_name, 'Other old b'], 'feature': ['H', 'H'],
                            'reported_status': ['Detection', 'Detection'],
                            'exoatmospheres_planet_url': ['https://example.org'] * 2})
    payload = json.dumps({'manifest': {'requested_name': 'Other old b', 'resolved_name': 'Test b', 'lookup_status': 'OK'},
                          'system': {'objects': {'planet_set': {'planets': {
                              'Test b': {'requested_object': 'True', 'alias_set': {'default_name': 'Test b'}}
                          }}}}}).encode()
    result, sources, _ = attach_exoatmospheres(example_planets(), summary, entries, 'source',
                                                nasa_alias_responses={'Other old b': payload})
    assert result.set_index('pl_name').loc['Test b', 'exoatmospheres_source_name'] == original_name
    assert sources.set_index('pl_name').loc['Other old b', 'match_method'] == 'ambiguous'


def test_exoatmospheres_nasa_resolver_snapshot_retains_raw_responses(monkeypatch, tmp_path):
    pytest.importorskip('bs4')
    from hashlib import sha256
    from io import BytesIO
    import json
    import pergamon.exoplanet_catalog as module

    summary = b'''<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead>
    <tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=Old%20b">Old b</a></td><td>
    <span title="Detection">H</span></td></tr></tbody></table>'''
    response = json.dumps({'manifest': {'requested_name': 'Old b', 'resolved_name': 'Test b', 'lookup_status': 'OK'},
                           'system': {'objects': {'planet_set': {'planets': {
                               'Test b': {'requested_object': 'True', 'alias_set': {'default_name': 'Test b'}}
                           }}}}}).encode()
    calls = []
    def retrieve(url, timeout):
        calls.append(url)
        return BytesIO(summary if url == module.EXOATMOSPHERES_URL else response)
    monkeypatch.setattr(module, 'urlopen', retrieve)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path),
                                     '--exoatmospheres', '--resolve-exoatmospheres-nasa-aliases'])
    module.main()
    planets = pd.read_csv(tmp_path / 'exoplanet_planets_20261126_120000.csv').set_index('pl_name')
    query = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_nasa_alias_queries_20261126_120000.csv').iloc[0]
    assert planets.loc['Test b', 'exoatmospheres_source_name'] == 'Old b'
    assert planets.loc['Test b', 'exoatmospheres_match_method'] == 'nasa_resolver'
    assert query['pl_name'] == 'Old b' and query['archive_planet_name'] == 'Test b'
    assert query['sha256'] == sha256(response).hexdigest() and query['url'] == calls[1]
    assert (tmp_path / query['source_file']).read_bytes() == response
    assert len(calls) == 2
    original = {path: path.read_bytes() for path in tmp_path.iterdir()}
    with pytest.raises(FileExistsError):
        module.main()
    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == original


def test_exoatmospheres_nasa_resolver_requires_source_option(monkeypatch, tmp_path):
    import pergamon.exoplanet_catalog as module

    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: pytest.fail('Unexpected catalog query'))
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path),
                                     '--resolve-exoatmospheres-nasa-aliases'])
    with pytest.raises(SystemExit) as error:
        module.main()
    assert error.value.code == 2 and list(tmp_path.iterdir()) == []


def test_exoatmospheres_nasa_alternates_require_primary_lookup(monkeypatch, tmp_path):
    import pergamon.exoplanet_catalog as module

    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: pytest.fail('Unexpected catalog query'))
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path),
                                     '--exoatmospheres', '--resolve-exoatmospheres-nasa-alternates'])
    with pytest.raises(SystemExit) as error:
        module.main()
    assert error.value.code == 2 and list(tmp_path.iterdir()) == []


def test_exoatmospheres_nasa_alternate_snapshot_keeps_all_responses(monkeypatch, tmp_path):
    pytest.importorskip('bs4')
    from hashlib import sha256
    from io import BytesIO
    from urllib.parse import parse_qs, urlparse
    import json
    import pergamon.exoplanet_catalog as module

    summary = b'''<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead>
    <tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=Old%20b">Old b</a>
    <div style="display:none">Alt one, Alt two</div></td><td><span title="Detection">H</span></td></tr></tbody></table>'''
    detail = b'''<h2><div class="col-md-3">Old b</div></h2><h3>Molecules</h3><table>
    <tr><td><span class="label"><strong>H: </strong> Detection</span></td><td>Instrument</td>
    <td><a href="https://example.org/paper">Paper</a></td><td></td></tr></table>'''
    def payload(name):
        if name == 'Old b':
            return json.dumps({'manifest': {'requested_name': name, 'lookup_status': 'System Not Found'}}).encode()
        return json.dumps({'manifest': {'requested_name': name, 'resolved_name': 'Test b', 'lookup_status': 'OK'},
                           'system': {'objects': {'planet_set': {'planets': {
                               'Test b': {'requested_object': 'True', 'alias_set': {'default_name': 'Test b'}}
                           }}}}}).encode()
    def retrieve(url, timeout):
        if url == module.EXOATMOSPHERES_URL:
            return BytesIO(summary)
        if '/muscat/exoplanets/view?' in url:
            return BytesIO(detail)
        return BytesIO(payload(parse_qs(urlparse(url).query)['objname'][0]))
    monkeypatch.setattr(module, 'urlopen', retrieve)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path), '--exoatmospheres',
                                     '--resolve-exoatmospheres-nasa-aliases', '--resolve-exoatmospheres-nasa-alternates',
                                     '--exoatmospheres-report-planet', 'Old b'])
    module.main()
    planets = pd.read_csv(tmp_path / 'exoplanet_planets_20261126_120000.csv').set_index('pl_name')
    queries = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_nasa_alias_queries_20261126_120000.csv')
    reports = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_reports_20261126_120000.csv')
    assert planets.loc['Test b', 'exoatmospheres_source_name'] == 'Old b'
    assert planets.loc['Test b', 'exoatmospheres_match_method'] == 'nasa_alternate'
    assert queries['pl_name'].tolist() == ['Old b'] * 3
    assert queries['queried_name'].tolist() == ['Old b', 'Alt one', 'Alt two']
    assert reports.loc[0, 'archive_planet_name'] == 'Test b'
    assert reports.loc[0, 'match_method'] == 'nasa_alternate'
    for row in queries.itertuples():
        raw = (tmp_path / row.source_file).read_bytes()
        assert raw == payload(row.queried_name) and sha256(raw).hexdigest() == row.sha256


def test_exoatmospheres_reports_keep_paper_attribution_and_disagreement():
    pytest.importorskip('bs4')
    from pergamon.exoplanet_catalog import parse_exoatmospheres_reports

    html = b'''<h2><div class="col-md-3">Test b<div><button>units</button></div></div></h2>
    <h3>Molecules</h3><table>
    <tr><td><span class="label"><strong>H2O: </strong> Detection</span>
    <span class="label"><strong>Molecular ratios: C/O, etc...: </strong> Upper limit</span></td>
    <td>Instrument A</td><td><h4><a href="https://ui.adsabs.harvard.edu/abs/paper1">Paper one</a></h4>2024, Author</td><td>Reported note</td></tr>
    <tr><td><span class="label"><strong>H2O: </strong> No detection</span></td>
    <td>Instrument B</td><td><a href="https://ui.adsabs.harvard.edu/abs/paper2">Astro-ph arXiv:1234</a></td><td></td></tr>
    </table>'''
    records = parse_exoatmospheres_reports(html, 'Test b')
    assert records['feature'].tolist() == ['H2O', 'Molecular ratios: C/O, etc...', 'H2O']
    assert records['reported_status'].tolist() == ['Detection', 'Upper limit', 'No detection']
    assert records['reference_url'].tolist() == ['https://ui.adsabs.harvard.edu/abs/paper1'] * 2 + ['https://ui.adsabs.harvard.edu/abs/paper2']
    assert records['instrument'].tolist() == ['Instrument A', 'Instrument A', 'Instrument B']
    assert records.loc[0, 'source_note'] == 'Reported note'
    with pytest.raises(ValueError, match='different planet'):
        parse_exoatmospheres_reports(html, 'Other b')


@pytest.mark.parametrize('html', [b'<html></html>',
    b'<h2><div class="col-md-3">Test b</div></h2><h3>Molecules</h3><table><tr><td>bad</td></tr></table>',
    b'<h2><div class="col-md-3">Test b</div></h2><h3>Molecules</h3><table><tr><td><span class="label">bad</span></td><td></td><td><a href="x">paper</a></td><td></td></tr></table>'])
def test_exoatmospheres_reports_reject_changed_markup(html):
    pytest.importorskip('bs4')
    from pergamon.exoplanet_catalog import parse_exoatmospheres_reports
    with pytest.raises(ValueError, match='ExoAtmospheres'):
        parse_exoatmospheres_reports(html, 'Test b')


def test_exoatmospheres_report_snapshot_preserves_html_and_attribution(monkeypatch, tmp_path):
    pytest.importorskip('bs4')
    from hashlib import sha256
    from io import BytesIO
    import pergamon.exoplanet_catalog as module

    summary = b'''<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead>
    <tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=Test%20b">Test b</a></td>
    <td><span title="Detection">H2O</span></td></tr></tbody></table>'''
    detail = b'''<h2><div class="col-md-3">Test b</div></h2><h3>Molecules</h3><table>
    <tr><td><span class="label"><strong>H2O: </strong> Detection</span></td>
    <td>Instrument</td><td><a href="https://ui.adsabs.harvard.edu/abs/1234">Paper</a></td><td>Note</td></tr>
    </table>'''
    calls = []
    def retrieve(url, timeout):
        calls.append(url)
        return BytesIO(summary if url == module.EXOATMOSPHERES_URL else detail)
    monkeypatch.setattr(module, 'urlopen', retrieve)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path),
                                     '--exoatmospheres', '--exoatmospheres-report-planet', 'Test b'])
    module.main()
    reports = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_reports_20261126_120000.csv')
    query = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_report_queries_20261126_120000.csv').iloc[0]
    assert reports.loc[0, 'feature'] == 'H2O' and reports.loc[0, 'reported_status'] == 'Detection'
    assert reports.loc[0, 'reference_url'] == 'https://ui.adsabs.harvard.edu/abs/1234'
    assert reports.loc[0, 'detail_page_sha256'] == sha256(detail).hexdigest()
    assert query['sha256'] == sha256(detail).hexdigest() and query['feature_rows'] == 1
    assert query['url'] == calls[1] and query['matched_archive_planet']
    assert (tmp_path / query['source_file']).read_bytes() == detail
    assert len(calls) == 2
    original = {path: path.read_bytes() for path in tmp_path.iterdir()}
    with pytest.raises(FileExistsError):
        module.main()
    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == original


def test_exoatmospheres_report_uses_source_alias_match(monkeypatch, tmp_path):
    pytest.importorskip('bs4')
    from io import BytesIO
    import pergamon.exoplanet_catalog as module

    summary = b'''<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead>
    <tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=IAC%20b">IAC b</a>
    <div style="display:none">Test b</div></td><td><span title="Detection">H</span></td></tr></tbody></table>'''
    detail = b'''<h2><div class="col-md-3">IAC b</div></h2><h3>Molecules</h3><table>
    <tr><td><span class="label"><strong>H: </strong> Detection</span></td><td>Instrument</td>
    <td><a href="https://example.org/paper">Paper</a></td><td></td></tr></table>'''
    monkeypatch.setattr(module, 'urlopen', lambda url, timeout: BytesIO(
        summary if url == module.EXOATMOSPHERES_URL else detail))
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path), '--exoatmospheres',
                                     '--exoatmospheres-report-planet', 'IAC b'])
    module.main()
    reports = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_reports_20261126_120000.csv')
    query = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_report_queries_20261126_120000.csv').iloc[0]
    assert reports.loc[0, 'pl_name'] == 'IAC b' and reports.loc[0, 'archive_planet_name'] == 'Test b'
    assert reports.loc[0, 'matched_archive_planet'] and reports.loc[0, 'match_method'] == 'source_alias'
    assert query['archive_planet_name'] == 'Test b' and query['match_method'] == 'source_alias'


def test_exoatmospheres_multiple_report_pages_remain_distinct(monkeypatch, tmp_path):
    pytest.importorskip('bs4')
    from io import BytesIO
    from urllib.parse import parse_qs, urlparse
    import pergamon.exoplanet_catalog as module

    summary = b'''<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead>
    <tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=Test%20b">Test b</a></td><td></td></tr>
    <tr><td><a href="/proyecto/exoatmospheres/view.php?name=Outside%20b">Outside b</a></td><td></td></tr></tbody></table>'''
    def page(name):
        return (f'<h2><div class="col-md-3">{name}</div></h2><h3>Molecules</h3><table>'
                f'<tr><td><span class="label"><strong>H: </strong> Detection</span></td><td>Instrument</td>'
                f'<td><a href="https://example.org/{name}">Paper</a></td><td></td></tr></table>').encode()
    def retrieve(url, timeout):
        return BytesIO(summary if url == module.EXOATMOSPHERES_URL else page(parse_qs(urlparse(url).query)['name'][0]))
    monkeypatch.setattr(module, 'urlopen', retrieve)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path), '--exoatmospheres',
                                     '--exoatmospheres-report-planet', 'Test b',
                                     '--exoatmospheres-report-planet', 'Outside b'])
    module.main()
    queries = pd.read_csv(tmp_path / 'exoplanet_exoatmospheres_report_queries_20261126_120000.csv')
    assert queries['pl_name'].tolist() == ['Test b', 'Outside b']
    assert queries['matched_archive_planet'].tolist() == [True, False]
    assert queries['source_file'].nunique() == 2
    for row in queries.itertuples():
        assert (tmp_path / row.source_file).read_bytes() == page(row.pl_name)


def test_exoatmospheres_unknown_report_name_stops_before_detail_request(monkeypatch, tmp_path):
    pytest.importorskip('bs4')
    from io import BytesIO
    import pergamon.exoplanet_catalog as module

    summary = b'''<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead>
    <tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=Test%20b">Test b</a></td><td></td></tr></tbody></table>'''
    calls = []
    def retrieve(url, timeout):
        calls.append(url)
        assert url == module.EXOATMOSPHERES_URL
        return BytesIO(summary)
    monkeypatch.setattr(module, 'urlopen', retrieve)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path), '--exoatmospheres',
                                     '--exoatmospheres-report-planet', 'Unknown b'])
    with pytest.raises(SystemExit) as error:
        module.main()
    assert error.value.code == 2 and calls == [module.EXOATMOSPHERES_URL]
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize('arguments', [
    ['--exoatmospheres-report-planet', 'Test b'],
    ['--exoatmospheres', '--exoatmospheres-report-planet', 'Test b', '--exoatmospheres-report-planet', 'Test b'],
])
def test_exoatmospheres_report_invalid_options_fail_before_queries(monkeypatch, tmp_path, arguments):
    pytest.importorskip('bs4')
    import pergamon.exoplanet_catalog as module

    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: pytest.fail('Unexpected catalog query'))
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path), *arguments])
    with pytest.raises(SystemExit) as error:
        module.main()
    assert error.value.code == 2 and list(tmp_path.iterdir()) == []


def test_exoatmospheres_and_eaot_can_share_a_snapshot(monkeypatch, tmp_path):
    pytest.importorskip('bs4')
    from io import BytesIO
    import json
    import pergamon.exoplanet_catalog as module

    html = b'''<table class="stars-table"><thead><tr><th>Exoplanet</th><th>Molecules</th></tr></thead>
    <tbody><tr><td><a href="/proyecto/exoatmospheres/view.php?name=Test%20b">Test b</a></td><td>
    <span title="Upper limit">H2O</span></td></tr></tbody></table>'''
    columns = ['Planet_Name', 'Catalog_Name', *module.EAOT_COLUMNS]
    count = json.dumps({'data': [[1]]}).encode()
    page = json.dumps({'info': [{'name': name} for name in columns],
                       'data': [['Test b', 'nexsci', .067, .147, .397]]}).encode()
    def retrieve(url, timeout):
        return BytesIO(html if url == module.EXOATMOSPHERES_URL else count if '/count.json?' in url else page)
    monkeypatch.setattr(module, 'urlopen', retrieve)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path),
                                     '--eaot', '--exoatmospheres'])
    module.main()
    planets = pd.read_csv(tmp_path / 'exoplanet_planets_20261126_120000.csv').set_index('pl_name')
    assert planets.loc['Test b', 'exoatmospheres_listed_features'] == 1
    assert planets.loc['Test b', 'eaot_transmission_k_relative_snr'] == .397
    assert (tmp_path / 'exoatmospheres_table_20261126_120000.html').read_bytes() == html
    assert (tmp_path / 'eaot_nexsci_count_20261126_120000.json').read_bytes() == count
    assert (tmp_path / 'eaot_nexsci_response_20261126_120000.json').read_bytes() == page


def test_eaot_relative_observability_exact_join_preserves_absence():
    from pergamon.exoplanet_catalog import attach_eaot_observability

    planets = example_planets()
    eaot = pd.DataFrame({
        'Planet_Name': ['Test b', 'Outside b'], 'Catalog_Name': ['nexsci', 'nexsci'],
        'SNR_Emission_15_micron': [0.067, None], 'SNR_Emission_5_micron': [0.147, 0.],
        'SNR_Transmission_K_mag': [0.397, 1.],
    })
    planet_copy, eaot_copy = planets.copy(deep=True), eaot.copy(deep=True)
    result, records = attach_eaot_observability(planets, eaot, 'EAOT snapshot sha256:test')
    result = result.set_index('pl_name')
    assert result.loc['Test b', 'eaot_emission_1p5um_relative_snr'] == 0.067
    assert result.loc['Test b', 'eaot_emission_5um_relative_snr'] == 0.147
    assert result.loc['Test b', 'eaot_transmission_k_relative_snr'] == 0.397
    assert result.loc['Test b', 'eaot_source_reference'] == 'EAOT snapshot sha256:test'
    assert pd.isna(result.loc['Test c', 'eaot_transmission_k_relative_snr'])
    assert records['matched_archive_planet'].tolist() == [True, False]
    pd.testing.assert_frame_equal(planets, planet_copy)
    pd.testing.assert_frame_equal(eaot, eaot_copy)


def test_eaot_accepts_verified_nasa_planet_alias():
    import json
    from hashlib import sha256
    from pergamon.exoplanet_catalog import attach_eaot_observability

    original = 'OGLE-2016-BLG-1093 b'
    resolved = 'OGLE-2016-BLG-1093L b'
    planets = pd.DataFrame({'pl_name': [resolved]})
    eaot = pd.DataFrame({'Planet_Name': [original], 'Catalog_Name': ['nexsci'],
                         'SNR_Emission_15_micron': [0.1], 'SNR_Emission_5_micron': [0.2],
                         'SNR_Transmission_K_mag': [0.3]})
    response = json.dumps({'manifest': {'requested_name': original, 'resolved_name': resolved, 'lookup_status': 'OK'},
                           'system': {'objects': {'planet_set': {'planets': {
                               resolved: {'requested_object': 'True', 'alias_set': {'default_name': resolved}}
                           }}}}}).encode()
    result, records = attach_eaot_observability(planets, eaot, 'EAOT snapshot',
                                                nasa_alias_responses={original: response})
    assert result.loc[0, 'pl_name'] == resolved
    assert result.loc[0, 'eaot_transmission_k_relative_snr'] == .3
    assert records.loc[0, 'pl_name'] == original
    assert records.loc[0, 'archive_planet_name'] == resolved
    assert records.loc[0, 'match_method'] == 'nasa_resolver'
    assert records.loc[0, 'nasa_alias_sha256'] == sha256(response).hexdigest()


@pytest.mark.parametrize('direct_match', [False, True])
def test_eaot_rejects_competing_alias_matches(direct_match):
    import json
    from pergamon.exoplanet_catalog import attach_eaot_observability

    target = 'Test b'
    names = ['Alias b', target if direct_match else 'Other b']
    eaot = pd.DataFrame({'Planet_Name': names, 'Catalog_Name': ['nexsci'] * 2,
                         'SNR_Emission_15_micron': [1., 2.], 'SNR_Emission_5_micron': [1., 2.],
                         'SNR_Transmission_K_mag': [1., 2.]})
    def response(name):
        return json.dumps({'manifest': {'requested_name': name, 'resolved_name': target, 'lookup_status': 'OK'},
                           'system': {'objects': {'planet_set': {'planets': {
                               target: {'requested_object': 'True', 'alias_set': {'default_name': target}}
                           }}}}}).encode()
    aliases = {name: response(name) for name in names if name != target}
    result, records = attach_eaot_observability(pd.DataFrame({'pl_name': [target]}), eaot, 'source',
                                                nasa_alias_responses=aliases)
    assert records.loc[0, 'nasa_resolved_name'] == target
    if direct_match:
        assert records.loc[0, 'match_method'] == 'nasa_duplicate_exact'
        assert records.loc[1, 'match_method'] == 'exact'
        assert result.loc[0, 'eaot_transmission_k_relative_snr'] == 2.
    else:
        assert records['match_method'].tolist() == ['ambiguous', 'ambiguous']
        assert pd.isna(result.loc[0, 'eaot_transmission_k_relative_snr'])


def test_eaot_rejects_mismatched_alias_response():
    import json
    from pergamon.exoplanet_catalog import attach_eaot_observability

    eaot = pd.DataFrame({'Planet_Name': ['Alias b'], 'Catalog_Name': ['nexsci'],
                         'SNR_Emission_15_micron': [1.], 'SNR_Emission_5_micron': [1.],
                         'SNR_Transmission_K_mag': [1.]})
    payload = json.dumps({'manifest': {'requested_name': 'Wrong b', 'lookup_status': 'System Not Found'}}).encode()
    with pytest.raises(ValueError, match='does not match'):
        attach_eaot_observability(pd.DataFrame({'pl_name': ['Test b']}), eaot, 'source',
                                  nasa_alias_responses={'Alias b': payload})


@pytest.mark.parametrize('bad_value', [-1., np.inf, 'invalid', True])
def test_eaot_rejects_invalid_relative_snr(bad_value):
    from pergamon.exoplanet_catalog import attach_eaot_observability

    eaot = pd.DataFrame({'Planet_Name': ['Test b'], 'Catalog_Name': ['nexsci'],
                         'SNR_Emission_15_micron': [bad_value], 'SNR_Emission_5_micron': [0.],
                         'SNR_Transmission_K_mag': [None]})
    with pytest.raises(ValueError, match='finite and nonnegative'):
        attach_eaot_observability(example_planets(), eaot, 'source')


def test_eaot_snapshot_loads_count_checked_source_and_writes_raw_bytes(monkeypatch, tmp_path):
    from hashlib import sha256
    from io import BytesIO
    import json
    import pergamon.exoplanet_catalog as module

    columns = ['Planet_Name', 'Catalog_Name', *module.EAOT_COLUMNS]
    count = json.dumps({'data': [[2]]}).encode()
    payload = json.dumps({'info': [{'name': name} for name in columns], 'data': [
        ['Test b', 'nexsci', .067, .147, .397], ['Outside b', 'nexsci', None, 0., 1.],
    ]}).encode()
    calls = []
    def retrieve(url, timeout):
        calls.append(url)
        return BytesIO(count if '/count.json?' in url else payload)
    monkeypatch.setattr(module, 'urlopen', retrieve)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path), '--eaot'])
    module.main()
    result = pd.read_csv(tmp_path / 'exoplanet_planets_20261126_120000.csv').set_index('pl_name')
    source = pd.read_csv(tmp_path / 'exoplanet_eaot_observability_20261126_120000.csv')
    query = pd.read_csv(tmp_path / 'exoplanet_eaot_query_20261126_120000.csv').iloc[0]
    assert result.loc['Test b', 'eaot_transmission_k_relative_snr'] == .397
    assert pd.isna(result.loc['Test c', 'eaot_transmission_k_relative_snr'])
    assert source['matched_archive_planet'].tolist() == [True, False]
    assert sha256(payload).hexdigest() in result.loc['Test b', 'eaot_source_reference']
    assert query['page_sha256'] == sha256(payload).hexdigest()
    assert query['count_sha256'] == sha256(count).hexdigest()
    assert query['source_rows'] == 2 and query['matched_rows'] == 1
    assert query['count_url'] == calls[0] and query['page_url'] == calls[1]
    assert pd.notna(query['retrieved_at_utc'])
    assert (tmp_path / 'eaot_nexsci_count_20261126_120000.json').read_bytes() == count
    assert (tmp_path / 'eaot_nexsci_response_20261126_120000.json').read_bytes() == payload
    assert len(calls) == 2
    with pytest.raises(FileExistsError):
        module.main()


def test_eaot_cli_saves_verified_alias_response(monkeypatch, tmp_path):
    from hashlib import sha256
    from io import BytesIO
    import json
    import pergamon.exoplanet_catalog as module

    columns = ['Planet_Name', 'Catalog_Name', *module.EAOT_COLUMNS]
    count = json.dumps({'data': [[1]]}).encode()
    page = json.dumps({'info': [{'name': name} for name in columns],
                       'data': [['Alias b', 'nexsci', .1, .2, .3]]}).encode()
    alias = json.dumps({'manifest': {'requested_name': 'Alias b', 'resolved_name': 'Test b', 'lookup_status': 'OK'},
                        'system': {'objects': {'planet_set': {'planets': {
                            'Test b': {'requested_object': 'True', 'alias_set': {'default_name': 'Test b'}}
                        }}}}}).encode()
    def retrieve(url, timeout):
        if 'aliaslookup' in url:
            return BytesIO(alias)
        return BytesIO(count if '/count.json?' in url else page)
    monkeypatch.setattr(module, 'urlopen', retrieve)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120001')
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path),
                                     '--eaot', '--resolve-eaot-nasa-aliases'])
    module.main()
    result = pd.read_csv(tmp_path / 'exoplanet_planets_20261126_120001.csv').set_index('pl_name')
    query = pd.read_csv(tmp_path / 'exoplanet_eaot_nasa_alias_queries_20261126_120001.csv').iloc[0]
    assert result.loc['Test b', 'eaot_transmission_k_relative_snr'] == .3
    assert result.loc['Test b', 'eaot_source_name'] == 'Alias b'
    assert query['match_method'] == 'nasa_resolver'
    assert query['sha256'] == sha256(alias).hexdigest()
    assert (tmp_path / query['source_file']).read_bytes() == alias


def test_eaot_rejects_duplicate_planets_and_existing_output_columns():
    from pergamon.exoplanet_catalog import attach_eaot_observability

    eaot = pd.DataFrame({'Planet_Name': ['Test b'], 'Catalog_Name': ['nexsci'],
                         'SNR_Emission_15_micron': [.1], 'SNR_Emission_5_micron': [.2],
                         'SNR_Transmission_K_mag': [.3]})
    with pytest.raises(ValueError, match='unique planet names'):
        attach_eaot_observability(example_planets(), pd.concat([eaot, eaot]), 'source')
    planets = example_planets().assign(eaot_transmission_k_relative_snr=5.)
    with pytest.raises(ValueError, match='overwrite'):
        attach_eaot_observability(planets, eaot, 'source')


@pytest.mark.parametrize('count_value', [0, 3, 20001, True])
def test_eaot_rejects_count_mismatch_or_unsupported_size(monkeypatch, count_value):
    from io import BytesIO
    import json
    import pergamon.exoplanet_catalog as module

    columns = ['Planet_Name', 'Catalog_Name', *module.EAOT_COLUMNS]
    page = {'info': [{'name': name} for name in columns], 'data': [
        ['Test b', 'nexsci', .1, .2, .3], ['Test c', 'nexsci', .1, .2, .3],
    ]}
    monkeypatch.setattr(module, 'urlopen', lambda url, timeout: BytesIO(json.dumps(
        {'data': [[count_value]]} if '/count.json?' in url else page).encode()))
    with pytest.raises(ValueError, match='EAOT'):
        module.load_eaot_nexsci()


def test_mast_transmission_reader_preserves_measurements_and_source(monkeypatch):
    from hashlib import sha256
    from io import BytesIO
    from unittest.mock import Mock
    import pergamon.exoplanet_catalog as module
    from tdpy.serialization import sha256_bytes

    text = ("# Synthetic parser fixture, not observations\n"
            "# Wavelength (microns)  Delta Wavelength (microns)  (Rp/Rs)^2   (Rp/Rs)^2 +/-uncertainty\n"
            "1.5 0.05 -0.001 0.002\n1.2 0.04 0.02 0.003\n")
    payload = text.encode("utf-8")
    calls = []

    def read_source(url, timeout):
        calls.append((url, timeout))
        return BytesIO(payload)

    monkeypatch.setattr(module, "urlopen", read_source)
    assert module.sha256_bytes is sha256_bytes
    shared = Mock(wraps=sha256_bytes)
    monkeypatch.setattr(module, "sha256_bytes", shared)
    result = module.load_mast_transmission_spectrum("Test b", "published spectrum.txt")
    shared.assert_called_once_with(payload)
    np.testing.assert_array_equal(result.to_numpy(), [[1.5, 0.05, -0.001, 0.002], [1.2, 0.04, 0.02, 0.003]])
    assert list(result) == ["wavelength_um", "delta_wavelength_um", "transit_depth", "transit_depth_error"]
    assert calls == [("https://exo.mast.stsci.edu/api/v0.1/spectra/Test%20b/file/published%20spectrum.txt", 30)]
    assert result.attrs["source_text"] == text
    assert result.attrs["source_sha256"] == sha256(payload).hexdigest()
    assert result.attrs["source_header"].startswith("# Synthetic parser fixture")
    assert result.attrs["pl_name"] == "Test b"
    assert result.attrs["observation_id"] == "published spectrum.txt"
    assert result.attrs["source_url"] == calls[0][0]
    assert result.attrs["retrieved_at_utc"]


@pytest.mark.parametrize("verbosity", [None, "0", "1"])
def test_mast_transmission_reader_narrates_only_when_enabled(monkeypatch, capsys, verbosity):
    from io import BytesIO
    import pergamon.exoplanet_catalog as module

    if verbosity is None:
        monkeypatch.delenv("TDPY_VERBOSITY", raising=False)
    else:
        monkeypatch.setenv("TDPY_VERBOSITY", verbosity)
    text = "# Wavelength (microns) Delta Wavelength (microns) (Rp/Rs)^2 (Rp/Rs)^2 +/-uncertainty\n1 0.1 0.02 0.001"
    monkeypatch.setattr(module, "urlopen", lambda *args, **kwargs: BytesIO(text.encode()))
    result = module.load_mast_transmission_spectrum("Test b", "spectrum.txt")
    assert capsys.readouterr().out == (f"Reading from {result.attrs['source_url']}...\n" if verbosity == "1" else "")


@pytest.mark.parametrize("row", [
    "1 0.1 0.02", "1 0.1 0.02 0.001 5", "nan 0.1 0.02 0.001",
    "-1 0.1 0.02 0.001", "1 -0.1 0.02 0.001", "1 0.1 inf 0.001",
    "1 0.1 0.02 0", "1 0.1 0.02 -0.001", "1 0.1 invalid 0.001", "",
])
def test_mast_transmission_reader_rejects_malformed_values(monkeypatch, row):
    from io import BytesIO
    import pergamon.exoplanet_catalog as module

    header = "# Wavelength (microns) Delta Wavelength (microns) (Rp/Rs)^2 (Rp/Rs)^2 +/-uncertainty\n"
    monkeypatch.setattr(module, "urlopen", lambda *args, **kwargs: BytesIO((header + row).encode()))
    with pytest.raises(ValueError):
        module.load_mast_transmission_spectrum("Test b", "spectrum.txt")


@pytest.mark.parametrize("header", ["", "# Wavelength (nm) Flux Error", "# Wavelength (microns) Flux Error"])
def test_mast_transmission_reader_rejects_unestablished_units_and_columns(monkeypatch, header):
    from io import BytesIO
    import pergamon.exoplanet_catalog as module

    monkeypatch.setattr(module, "urlopen", lambda *args, **kwargs: BytesIO((header + "\n1 0.1 0.02 0.001").encode()))
    with pytest.raises(ValueError, match="header or units"):
        module.load_mast_transmission_spectrum("Test b", "spectrum.txt")


@pytest.mark.parametrize("field", ["planet_name", "observation_id"])
@pytest.mark.parametrize("value", [None, "", " \t", 12])
def test_mast_transmission_reader_validates_identifiers_before_download(monkeypatch, field, value):
    import pergamon.exoplanet_catalog as module

    def unexpected_request(*args, **kwargs):
        pytest.fail("Invalid identifiers reached the network")

    monkeypatch.setattr(module, "urlopen", unexpected_request)
    arguments = {"planet_name": "Test b", "observation_id": "spectrum.txt"}
    arguments[field] = value
    with pytest.raises(ValueError, match="nonempty strings"):
        module.load_mast_transmission_spectrum(**arguments)


@pytest.mark.parametrize("typefileplot", ["png", "pdf"])
@pytest.mark.parametrize("typeplotback", ["white", "dark"])
def test_transmission_plot_preserves_measurements_and_separates_source_legend(
    monkeypatch, tmp_path, typefileplot, typeplotback,
):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.colors import to_rgba
    from PIL import Image
    import pergamon.exoplanet_catalog as module

    spectrum = pd.DataFrame({
        "wavelength_um": [1.5, 0.5, 2.2], "transit_depth": [0.02, -0.001, 0.021],
        "transit_depth_error": [0.002, 0.001, 0.003],
    })
    spectrum.attrs["pl_name"] = "Synthetic layout fixture"
    original = spectrum.copy(deep=True)
    figures = []
    save = Figure.savefig

    def capture(figure, output, **kwargs):
        figures.append(figure)
        save(figure, output, **kwargs)

    monkeypatch.setattr(Figure, "savefig", capture)
    output = module.plot_mast_transmission_spectrum(
        spectrum, tmp_path / "spectrum", source_label="Explicit synthetic parser/layout fixture",
        typefileplot=typefileplot, typeplotback=typeplotback,
    )
    pd.testing.assert_frame_equal(spectrum, original)
    figure = figures[0]
    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    upper, lower = figure.axes
    assert upper.get_shared_x_axes().joined(upper, lower)
    assert upper.get_xscale() == lower.get_xscale() == "log"
    np.testing.assert_array_equal(upper.lines[0].get_xdata(), spectrum["wavelength_um"])
    np.testing.assert_array_equal(upper.lines[0].get_ydata(), spectrum["transit_depth"] * 1e6)
    np.testing.assert_array_equal(lower.lines[0].get_ydata(), spectrum["transit_depth_error"] * 1e6)
    assert upper.lines[0].get_linestyle() == "None"
    foreground = "white" if typeplotback == "dark" else "black"
    np.testing.assert_allclose(to_rgba(upper.lines[0].get_color()), to_rgba(foreground))
    for axis in figure.axes:
        assert not any(line.get_visible() for line in axis.get_xgridlines() + axis.get_ygridlines())
    segments = upper.collections[0].get_segments()
    for segment, wavelength, depth, error in zip(segments, spectrum["wavelength_um"],
                                               spectrum["transit_depth"], spectrum["transit_depth_error"]):
        np.testing.assert_allclose(segment, [[wavelength, (depth - error) * 1e6],
                                            [wavelength, (depth + error) * 1e6]])
    legend = upper.get_legend()
    assert legend.get_frame().get_alpha() == 1
    assert "synthetic" in legend.get_texts()[0].get_text()
    legend_box = legend.get_window_extent(canvas.get_renderer())
    assert not legend_box.overlaps(upper.get_window_extent())
    assert not legend_box.overlaps(upper._left_title.get_window_extent(canvas.get_renderer()))
    assert upper.get_ylabel().endswith("[ppm]")
    assert lower.get_xlabel().endswith("[micron]")
    if typefileplot == "png":
        with Image.open(output) as image:
            assert image.info["dpi"] == pytest.approx((300, 300), abs=0.01)
    else:
        assert output.read_bytes().startswith(b"%PDF-")


@pytest.mark.parametrize("column,value", [
    ("wavelength_um", 0), ("wavelength_um", np.nan),
    ("transit_depth", np.inf), ("transit_depth", 1 + 2j),
    ("transit_depth_error", 0), ("transit_depth_error", -0.01),
])
def test_transmission_plot_rejects_invalid_data_before_writing(tmp_path, column, value):
    import pergamon.exoplanet_catalog as module

    spectrum = pd.DataFrame({"wavelength_um": [1.0], "transit_depth": [0.02], "transit_depth_error": [0.001]})
    spectrum[column] = [value]
    with pytest.raises(ValueError, match="finite real"):
        module.plot_mast_transmission_spectrum(spectrum, tmp_path / "unused/figure", source_label="Synthetic fixture")
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("source_label", [None, "", " \t"])
def test_transmission_plot_requires_source_label(tmp_path, source_label):
    import pergamon.exoplanet_catalog as module

    with pytest.raises(ValueError, match="source_label"):
        module.plot_mast_transmission_spectrum(pd.DataFrame(), tmp_path / "unused/figure", source_label=source_label)
    assert list(tmp_path.iterdir()) == []


def test_transmission_plot_preserves_existing_output_and_rejects_unsupported_format(tmp_path):
    import pergamon.exoplanet_catalog as module

    spectrum = pd.DataFrame({"wavelength_um": [1.0], "transit_depth": [0.02], "transit_depth_error": [0.001]})
    output = tmp_path / "previous.png"
    output.write_bytes(b"preserved prior artifact")
    with pytest.raises(FileExistsError, match="Refusing to overwrite"):
        module.plot_mast_transmission_spectrum(spectrum, output, source_label="Synthetic fixture")
    with pytest.raises(ValueError, match="typefileplot"):
        module.plot_mast_transmission_spectrum(spectrum, tmp_path / "unused/figure", source_label="Synthetic fixture", typefileplot="svg")
    assert output.read_bytes() == b"preserved prior artifact"
    assert sorted(tmp_path.iterdir()) == [output]


def test_transmission_readme_links_source_cited_products():
    import re
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    readme = (root / "README.md").read_text()
    links = re.findall(r"\]\((examples/visuals/wasp39b_wakeford2018_transmission_uncertainty_[^)]+)\)", readme)
    assert len(links) == 2
    assert {Path(link).suffix for link in links} == {".png", ".pdf"}
    assert all((root / link).is_file() for link in links)
    assert "Wakeford et al. (2018)" in readme
    assert "load_mast_transmission_spectrum" in readme
    assert "plot_mast_transmission_spectrum" in readme


@pytest.mark.parametrize('include_aegis', [False, True])
def test_snapshot_command_reuses_shared_aegis_hash(monkeypatch, tmp_path, capsys, include_aegis):
    from hashlib import sha256
    from unittest.mock import Mock
    import pergamon.exoplanet_catalog as module
    from tdpy.paths import utc_second_timestamp
    from tdpy.serialization import file_sha256

    path = tmp_path / 'aegis.csv'
    data = b'pl_name,value\nTest b,1.2\n'
    print(f'Writing to {path}...')
    path.write_bytes(data)
    assert module.file_sha256 is file_sha256
    shared = Mock(wraps=file_sha256)
    monkeypatch.setattr(module, 'file_sha256', shared)
    assert module.utc_second_timestamp is utc_second_timestamp
    timestamp = Mock(wraps=utc_second_timestamp)
    monkeypatch.setattr(module, 'utc_second_timestamp', timestamp)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    build = Mock(return_value={'planets': pd.DataFrame({'pl_name': ['Test b']})})
    monkeypatch.setattr(module, 'build_exoplanet_catalogs', build)
    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    output = tmp_path / 'output'
    arguments = ['exoplanet_catalog', '--output-directory', str(output)]
    if include_aegis:
        arguments += ['--aegis-radio-predictions', str(path)]
    monkeypatch.setattr(sys, 'argv', arguments)
    capsys.readouterr()
    module.main()
    timestamp.assert_called_once_with()
    narration = capsys.readouterr().out
    if include_aegis:
        shared.assert_called_once_with(path)
        assert build.call_args.kwargs['aegis_radio_source_reference'] == f'{path.name} sha256:{sha256(data).hexdigest()}'
        assert narration.count(f'Reading from {path}...\n') == 2
        assert build.call_args.kwargs['aegis_radio_predictions'].loc[0, 'pl_name'] == 'Test b'
    else:
        shared.assert_not_called()
        assert build.call_args.kwargs['aegis_radio_source_reference'] is None
        assert build.call_args.kwargs['aegis_radio_predictions'] is None
    assert len(list(output.glob('exoplanet_planets_*.csv'))) == 1


def test_snapshot_command_retains_previous_outputs(monkeypatch, tmp_path):
    from unittest.mock import Mock
    import pergamon.exoplanet_catalog as module

    timestamp = Mock(return_value='20260930_000000')
    monkeypatch.setattr(module, 'utc_second_timestamp', timestamp)
    monkeypatch.setattr(module, "load_confirmed_exoplanets", lambda limit: example_planets())
    monkeypatch.setattr(sys, "argv", ["exoplanet_catalog", "--output-directory", str(tmp_path)])
    module.main()
    snapshots = sorted(tmp_path.glob("exoplanet_*.csv"))
    assert len(snapshots) == 4
    original = {path: path.read_bytes() for path in snapshots}
    planets = tmp_path / "exoplanet_planets_20260930_000000.csv"
    print(f"Reading from {planets}...")
    assert len(pd.read_csv(planets)) == len(example_planets())
    with pytest.raises(FileExistsError, match="already exists"):
        module.main()
    assert sorted(tmp_path.glob("exoplanet_*.csv")) == snapshots
    assert {path: path.read_bytes() for path in snapshots} == original
    assert timestamp.call_count == 2


def test_snapshot_fetches_selected_mast_spectra_with_provenance(monkeypatch, tmp_path):
    from hashlib import sha256
    from io import BytesIO
    from urllib.parse import quote
    import pergamon.exoplanet_catalog as module

    responses = {'Test b': b'{\r\n "filenames": ["one.txt", "two.txt"]\r\n}\r\n',
                 'Test c': b'{"filenames":[]}'}
    urls = {f'{module.MAST_SPECTRA_URL}/{quote(name, safe="")}/filelist/': payload
            for name, payload in responses.items()}
    calls = []

    def retrieve(url, timeout):
        calls.append(url)
        return BytesIO(urls[url])

    monkeypatch.setattr(module, 'urlopen', retrieve)
    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    supplied = tmp_path / 'supplied.csv'
    pd.DataFrame({'pl_name': ['Test b'], 'source': ['independent'], 'observation_id': ['third'],
                  'source_url': ['https://example.org/third']}).to_csv(supplied, index=False)
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path),
                                     '--atmosphere-observations', str(supplied),
                                     '--mast-spectrum-planet', 'Test b', '--mast-spectrum-planet', 'Test c'])
    module.main()
    observations = pd.read_csv(tmp_path / 'exoplanet_atmosphere_observations_20261126_120000.csv')
    planets = pd.read_csv(tmp_path / 'exoplanet_planets_20261126_120000.csv').set_index('pl_name')
    queries = pd.read_csv(tmp_path / 'exoplanet_mast_spectrum_queries_20261126_120000.csv').set_index('pl_name')
    assert calls == list(urls)
    assert observations['observation_id'].tolist() == ['third', 'one.txt', 'two.txt']
    assert observations['matched_archive_planet'].all()
    assert planets.loc['Test b', 'atmosphere_observation_count'] == 3
    assert pd.isna(planets.loc['Test c', 'atmosphere_observation_count'])
    assert pd.isna(planets.loc['Test d', 'atmosphere_observation_count'])
    assert queries['file_count'].to_dict() == {'Test b': 2, 'Test c': 0}
    for name, payload in responses.items():
        assert queries.loc[name, 'filelist_sha256'] == sha256(payload).hexdigest()
        assert queries.loc[name, 'filelist_json'].encode('utf-8') == payload
        assert queries.loc[name, 'filelist_url'] in urls
        assert pd.notna(queries.loc[name, 'retrieved_at_utc'])


def test_snapshot_mast_failure_creates_no_outputs(monkeypatch, tmp_path):
    import pergamon.exoplanet_catalog as module

    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    def fail(url, timeout):
        raise OSError('service unavailable')
    monkeypatch.setattr(module, 'urlopen', fail)
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path),
                                     '--mast-spectrum-planet', 'Test b'])
    with pytest.raises(OSError, match='service unavailable'):
        module.main()
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize('names', [['Test b', 'Test b'], ['Unknown b'], [' Test b'], ['']])
def test_snapshot_mast_rejects_bad_names_before_request(monkeypatch, tmp_path, names):
    import pergamon.exoplanet_catalog as module

    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'urlopen', lambda *args, **kwargs: pytest.fail('Unexpected MAST request'))
    arguments = ['exoplanet_catalog', '--output-directory', str(tmp_path)]
    for name in names:
        arguments.extend(['--mast-spectrum-planet', name])
    monkeypatch.setattr(sys, 'argv', arguments)
    with pytest.raises(SystemExit) as error:
        module.main()
    assert error.value.code == 2
    assert list(tmp_path.iterdir()) == []


def test_snapshot_rejects_dangling_output_symlink(monkeypatch, tmp_path):
    import pergamon.exoplanet_catalog as module

    monkeypatch.setattr(module, 'load_confirmed_exoplanets', lambda limit: example_planets())
    monkeypatch.setattr(module, 'utc_second_timestamp', lambda: '20261126_120000')
    output = tmp_path / 'exoplanet_planets_20261126_120000.csv'
    target = tmp_path / 'other-file'
    output.symlink_to(target.name)
    monkeypatch.setattr(sys, 'argv', ['exoplanet_catalog', '--output-directory', str(tmp_path)])
    with pytest.raises(FileExistsError, match='already exists'):
        module.main()
    assert output.is_symlink() and not target.exists()
    assert list(tmp_path.iterdir()) == [output]