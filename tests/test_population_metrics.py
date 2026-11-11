import numpy as np
from pergamon import catalogs
from pergamon import emission_spectroscopy as metrics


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
