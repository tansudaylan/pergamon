"""Confirmed-planet tables from the NASA Exoplanet Archive."""

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
from itertools import combinations
from io import StringIO
import json
from pathlib import Path
from urllib.parse import quote, urlencode, urljoin
from urllib.request import urlopen

import numpy as np
import pandas as pd
import astropy.units as u
from astropy.constants import G, c
from astropy.coordinates import SkyCoord
from ephesos.models import mutual_hill_separations
from scipy.integrate import trapezoid

from tdpy.spectral import photon_weighted_flux_jansky

from tdpy.astro import isotropic_flux_from_luminosity, magnitude_from_flux_ratio

from tdpy.astro import ab_reference_flux_jansky

from tdpy.dynamics import elliptical_axis_ratio
from tdpy.exoplanet import retr_radihill as _hill_radius_kernel
from tdpy.exoplanet import semimajor_axis_from_gravitational_parameter as _semimajor_axis_kernel

from tdpy.paths import utc_second_timestamp
from tdpy.serialization import file_sha256, sha256_bytes
from tdpy.statistics import finite_pair_mask, finite_values_mask, has_nonpositive_adjacent_difference, sum_of_products
from tdpy.verbosity import print
from .paths import get_data_path


TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
MAST_SPECTRA_URL = "https://exo.mast.stsci.edu/api/v0.1/spectra"
EAOT_URL = 'https://catalogs.mast.stsci.edu/api/v0.1/eaot'
EXOATMOSPHERES_URL = 'https://research.iac.es/proyecto/muscat/exoatm/table'
NASA_ALIAS_URL = 'https://exoplanetarchive.ipac.caltech.edu/cgi-bin/Lookup/nph-aliaslookup.py'
EAOT_COLUMNS = {
    'SNR_Emission_15_micron': 'eaot_emission_1p5um_relative_snr',
    'SNR_Emission_5_micron': 'eaot_emission_5um_relative_snr',
    'SNR_Transmission_K_mag': 'eaot_transmission_k_relative_snr',
}
PLANET_COLUMNS = (
    "pl_name", "hostname", "gaia_dr3_id", "ra", "dec", "glon", "glat",
    "sy_pnum", "discoverymethod", "pl_orbper", "pl_orbsmax", "pl_orbeccen",
    "pl_bmasse", "pl_bmassprov", "pl_masse", "pl_rade", "st_mass", "st_rad",
    "st_rotp", "st_lum", "pl_insol", "pl_ntranspec", "pl_nespec", "pl_ndispec",
    "pl_orbperlim", "pl_masselim", "pl_radelim", "st_masslim", "pl_orbeccenlim",
    "st_radlim", "st_rotplim",
)


def _measured_values(frame: pd.DataFrame, name: str, limit_name: str) -> pd.Series:
    """Use finite non-limit values while retaining the original archive columns."""

    values = pd.to_numeric(frame[name], errors="coerce")
    if limit_name in frame:
        values = values.where(pd.to_numeric(frame[limit_name], errors="coerce").eq(0))
    return values.where(np.isfinite(values))


def load_confirmed_exoplanets(limit: int | None = None) -> pd.DataFrame:
    """Read default published solutions from the NASA Exoplanet Archive PS table."""

    if limit is not None and (isinstance(limit, bool) or not isinstance(limit, int) or limit < 1):
        raise ValueError("limit must be a positive integer")
    prefix = f"top {limit} " if limit is not None else ""
    query = f"select {prefix}{','.join(PLANET_COLUMNS)} from ps where default_flag=1"
    url = f"{TAP_URL}?{urlencode({'query': query, 'format': 'csv'})}"
    print(f"Reading from {url}...")
    catalog = pd.read_csv(url, dtype={'gaia_dr3_id': 'string'})
    catalog["archive_source_url"] = url
    catalog["archive_retrieved_at_utc"] = datetime.now(timezone.utc).isoformat()
    return catalog


def _angular_momentum_deficit_fraction(eccentricity, inclination_degrees=0.0):
    """Evaluate the deficit without subtracting nearly equal values near circular coplanar orbits."""
    root = elliptical_axis_ratio(eccentricity)
    eccentricity_term = eccentricity**2 / (1 + root)
    return eccentricity_term + 2 * root * np.sin(np.deg2rad(inclination_degrees) / 2)**2


def enrich_exoplanets(planets: pd.DataFrame) -> pd.DataFrame:
    """Add measured-coordinate and true-mass orbital quantities to archive rows."""

    required = {"pl_name", "hostname", "ra", "dec", "pl_orbper", "pl_masse",
                "pl_rade", "st_mass", "pl_orbeccen"}
    missing = required - set(planets)
    if missing:
        raise ValueError(f"Missing archive columns: {sorted(missing)}")
    catalog = planets.copy()
    ra = pd.to_numeric(catalog["ra"], errors="coerce").to_numpy(dtype=float)
    dec = pd.to_numeric(catalog["dec"], errors="coerce").to_numpy(dtype=float)
    valid_position = finite_pair_mask(ra, dec) & (dec >= -90) & (dec <= 90)
    catalog["galactic_longitude_deg"] = np.nan
    catalog["galactic_latitude_deg"] = np.nan
    if valid_position.any():
        coordinates = SkyCoord(ra=ra[valid_position] * u.deg, dec=dec[valid_position] * u.deg)
        catalog.loc[valid_position, "galactic_longitude_deg"] = coordinates.galactic.l.deg
        catalog.loc[valid_position, "galactic_latitude_deg"] = coordinates.galactic.b.deg

    period = _measured_values(catalog, "pl_orbper", "pl_orbperlim").to_numpy(dtype=float) * u.day
    planet_mass = _measured_values(catalog, "pl_masse", "pl_masselim").to_numpy(dtype=float) * u.M_earth
    stellar_mass = _measured_values(catalog, "st_mass", "st_masslim").to_numpy(dtype=float) * u.M_sun
    radius = _measured_values(catalog, "pl_rade", "pl_radelim").to_numpy(dtype=float) * u.R_earth
    eccentricity = _measured_values(catalog, "pl_orbeccen", "pl_orbeccenlim").to_numpy(dtype=float)
    valid_orbit = (np.isfinite(period.value) & (period.value > 0)
                   & np.isfinite(planet_mass.value) & (planet_mass.value > 0)
                   & np.isfinite(stellar_mass.value) & (stellar_mass.value > 0))
    catalog["kepler_semimajor_axis_au"] = np.nan
    catalog["hill_radius_au"] = np.nan
    catalog["safronov_number"] = np.nan
    catalog["eccentricity_amd_lower_bound_kg_m2_s"] = np.nan
    if valid_orbit.any():
        orbit = _semimajor_axis_kernel(
            G * (stellar_mass[valid_orbit] + planet_mass[valid_orbit]), period[valid_orbit],
        )
        catalog.loc[valid_orbit, "kepler_semimajor_axis_au"] = orbit.to_value(u.au)
        catalog.loc[valid_orbit, "hill_radius_au"] = _hill_radius_kernel(
            orbit, planet_mass[valid_orbit], stellar_mass[valid_orbit],
        ).to_value(u.au)
        valid_radius = valid_orbit & np.isfinite(radius.value) & (radius.value > 0)
        catalog.loc[valid_radius, "safronov_number"] = (
            (catalog.loc[valid_radius, "kepler_semimajor_axis_au"].to_numpy() * u.au)
            / radius[valid_radius] * planet_mass[valid_radius] / stellar_mass[valid_radius]
        ).to_value(u.dimensionless_unscaled)
        valid_eccentricity = valid_orbit & np.isfinite(eccentricity) & (eccentricity >= 0) & (eccentricity < 1)
        if valid_eccentricity.any():
            semimajor_axis = catalog.loc[valid_eccentricity, "kepler_semimajor_axis_au"].to_numpy() * u.au
            angular_momentum = planet_mass[valid_eccentricity] * np.sqrt(
                G * stellar_mass[valid_eccentricity] * semimajor_axis
            )
            catalog.loc[valid_eccentricity, "eccentricity_amd_lower_bound_kg_m2_s"] = (
                angular_momentum * _angular_momentum_deficit_fraction(eccentricity[valid_eccentricity])
            ).to_value(u.kg * u.m**2 / u.s)
    catalog["has_inner_companion"] = pd.Series(pd.NA, index=catalog.index, dtype="boolean")
    catalog["has_outer_companion"] = pd.Series(pd.NA, index=catalog.index, dtype="boolean")
    if "sy_pnum" in catalog:
        for _, group in catalog.groupby("hostname"):
            periods = _measured_values(group, "pl_orbper", "pl_orbperlim")
            reported = pd.to_numeric(group["sy_pnum"], errors="coerce")
            valid = periods.notna() & (periods > 0)
            complete = (reported.notna().all() and reported.nunique() == 1
                        and reported.iloc[0] == len(group) and valid.all()
                        and periods.is_unique)
            for index in group.index[valid]:
                for direction, found in (("inner", (periods[valid] < periods[index]).any()),
                                         ("outer", (periods[valid] > periods[index]).any())):
                    if found or complete:
                        catalog.at[index, f"has_{direction}_companion"] = bool(found)
    return catalog


def add_rubin_host_magnitudes(catalog: pd.DataFrame, spectra: dict, passbands: dict,
                              *, throughput_reference: str) -> pd.DataFrame:
    """Integrate supplied host spectra through supplied Rubin bands in the AB system.

    Wavelengths are in Angstrom and spectral flux densities in erg/s/cm2/Angstrom.
    Missing hosts and bands not fully covered by a spectrum remain missing.
    Optional ``flux_error_lambda`` values are independent 1-sigma spectral
    errors in the same flux-density units on the original samples.
    Alternatively, ``flux_covariance_lambda`` supplies the covariance matrix
    of the original spectral samples in squared flux-density units. Supply at
    most one uncertainty representation per spectrum. First-order magnitude
    errors exclude throughput and calibration uncertainties.
    """
    if 'hostname' not in catalog:
        raise ValueError('Catalog needs a hostname column')
    if not isinstance(throughput_reference, str) or not throughput_reference.strip():
        raise ValueError('A nonblank throughput reference is required')
    if not passbands or any(band not in 'ugrizy' or len(band) != 1 for band in passbands):
        raise ValueError('Passbands must use Rubin band names u, g, r, i, z, or y')
    has_errors = any('flux_error_lambda' in spectrum or 'flux_covariance_lambda' in spectrum
                     for spectrum in spectra.values())
    output_columns = {f'host_rubin_{band}_ab_mag' for band in passbands}
    if has_errors:
        output_columns.update(f'host_rubin_{band}_ab_mag_error' for band in passbands)
    output_columns.update({'host_rubin_spectrum_source', 'host_rubin_throughput_source'})
    if output_columns.intersection(catalog.columns):
        raise ValueError('Catalog already contains Rubin host photometry columns')

    def samples(wavelength, values, label):
        if np.ma.is_masked(wavelength) or np.ma.is_masked(values) or np.iscomplexobj(wavelength) or np.iscomplexobj(values):
            raise ValueError(f'{label} must contain unmasked real values')
        wavelength = np.asarray(wavelength, dtype=float)
        values = np.asarray(values, dtype=float)
        if (wavelength.ndim != 1 or values.shape != wavelength.shape or wavelength.size < 2
                or not np.isfinite(wavelength).all() or not np.isfinite(values).all()
                or np.any(wavelength <= 0) or has_nonpositive_adjacent_difference(wavelength)):
            raise ValueError(f'{label} needs finite values on an increasing positive wavelength grid')
        return wavelength, values

    curves = {}
    for band, (wavelength, response) in passbands.items():
        wavelength, response = samples(wavelength, response, 'Passband')
        if np.any(response < 0) or not np.any(response > 0):
            raise ValueError('Passband response must be nonnegative and nonzero')
        active = np.flatnonzero(response > 0)
        start = max(active[0] - 1, 0)
        stop = min(active[-1] + 2, wavelength.size)
        curves[band] = wavelength[start:stop], response[start:stop]

    results = {}
    for hostname, spectrum in spectra.items():
        reference = spectrum['source_reference']
        if not isinstance(reference, str) or not reference.strip():
            raise ValueError('Each spectrum needs a nonblank source reference')
        wavelength, flux = samples(spectrum['wavelength_angstrom'], spectrum['flux_lambda'], 'Spectrum')
        error = None
        covariance_factor = None
        if 'flux_error_lambda' in spectrum and 'flux_covariance_lambda' in spectrum:
            raise ValueError('Specify either spectrum uncertainty or covariance, not both')
        if 'flux_error_lambda' in spectrum:
            _, error = samples(wavelength, spectrum['flux_error_lambda'], 'Spectrum uncertainty')
            if np.any(error < 0):
                raise ValueError('Spectrum uncertainty must be nonnegative')
        if 'flux_covariance_lambda' in spectrum:
            covariance = spectrum['flux_covariance_lambda']
            if np.ma.is_masked(covariance) or np.iscomplexobj(covariance):
                raise ValueError('Spectrum covariance must be unmasked and real')
            try:
                covariance = np.asarray(covariance, dtype=float)
            except (TypeError, ValueError) as exception:
                raise ValueError('Spectrum covariance must be numeric') from exception
            if covariance.shape != (wavelength.size, wavelength.size) or not np.isfinite(covariance).all():
                raise ValueError('Spectrum covariance must be finite and match the spectral samples')
            if np.any(np.diag(covariance) < 0):
                raise ValueError('Spectrum covariance must have nonnegative variances')
            scale = np.max(np.abs(covariance))
            normalized = covariance / scale if scale else covariance
            if not np.allclose(normalized, normalized.T, rtol=1e-12, atol=1e-14):
                raise ValueError('Spectrum covariance must be symmetric')
            eigenvalues, eigenvectors = np.linalg.eigh((normalized + normalized.T) / 2.)
            if np.min(eigenvalues) < -10. * np.finfo(float).eps * wavelength.size:
                raise ValueError('Spectrum covariance must be positive semidefinite')
            covariance_factor = (np.sqrt(scale), np.sqrt(np.maximum(eigenvalues, 0.)), eigenvectors)
        magnitudes = {}
        errors = {}
        for band, (band_wave, response) in curves.items():
            if wavelength[0] > band_wave[0] or wavelength[-1] < band_wave[-1]:
                continue
            grid = np.union1d(band_wave, wavelength[(wavelength >= band_wave[0]) & (wavelength <= band_wave[-1])])
            throughput = np.interp(grid, band_wave, response)
            flux_grid = np.interp(grid, wavelength, flux)
            mean_fnu = photon_weighted_flux_jansky(grid, flux_grid, throughput, conversion_order='integral')
            if not np.isfinite(mean_fnu) or mean_fnu <= 0:
                raise ValueError('Integrated band flux must be finite and positive')
            magnitudes[band] = magnitude_from_flux_ratio(mean_fnu, float(ab_reference_flux_jansky()))
            if error is not None or covariance_factor is not None:
                widths = np.diff(grid)
                quadrature = np.zeros(grid.size)
                quadrature[:-1] += 0.5 * widths
                quadrature[1:] += 0.5 * widths
                grid_weights = quadrature * throughput * grid
                right = np.clip(np.searchsorted(wavelength, grid, side='right'), 1, wavelength.size - 1)
                left = right - 1
                fraction = (grid - wavelength[left]) / (wavelength[right] - wavelength[left])
                weights = np.zeros(wavelength.size)
                np.add.at(weights, left, grid_weights * (1. - fraction))
                np.add.at(weights, right, grid_weights * fraction)
                with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
                    numerator = sum_of_products(grid_weights, flux_grid)
                    if error is not None:
                        sigma_numerator = np.hypot.reduce(weights * error)
                    else:
                        scale, eigenvalues, eigenvectors = covariance_factor
                        sigma_numerator = scale * np.hypot.reduce(eigenvalues * (eigenvectors.T @ weights))
                    magnitude_error = (2.5 / np.log(10.)) * sigma_numerator / numerator
                if not np.isfinite(magnitude_error):
                    raise ValueError('Integrated band uncertainty must be finite')
                errors[band] = magnitude_error
        results[hostname] = (reference, magnitudes, errors)

    result = catalog.copy()
    for band in curves:
        result[f'host_rubin_{band}_ab_mag'] = result['hostname'].map(
            {hostname: values[1].get(band, np.nan) for hostname, values in results.items()})
        if has_errors:
            result[f'host_rubin_{band}_ab_mag_error'] = result['hostname'].map(
                {hostname: values[2].get(band, np.nan) for hostname, values in results.items()})
    result['host_rubin_spectrum_source'] = result['hostname'].map(
        {hostname: values[0] for hostname, values in results.items()})
    result['host_rubin_throughput_source'] = result['hostname'].map(
        {hostname: throughput_reference for hostname in results})
    return result


def add_measured_host_features(catalog: pd.DataFrame, measurements: pd.DataFrame) -> pd.DataFrame:
    """Attach published host measurements and calculate dependent planet features."""

    required = {"hostname", "source_reference"}
    if not required.issubset(measurements) or measurements["hostname"].isna().any():
        raise ValueError("Host measurements need hostname and source_reference")
    if (measurements["hostname"].duplicated().any()
            or measurements["source_reference"].isna().any()
            or measurements["source_reference"].astype("string").str.strip().eq("").any()):
        raise ValueError("Host measurements need unique names and nonblank source references")
    allowed = {"host_xuv_luminosity_erg_s", "host_convective_turnover_days",
               "host_alfven_radius_stellar_radii", "host_flare_rate_per_day"}
    if not set(measurements).issubset(required | allowed):
        raise ValueError("Unsupported host measurement columns")
    output_columns = {'host_source_reference'} | (allowed & set(measurements.columns))
    if 'host_xuv_luminosity_erg_s' in measurements:
        output_columns.add('xuv_flux_erg_s_cm2')
    if 'host_convective_turnover_days' in measurements and 'st_rotp' in catalog:
        output_columns.add('host_rossby_number')
    if 'host_alfven_radius_stellar_radii' in measurements and 'st_rad' in catalog:
        output_columns.add('host_alfven_radius_au')
    collisions = output_columns.intersection(catalog.columns)
    if collisions:
        raise ValueError(f'Host feature columns already exist: {sorted(collisions)}')
    result = catalog.merge(measurements.rename(columns={"source_reference": "host_source_reference"}),
                           on="hostname", how="left", validate="many_to_one")
    axis = pd.to_numeric(result["kepler_semimajor_axis_au"], errors="coerce").to_numpy(dtype=float)
    if "host_xuv_luminosity_erg_s" in result:
        luminosity = pd.to_numeric(result["host_xuv_luminosity_erg_s"], errors="coerce").to_numpy(dtype=float)
        valid = finite_pair_mask(luminosity, axis) & (luminosity >= 0) & (axis > 0)
        result["xuv_flux_erg_s_cm2"] = np.nan
        result.loc[valid, "xuv_flux_erg_s_cm2"] = isotropic_flux_from_luminosity(
            luminosity[valid] * u.erg / u.s, axis[valid] * u.au
        ).to_value(u.erg / (u.s * u.cm**2))
    if "host_convective_turnover_days" in result and "st_rotp" in result:
        turnover = pd.to_numeric(result["host_convective_turnover_days"], errors="coerce")
        rotation = _measured_values(result, "st_rotp", "st_rotplim")
        result["host_rossby_number"] = (rotation / turnover).where(
            (turnover > 0) & (rotation > 0) & finite_pair_mask(turnover, rotation))
    if "host_alfven_radius_stellar_radii" in result and "st_rad" in result:
        alfven = pd.to_numeric(result["host_alfven_radius_stellar_radii"], errors="coerce")
        radius = _measured_values(result, "st_rad", "st_radlim")
        result["host_alfven_radius_au"] = (
            (alfven * radius).where((alfven > 0) & (radius > 0)
                                    & finite_pair_mask(alfven, radius)).to_numpy() * u.R_sun
        ).to_value(u.au)
    return result


def add_wright2018_rossby(catalog: pd.DataFrame, main_sequence_hosts: pd.DataFrame) -> pd.DataFrame:
    """Estimate turnover times and Rossby numbers for explicitly classified main-sequence hosts."""

    required = {'hostname', 'st_mass', 'st_masslim', 'st_rotp', 'st_rotplim'}
    if not required.issubset(catalog):
        raise ValueError(f'Wright estimates require catalog columns: {sorted(required - set(catalog))}')
    if len(main_sequence_hosts.columns) != 2 or set(main_sequence_hosts.columns) != {'hostname', 'source_reference'}:
        raise ValueError('Main-sequence hosts require hostname and source_reference')
    if (main_sequence_hosts['hostname'].duplicated().any()
            or any(not isinstance(value, str) or not value.strip()
                   for name in ('hostname', 'source_reference') for value in main_sequence_hosts[name])):
        raise ValueError('Main-sequence hosts require unique names and nonblank source references')
    output_columns = {'host_main_sequence_source_reference', 'host_turnover_wright2018_days',
                      'host_rossby_wright2018'}
    if output_columns.intersection(catalog.columns):
        raise ValueError('Wright estimate columns already exist')

    result = catalog.copy()
    references = main_sequence_hosts.set_index('hostname')['source_reference']
    result['host_main_sequence_source_reference'] = result['hostname'].map(references)
    mass = _measured_values(result, 'st_mass', 'st_masslim')
    rotation = _measured_values(result, 'st_rotp', 'st_rotplim')
    valid_mass = result['host_main_sequence_source_reference'].notna() & mass.gt(.08) & mass.lt(1.36)
    turnover = pd.Series(np.nan, index=result.index, dtype=float)
    turnover.loc[valid_mass] = np.power(10., 2.33 - 1.50 * mass[valid_mass] + .31 * mass[valid_mass]**2)
    result['host_turnover_wright2018_days'] = turnover
    result['host_rossby_wright2018'] = (rotation / turnover).where(valid_mass & rotation.gt(0))
    return result


def add_energy_limited_loss_timescale(catalog: pd.DataFrame,
                                      parameters: pd.DataFrame) -> pd.DataFrame:
    """Estimate an envelope loss time only from sourced, explicit model inputs."""

    required_parameters = {
        "pl_name", "envelope_mass_fraction", "xuv_radius_ratio", "heating_efficiency",
        "roche_lobe_correction", "source_reference",
    }
    required_catalog = {"pl_name", "pl_masse", "pl_rade"}
    if not required_catalog.issubset(catalog):
        raise ValueError(f"Atmospheric loss requires catalog columns: {sorted(required_catalog - set(catalog))}")
    if not required_parameters.issubset(parameters):
        raise ValueError(f"Atmospheric loss parameters require: {sorted(required_parameters)}")
    if not set(parameters).issubset(required_parameters):
        raise ValueError("Unsupported atmospheric loss parameter columns")
    if (parameters["pl_name"].isna().any() or parameters["pl_name"].duplicated().any()
            or parameters["source_reference"].isna().any()
            or parameters["source_reference"].astype("string").str.strip().eq("").any()):
        raise ValueError("Atmospheric loss parameters require unique planet names and nonblank references")

    parameters = parameters.copy()
    for name in ("envelope_mass_fraction", "xuv_radius_ratio", "heating_efficiency",
                 "roche_lobe_correction"):
        parameters[name] = pd.to_numeric(parameters[name], errors="coerce")
    values = parameters[["envelope_mass_fraction", "xuv_radius_ratio",
                         "heating_efficiency", "roche_lobe_correction"]].to_numpy(dtype=float)
    valid_parameters = (np.isfinite(values).all(axis=1)
                        & (values[:, 0] > 0) & (values[:, 0] <= 1)
                        & (values[:, 1] > 0)
                        & (values[:, 2] > 0) & (values[:, 2] <= 1)
                        & (values[:, 3] > 0) & (values[:, 3] <= 1))
    if not valid_parameters.all():
        raise ValueError("Atmospheric loss inputs must be finite and within their physical ranges")

    parameter_columns = required_parameters - {"pl_name", "source_reference"}
    if ("atmospheric_loss_source_reference" in catalog
            or "energy_limited_atmosphere_loss_timescale_gyr" in catalog
            or parameter_columns.intersection(catalog.columns)):
        raise ValueError("Catalog already contains atmospheric loss inputs or outputs")
    result = catalog.merge(
        parameters.rename(columns={"source_reference": "atmospheric_loss_source_reference"}),
        on="pl_name", how="left", validate="many_to_one",
    )
    output = "energy_limited_atmosphere_loss_timescale_gyr"
    result[output] = np.nan
    mass = _measured_values(result, "pl_masse", "pl_masselim").to_numpy(dtype=float)
    radius = _measured_values(result, "pl_rade", "pl_radelim").to_numpy(dtype=float)
    flux = pd.to_numeric(result.get("xuv_flux_erg_s_cm2", pd.Series(np.nan, index=result.index)),
                         errors="coerce").to_numpy(dtype=float)
    envelope = pd.to_numeric(result["envelope_mass_fraction"], errors="coerce").to_numpy(dtype=float)
    xuv_ratio = pd.to_numeric(result["xuv_radius_ratio"], errors="coerce").to_numpy(dtype=float)
    efficiency = pd.to_numeric(result["heating_efficiency"], errors="coerce").to_numpy(dtype=float)
    roche = pd.to_numeric(result["roche_lobe_correction"], errors="coerce").to_numpy(dtype=float)
    has_parameters = finite_values_mask(envelope, xuv_ratio, efficiency, roche)
    valid_planets = (has_parameters & finite_values_mask(mass, radius, flux)
                     & (mass > 0) & (radius > 0) & (flux >= 0))
    zero_flux = valid_planets & (flux == 0)
    result.loc[zero_flux, output] = np.inf
    positive_flux = valid_planets & (flux > 0)
    if positive_flux.any():
        planet_mass = mass[positive_flux] * u.M_earth
        planet_radius = radius[positive_flux] * u.R_earth
        xuv_radius = planet_radius * xuv_ratio[positive_flux]
        xuv_flux = flux[positive_flux] * u.erg / (u.s * u.cm**2)
        mass_loss_rate = (efficiency[positive_flux] * np.pi * xuv_radius**2 * xuv_flux
                          * planet_radius / (G * planet_mass * roche[positive_flux]))
        result.loc[positive_flux, output] = (
            envelope[positive_flux] * planet_mass / mass_loss_rate
        ).to_value(u.Gyr)
    return result


def add_aegis_radio_predictions(catalog: pd.DataFrame, predictions: pd.DataFrame,
                                source_reference: str) -> pd.DataFrame:
    """Join source-identified Aegis radio predictions by exact planet name."""

    required_catalog = {"pl_name"}
    required_predictions = {"Name", "Max. Frequency [MHz]", "Max. Flux Density [Jy]"}
    if not required_catalog.issubset(catalog):
        raise ValueError("Radio predictions require the planet-name catalog column")
    if not required_predictions.issubset(predictions):
        raise ValueError(f"Aegis predictions require: {sorted(required_predictions)}")
    if (catalog["pl_name"].isna().any() or catalog["pl_name"].duplicated().any()
            or not predictions["Name"].map(
                lambda name: isinstance(name, str) and bool(name.strip())
            ).all()
            or predictions["Name"].duplicated().any()):
        raise ValueError("Catalog and Aegis target names must be known, nonblank, and unique")
    if (not isinstance(source_reference, str) or not source_reference.strip()):
        raise ValueError("Aegis predictions require a nonblank source reference")
    unmatched = ~predictions["Name"].isin(catalog["pl_name"])
    if unmatched.any():
        raise ValueError(f"Aegis predictions have {int(unmatched.sum())} names absent from the planet catalog")

    columns = {
        "Max. Frequency [MHz]": "aegis_max_frequency_mhz",
        "Max. Flux Density [Jy]": "aegis_max_flux_density_jy",
        "Max. Frequency Lower Uncertainty [MHz]": "aegis_max_frequency_lower_uncertainty_mhz",
        "Max. Frequency Upper Uncertainty [MHz]": "aegis_max_frequency_upper_uncertainty_mhz",
        "Max. Flux Density Lower Uncertainty [Jy]": "aegis_max_flux_density_lower_uncertainty_jy",
        "Max. Flux Density Upper Uncertainty [Jy]": "aegis_max_flux_density_upper_uncertainty_jy",
    }
    mapping = {source: target for source, target in columns.items() if source in predictions}
    output_columns = set(mapping.values()) | {"aegis_prediction_source_reference"}
    if output_columns.intersection(catalog.columns):
        raise ValueError("Catalog already contains Aegis prediction columns")
    selected = predictions[["Name", *mapping]].copy()
    selected.rename(columns={"Name": "pl_name", **mapping}, inplace=True)
    for column in mapping.values():
        raw = selected[column]
        values = pd.to_numeric(raw, errors="coerce")
        numeric = values.to_numpy(dtype=float)
        if column in {"aegis_max_frequency_mhz", "aegis_max_flux_density_jy"}:
            if not np.isfinite(numeric).all() or np.any(numeric <= 0):
                raise ValueError("Aegis frequency and flux predictions must be finite and positive")
        elif (np.isinf(numeric).any() or (values.notna() & values.lt(0)).any()
              or (raw.notna() & ~raw.map(lambda value: isinstance(value, str) and not value.strip())
                  & values.isna()).any()):
            raise ValueError("Aegis uncertainty values must be finite and nonnegative")
        selected[column] = values
    selected["aegis_prediction_source_reference"] = source_reference
    return catalog.merge(selected, on="pl_name", how="left", validate="one_to_one")


def add_measured_orbit_orientation(catalog: pd.DataFrame, measurements: pd.DataFrame) -> pd.DataFrame:
    """Calculate full angular-momentum deficit from measured invariant-plane tilts."""

    required = {"pl_name", "inclination_invariable_plane_deg", "source_reference"}
    if not required.issubset(measurements) or measurements["pl_name"].duplicated().any():
        raise ValueError("Orbital orientations need unique planet names, tilts, and source references")
    if (measurements[list(required)].isna().any().any()
            or measurements["source_reference"].astype("string").str.strip().eq("").any()):
        raise ValueError("Orbital orientation measurements must include provenance")
    result = catalog.merge(
        measurements[list(required)].rename(columns={"source_reference": "orientation_source_reference"}),
        on="pl_name", how="left", validate="one_to_one",
    )
    inclination = pd.to_numeric(result["inclination_invariable_plane_deg"], errors="coerce").to_numpy(dtype=float)
    eccentricity = _measured_values(result, "pl_orbeccen", "pl_orbeccenlim").to_numpy(dtype=float)
    semimajor = pd.to_numeric(result["kepler_semimajor_axis_au"], errors="coerce").to_numpy(dtype=float)
    mass = _measured_values(result, "pl_masse", "pl_masselim").to_numpy(dtype=float)
    stellar_mass = _measured_values(result, "st_mass", "st_masslim").to_numpy(dtype=float)
    valid = (finite_values_mask(inclination, eccentricity, semimajor, mass, stellar_mass)
             & (inclination >= 0) & (inclination <= 180)
             & (eccentricity >= 0) & (eccentricity < 1)
             & (semimajor > 0) & (mass > 0) & (stellar_mass > 0))
    result["angular_momentum_deficit_kg_m2_s"] = np.nan
    if valid.any():
        angular_momentum = mass[valid] * u.M_earth * np.sqrt(
            G * stellar_mass[valid] * u.M_sun * semimajor[valid] * u.au
        )
        result.loc[valid, "angular_momentum_deficit_kg_m2_s"] = (
            angular_momentum * _angular_momentum_deficit_fraction(eccentricity[valid], inclination[valid])
        ).to_value(u.kg * u.m**2 / u.s)
    return result


def parse_exoatmospheres_table(payload: bytes):
    """Extract IAC's listed feature labels and statuses without adjudicating claims."""
    from bs4 import BeautifulSoup

    soup = BeautifulSoup(payload, 'html.parser')
    tables = soup.select('table.stars-table')
    if len(tables) != 1:
        raise ValueError('ExoAtmospheres table is absent or ambiguous')
    table = tables[0]
    headings = [cell.get_text(' ', strip=True) for cell in table.select('thead th')]
    if headings.count('Exoplanet') != 1 or headings.count('Molecules') != 1:
        raise ValueError('ExoAtmospheres table headings have changed')
    name_index, feature_index = headings.index('Exoplanet'), headings.index('Molecules')
    bodies = table.select('tbody')
    if len(bodies) != 1:
        raise ValueError('ExoAtmospheres table body is absent or ambiguous')
    rows = bodies[0].find_all('tr', recursive=False)
    if not rows:
        raise ValueError('ExoAtmospheres table has no planet rows')
    planets, entries = [], []
    for row in rows:
        cells = row.find_all('td', recursive=False)
        if len(cells) != len(headings):
            raise ValueError('ExoAtmospheres table row has unexpected columns')
        link = cells[name_index].find('a', href=True)
        if link is None or not link['href'].startswith('/proyecto/exoatmospheres/view.php?'):
            raise ValueError('ExoAtmospheres planet reference is invalid')
        name, url = link.get_text(' ', strip=True), urljoin(EXOATMOSPHERES_URL, link['href'])
        if not name:
            raise ValueError('ExoAtmospheres planet name is empty')
        features = cells[feature_index].find_all('span')
        aliases = [div.get_text(' ', strip=True) for div in cells[name_index].find_all('div', recursive=False)
                   if ''.join(div.get('style', '').split()).lower() == 'display:none' and div.get_text(' ', strip=True)]
        planets.append({'pl_name': name, 'exoatmospheres_planet_url': url,
                        'exoatmospheres_listed_features': len(features),
                        'exoatmospheres_aliases': json.dumps(aliases, ensure_ascii=False)})
        for feature in features:
            label, status = feature.get_text(' ', strip=True), feature.get('title', '')
            if not label or status not in ('Detection', 'Upper limit', 'No detection', 'Theoretical prediction', ''):
                raise ValueError('ExoAtmospheres feature or status is unsupported')
            entries.append({'pl_name': name, 'feature': label, 'reported_status': status,
                            'exoatmospheres_planet_url': url})
    summary = pd.DataFrame(planets)
    if summary['pl_name'].duplicated().any():
        raise ValueError('ExoAtmospheres planet names are duplicated')
    return summary, pd.DataFrame(entries, columns=('pl_name', 'feature', 'reported_status', 'exoatmospheres_planet_url'))


def load_exoatmospheres_table():
    """Retrieve the IAC table and retain its exact HTML and retrieval metadata."""
    print(f'Reading from {EXOATMOSPHERES_URL}...')
    with urlopen(EXOATMOSPHERES_URL, timeout=60) as response:
        payload = response.read()
    summary, entries = parse_exoatmospheres_table(payload)
    return summary, entries, {
        'url': EXOATMOSPHERES_URL, 'sha256': sha256_bytes(payload),
        'retrieved_at_utc': datetime.now(timezone.utc).isoformat(), 'payload': payload,
    }


def parse_exoatmospheres_reports(payload: bytes, planet_name: str) -> pd.DataFrame:
    """Extract source-listed molecular reports and their individual reference links."""
    from bs4 import BeautifulSoup, NavigableString, Tag

    if not isinstance(planet_name, str) or not planet_name.strip():
        raise ValueError('ExoAtmospheres planet name must be nonempty')
    soup = BeautifulSoup(payload, 'html.parser')
    headings = soup.select('h2 > div.col-md-3')
    if len(headings) != 1:
        raise ValueError('ExoAtmospheres target heading is absent or ambiguous')
    name = ''.join(str(node) for node in headings[0].contents if isinstance(node, NavigableString)).strip()
    if name != planet_name:
        raise ValueError('ExoAtmospheres returned a different planet')
    sections = [heading for heading in soup.find_all('h3') if heading.get_text(' ', strip=True) == 'Molecules']
    if len(sections) != 1:
        raise ValueError('ExoAtmospheres molecular report section is absent or ambiguous')
    table = sections[0].find_next_sibling('table')
    if table is None:
        raise ValueError('ExoAtmospheres molecular report table is absent')
    records = []
    for row in table.find_all('tr', recursive=False):
        cells = row.find_all('td', recursive=False)
        if len(cells) != 4:
            raise ValueError('ExoAtmospheres report row has unexpected columns')
        reference = cells[2].find('a', href=True)
        if reference is None or not reference.get_text(' ', strip=True):
            raise ValueError('ExoAtmospheres report reference is absent')
        base = {'pl_name': planet_name, 'instrument': cells[1].get_text(' ', strip=True),
                'reference_title': reference.get_text(' ', strip=True), 'reference_url': reference['href'],
                'reference_text': cells[2].get_text(' ', strip=True), 'source_note': cells[3].get_text(' ', strip=True)}
        features = cells[0].select('span.label')
        if not features:
            records.append({**base, 'feature': '', 'reported_status': ''})
        for feature in features:
            label = feature.find('strong')
            if label is None or not label.get_text(' ', strip=True).endswith(':'):
                raise ValueError('ExoAtmospheres report feature is malformed')
            status = ''.join(node.get_text(' ', strip=True) if isinstance(node, Tag) else str(node)
                             for node in label.next_siblings).strip()
            records.append({**base, 'feature': label.get_text(' ', strip=True).removesuffix(':').strip(),
                            'reported_status': status})
    return pd.DataFrame(records, columns=('pl_name', 'feature', 'reported_status', 'instrument',
                                          'reference_title', 'reference_url', 'reference_text', 'source_note'))


def load_exoatmospheres_reports(planet_name: str):
    """Retrieve one IAC planet page and retain the original HTML and provenance."""
    if not isinstance(planet_name, str) or not planet_name.strip():
        raise ValueError('ExoAtmospheres planet name must be nonempty')
    url = f'https://research.iac.es/proyecto/muscat/exoplanets/view?{urlencode({"name": planet_name})}'
    print(f'Reading from {url}...')
    with urlopen(url, timeout=60) as response:
        payload = response.read()
    reports = parse_exoatmospheres_reports(payload, planet_name)
    return reports, {'pl_name': planet_name, 'url': url, 'sha256': sha256_bytes(payload),
                     'retrieved_at_utc': datetime.now(timezone.utc).isoformat(), 'payload': payload}


def parse_nasa_planet_alias(payload: bytes, requested_name: str):
    """Resolve a requested planet only when NASA identifies that planet explicitly."""
    if not isinstance(requested_name, str) or not requested_name.strip():
        raise ValueError('NASA alias request must name an object')
    data = json.loads(payload)
    manifest = data.get('manifest') if isinstance(data, dict) else None
    if not isinstance(manifest, dict) or manifest.get('requested_name') != requested_name:
        raise ValueError('NASA alias response does not match the request')
    status = manifest.get('lookup_status')
    if status == 'System Not Found':
        return None, 'system_not_found'
    if status != 'OK':
        raise ValueError('NASA alias lookup returned an unsupported status')
    system = data.get('system')
    objects = system.get('objects') if isinstance(system, dict) else None
    planet_set = objects.get('planet_set') if isinstance(objects, dict) else None
    planets = planet_set.get('planets') if isinstance(planet_set, dict) else None
    if not isinstance(planets, dict):
        raise ValueError('NASA alias response lacks a planet set')
    requested = []
    for key, planet in planets.items():
        if not isinstance(planet, dict):
            raise ValueError('NASA alias planet marker is invalid')
        marker = planet.get('requested_object')
        if marker is not None and type(marker) is not bool and marker not in ('True', 'False'):
            raise ValueError('NASA alias planet marker is invalid')
        if marker is True or marker == 'True':
            aliases = planet.get('alias_set')
            if not isinstance(aliases, dict) or aliases.get('default_name') != key:
                raise ValueError('NASA alias planet identity is inconsistent')
            requested.append(key)
    if not requested:
        return None, 'not_planet'
    if len(requested) != 1 or requested[0] != manifest.get('resolved_name'):
        raise ValueError('NASA alias response identifies ambiguous planets')
    return requested[0], 'planet'


def load_nasa_planet_alias(requested_name: str):
    """Retrieve an alias response and retain the original bytes and provenance."""
    url = f'{NASA_ALIAS_URL}?{urlencode({"objname": requested_name})}'
    print(f'Reading from {url}...')
    with urlopen(url, timeout=60) as response:
        payload = response.read()
    resolved, status = parse_nasa_planet_alias(payload, requested_name)
    return {'pl_name': requested_name, 'url': url, 'sha256': sha256_bytes(payload),
            'retrieved_at_utc': datetime.now(timezone.utc).isoformat(),
            'resolved_name': resolved, 'resolver_status': status, 'payload': payload}


def exoatmospheres_alternate_queries(source_name: str, aliases_json: str) -> list[str]:
    """Expand IAC's displayed comma-separated alternatives without URL decoding."""
    aliases = json.loads(aliases_json)
    if not isinstance(aliases, list) or not all(isinstance(alias, str) and alias.strip() for alias in aliases):
        raise ValueError('ExoAtmospheres aliases must be a list of nonblank names')
    names = []
    for alias in aliases:
        if '%' in alias:
            continue
        for value in next(csv.reader([alias], skipinitialspace=True, strict=True)):
            name = value.strip()
            if name and name != source_name and name not in names:
                names.append(name)
    return names


def attach_exoatmospheres(planets, summary, entries, source_reference, *, nasa_alias_responses=None,
                          nasa_alternate_responses=None):
    """Match exact names, source aliases, then validated optional NASA resolutions."""
    if not isinstance(source_reference, str) or not source_reference.strip():
        raise ValueError('ExoAtmospheres source reference must be nonempty')
    if (planets['pl_name'].isna().any() or planets['pl_name'].duplicated().any()
            or summary['pl_name'].isna().any() or summary['pl_name'].duplicated().any()):
        raise ValueError('ExoAtmospheres and archive planet names must be unique')
    output_columns = {'exoatmospheres_planet_url', 'exoatmospheres_listed_features', 'exoatmospheres_source_reference',
                      'exoatmospheres_aliases', 'exoatmospheres_source_name', 'exoatmospheres_match_method'}
    if output_columns & set(planets.columns):
        raise ValueError('Refusing to overwrite ExoAtmospheres columns')
    sources = summary.copy()
    features = entries.copy()
    archive_names = set(planets['pl_name'])
    direct_names = set(sources['pl_name']) & archive_names
    alias_candidates = {}
    alias_owners = {}
    for row in sources.itertuples(index=False):
        aliases = json.loads(row.exoatmospheres_aliases)
        if not isinstance(aliases, list) or not all(isinstance(alias, str) and alias.strip() for alias in aliases):
            raise ValueError('ExoAtmospheres aliases must be a list of nonblank names')
        candidates = set(aliases) & archive_names
        alias_candidates[row.pl_name] = candidates
        for alias in candidates:
            alias_owners.setdefault(alias, set()).add(row.pl_name)
    matches, methods = {}, {}
    for name in sources['pl_name']:
        candidates = alias_candidates[name]
        if name in direct_names:
            matches[name], methods[name] = name, 'exact'
        elif len(candidates) == 1:
            alias = next(iter(candidates))
            if alias not in direct_names and len(alias_owners[alias]) == 1:
                matches[name], methods[name] = alias, 'source_alias'
            else:
                methods[name] = 'ambiguous'
        else:
            methods[name] = 'ambiguous' if candidates else 'unmatched'
    if nasa_alias_responses is not None:
        if not isinstance(nasa_alias_responses, dict) or not set(nasa_alias_responses).issubset(methods):
            raise ValueError('NASA alias responses must correspond to IAC source names')
        if any(methods[name] != 'unmatched' for name in nasa_alias_responses):
            raise ValueError('NASA alias responses may only resolve unmatched IAC names')
        resolved = {}
        for name, payload in nasa_alias_responses.items():
            target, result = parse_nasa_planet_alias(payload, name)
            if result != 'planet':
                methods[name] = 'nasa_' + result
            elif target not in archive_names:
                methods[name] = 'nasa_not_in_catalog'
            else:
                resolved[name] = target
        target_counts = Counter(resolved.values())
        claimed = set(matches.values())
        for name, target in resolved.items():
            competing_sources = alias_owners.get(target, set()) - {name}
            if target in claimed or target_counts[target] != 1 or competing_sources:
                methods[name] = 'ambiguous'
            else:
                matches[name], methods[name] = target, 'nasa_resolver'
    if nasa_alternate_responses is not None:
        if not isinstance(nasa_alternate_responses, dict) or not set(nasa_alternate_responses).issubset(methods):
            raise ValueError('NASA alternate responses must correspond to IAC source names')
        if any(methods[name] not in ('nasa_system_not_found', 'nasa_not_in_catalog')
               for name in nasa_alternate_responses):
            raise ValueError('NASA alternate responses require an unresolved primary lookup')
        source_aliases = sources.set_index('pl_name')['exoatmospheres_aliases']
        expanded_owners = {}
        for name in sources['pl_name']:
            for alias in set(exoatmospheres_alternate_queries(name, source_aliases[name])) & archive_names:
                expanded_owners.setdefault(alias, set()).add(name)
        alternate_targets = {}
        for name, responses in nasa_alternate_responses.items():
            allowed = set(exoatmospheres_alternate_queries(name, source_aliases[name]))
            if not isinstance(responses, dict) or not responses or not set(responses).issubset(allowed):
                raise ValueError('NASA alternate responses must use IAC-listed alternative names')
            targets = {target for query, payload in responses.items()
                       for target, result in [parse_nasa_planet_alias(payload, query)] if result == 'planet'}
            if len(targets) > 1:
                methods[name] = 'ambiguous'
            elif targets:
                target = next(iter(targets))
                if target not in archive_names:
                    methods[name] = 'nasa_not_in_catalog'
                else:
                    alternate_targets[name] = target
        target_counts = Counter(alternate_targets.values())
        claimed = set(matches.values())
        for name, target in alternate_targets.items():
            competing_sources = expanded_owners.get(target, set()) - {name}
            if target in claimed or target_counts[target] != 1 or competing_sources:
                methods[name] = 'ambiguous'
            else:
                matches[name], methods[name] = target, 'nasa_alternate'
    sources['archive_planet_name'] = sources['pl_name'].map(matches)
    sources['match_method'] = sources['pl_name'].map(methods)
    features['archive_planet_name'] = features['pl_name'].map(matches)
    features['match_method'] = features['pl_name'].map(methods)
    for frame in (sources, features):
        frame['matched_archive_planet'] = frame['archive_planet_name'].notna()
        frame['exoatmospheres_source_reference'] = source_reference
    matched = sources.loc[sources['matched_archive_planet']].drop(columns='matched_archive_planet').rename(
        columns={'pl_name': 'exoatmospheres_source_name', 'archive_planet_name': 'pl_name',
                 'match_method': 'exoatmospheres_match_method'})
    enriched = planets.merge(matched, on='pl_name', how='left', validate='one_to_one', sort=False)
    return enriched, sources, features


def attach_eaot_observability(planets: pd.DataFrame, eaot: pd.DataFrame, source_reference: str,
                              *, nasa_alias_responses=None):
    """Join EAOT estimates by exact name or a verified, unique NASA planet alias."""
    required = {'Planet_Name', 'Catalog_Name', *EAOT_COLUMNS}
    if not required.issubset(eaot) or 'pl_name' not in planets:
        raise ValueError('EAOT and planet tables lack required columns')
    if not isinstance(source_reference, str) or not source_reference.strip():
        raise ValueError('EAOT source reference must be nonempty')
    if (planets['pl_name'].isna().any() or planets['pl_name'].duplicated().any()
            or eaot['Planet_Name'].isna().any() or eaot['Planet_Name'].duplicated().any()
            or not eaot['Planet_Name'].map(lambda value: isinstance(value, str) and bool(value.strip())).all()
            or not eaot['Catalog_Name'].eq('nexsci').all()):
        raise ValueError('EAOT requires unique planet names and the nexsci catalog')
    output_columns = set(EAOT_COLUMNS.values()) | {'eaot_source_reference', 'eaot_source_name',
                                                    'eaot_match_method', 'eaot_nasa_alias_sha256',
                                                    'eaot_nasa_resolved_name'}
    if output_columns & set(planets.columns):
        raise ValueError('Refusing to overwrite EAOT columns')
    records = eaot[['Planet_Name', 'Catalog_Name', *EAOT_COLUMNS]].copy()
    for column in EAOT_COLUMNS:
        original = records[column]
        values = pd.to_numeric(original, errors='coerce')
        if (original.map(lambda value: isinstance(value, (bool, np.bool_))).any()
                or (original.notna() & (~np.isfinite(values) | (values < 0))).any()):
            raise ValueError('EAOT relative SNR values must be finite and nonnegative or absent')
        records[column] = values
    records = records.rename(columns={'Planet_Name': 'pl_name', **EAOT_COLUMNS})
    records['eaot_source_reference'] = source_reference
    archive_names = set(planets['pl_name'])
    direct_names = set(records['pl_name']) & archive_names
    matches = {name: name for name in direct_names}
    methods = {name: 'exact' if name in direct_names else 'unmatched' for name in records['pl_name']}
    hashes = {}
    nasa_names = {}
    if nasa_alias_responses is not None:
        if (not isinstance(nasa_alias_responses, dict) or not set(nasa_alias_responses).issubset(methods)
                or any(methods[name] != 'unmatched' for name in nasa_alias_responses)):
            raise ValueError('NASA alias responses must correspond to unmatched EAOT names')
        resolved = {}
        for name, payload in nasa_alias_responses.items():
            if not isinstance(payload, bytes):
                raise ValueError('NASA alias responses must contain raw bytes')
            target, result = parse_nasa_planet_alias(payload, name)
            hashes[name] = sha256_bytes(payload)
            if result == 'planet':
                nasa_names[name] = target
            if result != 'planet':
                methods[name] = 'nasa_' + result
            elif target not in archive_names:
                methods[name] = 'nasa_not_in_catalog'
            else:
                resolved[name] = target
        target_counts = Counter(resolved.values())
        for name, target in resolved.items():
            if target in direct_names:
                methods[name] = 'nasa_duplicate_exact'
            elif target_counts[target] != 1:
                methods[name] = 'ambiguous'
            else:
                matches[name], methods[name] = target, 'nasa_resolver'
    records['archive_planet_name'] = records['pl_name'].map(matches)
    records['match_method'] = records['pl_name'].map(methods)
    records['nasa_alias_sha256'] = records['pl_name'].map(hashes)
    records['nasa_resolved_name'] = records['pl_name'].map(nasa_names)
    records['matched_archive_planet'] = records['archive_planet_name'].notna()
    matched = records.loc[records['matched_archive_planet']].drop(columns=['Catalog_Name', 'matched_archive_planet']).rename(
        columns={'pl_name': 'eaot_source_name', 'archive_planet_name': 'pl_name',
                 'match_method': 'eaot_match_method', 'nasa_alias_sha256': 'eaot_nasa_alias_sha256',
                 'nasa_resolved_name': 'eaot_nasa_resolved_name'})
    enriched = planets.merge(matched,
                             on='pl_name', how='left', validate='one_to_one', sort=False)
    return enriched, records


def load_eaot_nexsci() -> pd.DataFrame:
    """Retrieve one count-checked NExScI EAOT page and preserve its raw responses."""
    count_url = f'{EAOT_URL}/search/count.json?{urlencode({"catalog_name": "nexsci"})}'
    page_url = f'{EAOT_URL}/search.json?{urlencode({"catalog_name": "nexsci", "pagesize": 20000})}'
    payloads = []
    for url in (count_url, page_url):
        print(f'Reading from {url}...')
        with urlopen(url, timeout=60) as response:
            payloads.append(response.read())
    count_response, page_response = map(json.loads, payloads)
    if not isinstance(count_response, dict) or not isinstance(page_response, dict):
        raise ValueError('EAOT responses must be JSON objects')
    count_rows = count_response.get('data')
    if (not isinstance(count_rows, list) or len(count_rows) != 1 or not isinstance(count_rows[0], list)
            or len(count_rows[0]) != 1 or isinstance(count_rows[0][0], bool)
            or not isinstance(count_rows[0][0], int) or not 0 < count_rows[0][0] <= 20000):
        raise ValueError('EAOT count is invalid or exceeds the supported page size')
    fields = page_response.get('info')
    rows = page_response.get('data')
    if (not isinstance(fields, list) or not all(isinstance(field, dict) and isinstance(field.get('name'), str) for field in fields)
            or not isinstance(rows, list) or len(rows) != count_rows[0][0]):
        raise ValueError('EAOT response metadata or row count is inconsistent')
    columns = [field['name'] for field in fields]
    if (len(set(columns)) != len(columns) or not {'Planet_Name', 'Catalog_Name', *EAOT_COLUMNS}.issubset(columns)
            or not all(isinstance(row, list) and len(row) == len(columns) for row in rows)):
        raise ValueError('EAOT response columns or rows are malformed')
    table = pd.DataFrame(rows, columns=columns)
    table.attrs.update(count_url=count_url, page_url=page_url,
                       count_bytes=payloads[0], page_bytes=payloads[1],
                       count_sha256=sha256_bytes(payloads[0]), page_sha256=sha256_bytes(payloads[1]),
                       retrieved_at_utc=datetime.now(timezone.utc).isoformat())
    return table


def load_mast_spectra(planet_name: str) -> pd.DataFrame:
    """List real curated spectra for one planet through the documented Exo.MAST API."""

    if not planet_name or not planet_name.strip():
        raise ValueError("planet_name must be nonempty")
    root = f"{MAST_SPECTRA_URL}/{quote(planet_name, safe='')}"
    url = f"{root}/filelist/"
    print(f"Reading from {url}...")
    with urlopen(url, timeout=30) as response:
        payload = response.read()
    filenames = json.loads(payload)["filenames"]
    if not isinstance(filenames, list) or not all(isinstance(name, str) for name in filenames):
        raise ValueError("Exo.MAST returned an invalid spectra file list")
    records = pd.DataFrame(({
        "pl_name": planet_name, "source": "Exo.MAST", "observation_id": name,
        "source_url": f"{root}/file/{quote(name, safe='')}",
    } for name in filenames), columns=("pl_name", "source", "observation_id", "source_url"))
    records.attrs.update(filelist_url=url, filelist_json=payload.decode('utf-8'), filelist_sha256=sha256_bytes(payload),
                         retrieved_at_utc=datetime.now(timezone.utc).isoformat())
    return records


def load_mast_transmission_spectrum(planet_name: str, observation_id: str) -> pd.DataFrame:
    """Read Exo.MAST's explicitly labeled four-column transmission format.

    Delta wavelength is retained as reported, without interpreting it as a
    half-width or full bin width. Other curated spectrum formats are rejected.
    """
    if any(not isinstance(value, str) or not value.strip() for value in (planet_name, observation_id)):
        raise ValueError("Planet name and observation ID must be nonempty strings")
    url = f"{MAST_SPECTRA_URL}/{quote(planet_name, safe='')}/file/{quote(observation_id, safe='')}"
    print(f"Reading from {url}...")
    with urlopen(url, timeout=30) as response:
        payload = response.read()
    text = payload.decode("utf-8")
    header = "\n".join(line for line in text.splitlines() if line.lstrip().startswith("#"))
    expected = "Wavelength (microns) Delta Wavelength (microns) (Rp/Rs)^2 (Rp/Rs)^2 +/-uncertainty"
    if not any(" ".join(line.lstrip("# ").split()) == expected for line in header.splitlines()):
        raise ValueError("Unsupported Exo.MAST transmission spectrum header or units")
    spectrum = pd.read_csv(StringIO(text), sep=r"\s+", comment="#", header=None)
    if spectrum.empty or spectrum.shape[1] != 4:
        raise ValueError("Exo.MAST transmission spectra must contain four numeric columns")
    values = spectrum.to_numpy(dtype=float)
    if (not np.isfinite(values).all() or np.any(values[:, 0] <= 0)
            or np.any(values[:, 1] < 0) or np.any(values[:, 3] <= 0)):
        raise ValueError("Spectrum wavelengths and uncertainties must be positive and all values finite")
    spectrum = pd.DataFrame(values, columns=(
        "wavelength_um", "delta_wavelength_um", "transit_depth", "transit_depth_error",
    ))
    spectrum.attrs.update(
        pl_name=planet_name, source="Exo.MAST", observation_id=observation_id,
        source_url=url, source_header=header, source_text=text,
        source_sha256=sha256_bytes(payload),
        retrieved_at_utc=datetime.now(timezone.utc).isoformat(),
    )
    return spectrum


def plot_mast_transmission_spectrum(
    spectrum: pd.DataFrame, output_path: str | Path, *, source_label: str,
    typefileplot: str = "png", typeplotback: str = "white", font_size: float = 11,
) -> Path:
    """Plot measured depths and reported uncertainties without an atmosphere model."""
    import textwrap
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogLocator, NullFormatter, ScalarFormatter
    from tdpy.plotting import plot_background_colors, plot_file_path, plot_style, save_figure

    if not isinstance(source_label, str) or not source_label.strip():
        raise ValueError("A nonempty source_label is required")
    if typefileplot not in ("png", "pdf"):
        raise ValueError("typefileplot must be png or pdf")
    columns = ("wavelength_um", "transit_depth", "transit_depth_error")
    if not set(columns).issubset(spectrum):
        raise ValueError("Spectrum must contain wavelength, transit depth, and reported uncertainty")
    values = spectrum[list(columns)].to_numpy()
    if (not len(values) or values.dtype.kind not in "iuf" or not np.isfinite(values).all()
            or np.any(values[:, 0] <= 0) or np.any(values[:, 2] <= 0)):
        raise ValueError("Spectrum must contain finite real measurements and positive wavelengths/errors")
    output_path = Path(plot_file_path(output_path, typefileplot))
    if output_path.exists():
        raise FileExistsError(f"Refusing to overwrite spectrum figure {output_path}")
    with plot_style(typeplotback):
        background, foreground = plot_background_colors(typeplotback)
        figure, axes = plt.subplots(
            2, 1, sharex=True, figsize=(6.5, 4.8), layout="constrained",
            gridspec_kw={"height_ratios": (3, 1)},
        )
        axes[0].errorbar(
            values[:, 0], values[:, 1] * 1e6, yerr=values[:, 2] * 1e6,
            fmt="o", linestyle="none", markersize=3, elinewidth=0.8,
            color=foreground, label=textwrap.fill(source_label, width=54),
        )
        axes[0].set_ylabel("Transit depth [ppm]")
        axes[0].set_title(str(spectrum.attrs.get("pl_name", "Transmission spectrum")), loc="left")
        axes[0].legend(
            loc="lower center", bbox_to_anchor=(0.5, 1.10), frameon=True,
            fancybox=True, framealpha=1, facecolor=background, edgecolor=foreground,
        )
        axes[1].plot(values[:, 0], values[:, 2] * 1e6, "o", color=foreground, markersize=3)
        axes[1].set(xlabel="Wavelength [micron]", ylabel="Reported error\n[ppm]")
        axes[1].set_xscale("log")
        axes[1].xaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        axes[1].xaxis.set_major_formatter(ScalarFormatter())
        axes[1].xaxis.set_minor_formatter(NullFormatter())
        for axis in axes:
            axis.grid(False)
        return Path(save_figure(
            figure, output_path, typefileplot=typefileplot, typeplotback=typeplotback,
            font_size=font_size, close_figure=True,
        ))


def attach_atmosphere_observations(planets: pd.DataFrame, observations: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Match supplied atmospheric records, leaving absent planet counts unknown."""

    required = {"pl_name", "source", "observation_id", "source_url"}
    if not required.issubset(observations) or observations[list(required)].isna().any().any():
        raise ValueError("Atmosphere records need planet, source, observation ID, and URL")
    if planets["pl_name"].duplicated().any() or observations.duplicated(["source", "pl_name", "observation_id"]).any():
        raise ValueError("Planet names must be unique. Source observation IDs must be unique within each planet")
    if not observations.empty and any(
            observations[name].astype("string").str.strip().eq("").any() for name in required):
        raise ValueError("Atmosphere source identifiers cannot be empty")
    records = observations.merge(planets[["pl_name", "hostname"]], on="pl_name", how="left",
                                 validate="many_to_one", indicator=True)
    records["matched_archive_planet"] = records.pop("_merge").eq("both")
    counts = records.loc[records["matched_archive_planet"]].groupby("pl_name").size()
    enriched = planets.copy()
    enriched["atmosphere_observation_count"] = enriched["pl_name"].map(counts).astype('Int64')
    return enriched, records


def build_system_catalog(planets: pd.DataFrame) -> pd.DataFrame:
    """Group confirmed planet names without treating a partial download as a whole system."""

    if not {"hostname", "pl_name", "sy_pnum"}.issubset(planets):
        raise ValueError("System catalogs require hostname, pl_name, and sy_pnum")
    if planets["pl_name"].duplicated().any() or planets["hostname"].isna().any():
        raise ValueError("Planet names must be unique and host names must be known")
    groups = []
    for hostname, group in planets.groupby("hostname", sort=True):
        reported = pd.to_numeric(group["sy_pnum"], errors="coerce")
        complete = (reported.notna().all() and reported.nunique() == 1
                    and reported.iloc[0] == len(group))
        groups.append({"hostname": hostname, "planet_names": tuple(group["pl_name"]),
                       "downloaded_planet_count": len(group),
                   "archive_planet_count": reported.iloc[0] if reported.notna().all() and reported.nunique() == 1 else np.nan,
                       "system_complete": bool(complete)})
    return pd.DataFrame(groups, columns=("hostname", "planet_names", "downloaded_planet_count",
                                         "archive_planet_count", "system_complete"))


def build_planet_pair_catalog(planets: pd.DataFrame, neighbors_only: bool = False) -> pd.DataFrame:
    """List same-host pairs; mark neighbors only when the full ordered system is known."""

    required = {"hostname", "pl_name", "pl_orbper", "pl_masse", "st_mass", "sy_pnum"}
    if not required.issubset(planets):
        raise ValueError(f"Missing pair columns: {sorted(required - set(planets))}")
    systems = build_system_catalog(planets).set_index("hostname")
    pairs = []
    for hostname, group in planets.groupby("hostname", sort=True):
        ordered = group.assign(
            _period=_measured_values(group, "pl_orbper", "pl_orbperlim"),
            _mass=_measured_values(group, "pl_masse", "pl_masselim"),
            _stellar_mass=_measured_values(group, "st_mass", "st_masslim"),
        )
        ordered = ordered.sort_values(["_period", "pl_name"], na_position="last").reset_index(drop=True)
        complete = (systems.loc[hostname, "system_complete"]
                    and ordered["_period"].notna().all() and (ordered["_period"] > 0).all()
                    and ordered["_period"].is_unique)
        for inner_index, outer_index in combinations(range(len(ordered)), 2):
            inner, outer = ordered.iloc[inner_index], ordered.iloc[outer_index]
            if neighbors_only and (not complete or outer_index != inner_index + 1):
                continue
            inner_period, outer_period = inner["_period"], outer["_period"]
            valid_period = pd.notna(inner_period) and pd.notna(outer_period) and 0 < inner_period < outer_period
            pair_indices = [inner_index, outer_index]
            masses = ordered["_mass"].iloc[pair_indices].to_numpy(dtype=float, na_value=np.nan)
            host_masses = ordered["_stellar_mass"].iloc[pair_indices].to_numpy(dtype=float, na_value=np.nan)
            valid_host_masses = host_masses[np.isfinite(host_masses) & (host_masses > 0)]
            host_mass = (valid_host_masses[0] if len(valid_host_masses)
                         and np.all(valid_host_masses == valid_host_masses[0]) else np.nan)
            separation = np.nan
            mutual_hill_radius_au = np.nan
            if valid_period and np.isfinite(masses).all() and (masses > 0).all() and np.isfinite(host_mass):
                separation = float(mutual_hill_separations(
                    np.array([inner_period, outer_period]), masses, host_mass
                )[0])
                axes = _semimajor_axis_kernel(
                    G * host_mass * u.M_sun, np.array([inner_period, outer_period]) * u.day,
                )
                mutual_hill_radius_au = float(_hill_radius_kernel(
                    np.mean(axes), np.sum(masses) * u.M_earth, host_mass * u.M_sun,
                ).to_value(u.au))
            pairs.append({"hostname": hostname, "inner_planet": inner["pl_name"] if valid_period else pd.NA,
                          "outer_planet": outer["pl_name"] if valid_period else pd.NA,
                          "planet_a": inner["pl_name"], "planet_b": outer["pl_name"],
                          "inner_period_days": inner_period, "outer_period_days": outer_period,
                          "period_ratio": outer_period / inner_period if valid_period else np.nan,
                          "are_neighbors": outer_index == inner_index + 1 if complete else pd.NA,
                          "mutual_hill_separation": separation,
                          "mutual_hill_radius_au": mutual_hill_radius_au,
                          "host_mass_used_solar": host_mass})
    return pd.DataFrame(pairs, columns=("hostname", "planet_a", "planet_b", "inner_planet", "outer_planet",
                                        "inner_period_days", "outer_period_days", "period_ratio",
                                        "are_neighbors", "mutual_hill_separation", "mutual_hill_radius_au", "host_mass_used_solar"))


def build_exoplanet_catalogs(planets: pd.DataFrame, *, host_measurements: pd.DataFrame | None = None,
                             main_sequence_hosts: pd.DataFrame | None = None,
                             rubin_host_spectra: dict | None = None,
                             rubin_passbands: dict | None = None,
                             rubin_throughput_reference: str | None = None,
                             orbital_orientations: pd.DataFrame | None = None,
                             atmosphere_observations: pd.DataFrame | None = None,
                             atmospheric_loss_parameters: pd.DataFrame | None = None,
                             aegis_radio_predictions: pd.DataFrame | None = None,
                             aegis_radio_source_reference: str | None = None,
                             eaot_observability: pd.DataFrame | None = None,
                             eaot_source_reference: str | None = None,
                             eaot_nasa_alias_responses: dict | None = None,
                             exoatmospheres: tuple | None = None,
                             exoatmospheres_source_reference: str | None = None,
                             nasa_alias_responses: dict | None = None,
                             nasa_alternate_responses: dict | None = None) -> dict[str, pd.DataFrame]:
    """Build linked planet, host, pair, and neighbor catalogs from observed rows."""

    enriched = enrich_exoplanets(planets)
    rubin_inputs = (rubin_host_spectra, rubin_passbands, rubin_throughput_reference)
    if any(value is not None for value in rubin_inputs):
        if any(value is None for value in rubin_inputs):
            raise ValueError('Rubin photometry requires spectra, passbands, and a throughput reference')
        enriched = add_rubin_host_magnitudes(enriched, rubin_host_spectra, rubin_passbands,
                                             throughput_reference=rubin_throughput_reference)
    if host_measurements is not None:
        enriched = add_measured_host_features(enriched, host_measurements)
    if main_sequence_hosts is not None:
        enriched = add_wright2018_rossby(enriched, main_sequence_hosts)
    if atmospheric_loss_parameters is not None:
        enriched = add_energy_limited_loss_timescale(enriched, atmospheric_loss_parameters)
    if aegis_radio_predictions is not None:
        enriched = add_aegis_radio_predictions(
            enriched, aegis_radio_predictions, aegis_radio_source_reference,
        )
    elif aegis_radio_source_reference is not None:
        raise ValueError("Aegis source reference requires a predictions table")
    if orbital_orientations is not None:
        enriched = add_measured_orbit_orientation(enriched, orbital_orientations)
    tables = {}
    if eaot_observability is not None:
        enriched, tables['eaot_observability'] = attach_eaot_observability(
            enriched, eaot_observability, eaot_source_reference, nasa_alias_responses=eaot_nasa_alias_responses,
        )
    elif eaot_source_reference is not None or eaot_nasa_alias_responses is not None:
        raise ValueError('EAOT source reference requires an observability table')
    if exoatmospheres is not None:
        enriched, tables['exoatmospheres_planets'], tables['exoatmospheres_features'] = attach_exoatmospheres(
            enriched, *exoatmospheres, exoatmospheres_source_reference, nasa_alias_responses=nasa_alias_responses,
            nasa_alternate_responses=nasa_alternate_responses,
        )
    elif exoatmospheres_source_reference is not None or nasa_alias_responses is not None or nasa_alternate_responses is not None:
        raise ValueError('ExoAtmospheres source reference requires tables')
    if atmosphere_observations is not None:
        enriched, tables["atmosphere_observations"] = attach_atmosphere_observations(
            enriched, atmosphere_observations
        )
    for name in ("xuv_flux_erg_s_cm2", "host_rossby_number", "host_alfven_radius_au",
                 "host_flare_rate_per_day", "angular_momentum_deficit_kg_m2_s",
                 "atmosphere_observation_count", "energy_limited_atmosphere_loss_timescale_gyr",
                 "aegis_max_frequency_mhz", "aegis_max_flux_density_jy",
                 "aegis_prediction_source_reference"):
        if name not in enriched:
            enriched[name] = np.nan
    tables.update(planets=enriched, systems=build_system_catalog(enriched),
                  pairs=build_planet_pair_catalog(enriched),
                  neighbors=build_planet_pair_catalog(enriched, neighbors_only=True))
    return tables


def main() -> None:
    """Write a dated snapshot of the live catalog and optional sourced measurements."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-directory", type=Path, default=None)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--host-measurements", type=Path)
    parser.add_argument("--main-sequence-hosts", type=Path,
                        help="CSV of independently classified main-sequence hosts and source references")
    parser.add_argument("--atmospheric-loss-parameters", type=Path)
    parser.add_argument("--aegis-radio-predictions", type=Path)
    parser.add_argument("--orbital-orientations", type=Path)
    parser.add_argument("--atmosphere-observations", type=Path)
    parser.add_argument('--eaot', action='store_true', help='Fetch the NExScI EAOT relative observability table')
    parser.add_argument('--resolve-eaot-nasa-aliases', action='store_true',
                        help='Query NASA for EAOT names unmatched by exact planet name')
    parser.add_argument('--exoatmospheres', action='store_true', help='Fetch the IAC ExoAtmospheres feature table')
    parser.add_argument('--resolve-exoatmospheres-nasa-aliases', action='store_true',
                        help='Query NASA for IAC names still unmatched after source-alias matching')
    parser.add_argument('--resolve-exoatmospheres-nasa-alternates', action='store_true',
                        help='Also query source-listed alternatives after unresolved primary lookups')
    parser.add_argument('--exoatmospheres-report-planet', action='append', default=[],
                        help='Fetch detailed IAC reports for an exact IAC planet name; repeat as needed')
    parser.add_argument("--mast-spectrum-planet", action="append", default=[],
                        help="Fetch curated Exo.MAST spectra for this exact archive planet name; repeat as needed")
    arguments = parser.parse_args()
    report_names = arguments.exoatmospheres_report_planet
    if arguments.resolve_eaot_nasa_aliases and not arguments.eaot:
        parser.error('--resolve-eaot-nasa-aliases requires --eaot')
    if arguments.resolve_exoatmospheres_nasa_alternates and not arguments.resolve_exoatmospheres_nasa_aliases:
        parser.error('--resolve-exoatmospheres-nasa-alternates requires --resolve-exoatmospheres-nasa-aliases')
    if arguments.resolve_exoatmospheres_nasa_aliases and not arguments.exoatmospheres:
        parser.error('--resolve-exoatmospheres-nasa-aliases requires --exoatmospheres')
    if (report_names and not arguments.exoatmospheres) or len(set(report_names)) != len(report_names) or any(
            not name.strip() or name != name.strip() for name in report_names):
        parser.error('--exoatmospheres-report-planet requires --exoatmospheres and distinct nonblank exact names')

    def read_optional(path):
        if path is None:
            return None
        print(f"Reading from {path}...")
        return pd.read_csv(path)

    aegis_path = arguments.aegis_radio_predictions
    aegis_predictions = read_optional(aegis_path)
    aegis_source_reference = (None if aegis_path is None else
                              f"{aegis_path.name} sha256:{file_sha256(aegis_path)}")
    planets = load_confirmed_exoplanets(arguments.limit)
    eaot = load_eaot_nexsci() if arguments.eaot else None
    eaot_alias_sources = []
    if arguments.resolve_eaot_nasa_aliases:
        _, initial_eaot = attach_eaot_observability(planets, eaot, eaot.attrs['page_url'])
        for name in initial_eaot.loc[initial_eaot['match_method'].eq('unmatched'), 'pl_name']:
            eaot_alias_sources.append(load_nasa_planet_alias(name))
    exo_summary, exo_entries, exo_source = (load_exoatmospheres_table() if arguments.exoatmospheres
                                             else (None, None, None))
    alias_sources = []
    if arguments.resolve_exoatmospheres_nasa_aliases:
        _, initial_sources, _ = attach_exoatmospheres(planets, exo_summary, exo_entries, exo_source['url'])
        for name in initial_sources.loc[initial_sources['match_method'].eq('unmatched'), 'pl_name']:
            alias_sources.append(load_nasa_planet_alias(name))
    alternate_sources = []
    if arguments.resolve_exoatmospheres_nasa_alternates:
        primary = {source['pl_name']: source['payload'] for source in alias_sources}
        _, primary_sources, _ = attach_exoatmospheres(planets, exo_summary, exo_entries, exo_source['url'],
                                                       nasa_alias_responses=primary)
        selected = primary_sources[primary_sources['match_method'].isin(('nasa_system_not_found', 'nasa_not_in_catalog'))]
        for row in selected.itertuples(index=False):
            for name in exoatmospheres_alternate_queries(row.pl_name, row.exoatmospheres_aliases):
                alternate_sources.append(load_nasa_planet_alias(name) | {'iac_planet_name': row.pl_name})
    reports, report_sources = [], []
    if report_names:
        if not set(report_names).issubset(set(exo_summary['pl_name'])):
            parser.error('--exoatmospheres-report-planet names must appear exactly in the IAC table')
        for name in report_names:
            report, source = load_exoatmospheres_reports(name)
            report['detail_page_url'] = source['url']
            report['detail_page_sha256'] = source['sha256']
            reports.append(report)
            report_sources.append(source)
    observations = read_optional(arguments.atmosphere_observations)
    queries = []
    if arguments.mast_spectrum_planet:
        names = arguments.mast_spectrum_planet
        if (len(set(names)) != len(names) or any(not name.strip() or name != name.strip() for name in names)
                or not set(names).issubset(set(planets['pl_name']))):
            parser.error('--mast-spectrum-planet names must be distinct exact planet names in the downloaded catalog')
        frames = [] if observations is None else [observations]
        for name in names:
            records = load_mast_spectra(name)
            queries.append({'pl_name': name, 'source': 'Exo.MAST curated spectra',
                            'file_count': len(records), **records.attrs})
            frames.append(records)
        observations = pd.concat(frames, ignore_index=True)
    tables = build_exoplanet_catalogs(
        planets,
        host_measurements=read_optional(arguments.host_measurements),
        main_sequence_hosts=read_optional(arguments.main_sequence_hosts),
        atmospheric_loss_parameters=read_optional(arguments.atmospheric_loss_parameters),
        aegis_radio_predictions=aegis_predictions,
        aegis_radio_source_reference=aegis_source_reference,
        orbital_orientations=read_optional(arguments.orbital_orientations),
        atmosphere_observations=observations,
        eaot_observability=eaot,
        eaot_source_reference=None if eaot is None else f'{eaot.attrs["page_url"]} sha256:{eaot.attrs["page_sha256"]}',
        eaot_nasa_alias_responses=({source['pl_name']: source['payload'] for source in eaot_alias_sources}
                       if arguments.resolve_eaot_nasa_aliases else None),
        exoatmospheres=None if exo_source is None else (exo_summary, exo_entries),
        exoatmospheres_source_reference=None if exo_source is None else f'{exo_source["url"]} sha256:{exo_source["sha256"]}',
        nasa_alias_responses=({source['pl_name']: source['payload'] for source in alias_sources}
                      if arguments.resolve_exoatmospheres_nasa_aliases else None),
        nasa_alternate_responses=({name: {source['pl_name']: source['payload'] for source in alternate_sources
                           if source['iac_planet_name'] == name}
                        for name in {source['iac_planet_name'] for source in alternate_sources}}
                       if arguments.resolve_exoatmospheres_nasa_alternates else None),
    )
    if queries:
        tables['mast_spectrum_queries'] = pd.DataFrame(queries)
    if eaot is not None:
        tables['eaot_query'] = pd.DataFrame([{
            'catalog_name': 'nexsci', 'count_url': eaot.attrs['count_url'],
            'page_url': eaot.attrs['page_url'], 'retrieved_at_utc': eaot.attrs['retrieved_at_utc'],
            'count_sha256': eaot.attrs['count_sha256'], 'page_sha256': eaot.attrs['page_sha256'],
            'source_rows': len(eaot), 'matched_rows': int(tables['eaot_observability']['matched_archive_planet'].sum()),
        }])
    if exo_source is not None:
        tables['exoatmospheres_query'] = pd.DataFrame([{
            'url': exo_source['url'], 'sha256': exo_source['sha256'],
            'retrieved_at_utc': exo_source['retrieved_at_utc'], 'source_planets': len(exo_summary),
            'matched_planets': int(tables['exoatmospheres_planets']['matched_archive_planet'].sum()),
            'listed_features': len(exo_entries),
        }])
    output_directory = arguments.output_directory or get_data_path()
    tag = utc_second_timestamp()
    alias_payloads = {}
    if eaot_alias_sources:
        source_matches = tables['eaot_observability'].set_index('pl_name')
        alias_queries = []
        for index, source in enumerate(eaot_alias_sources, start=1):
            key = f'eaot_nasa_alias_{index:03d}'
            alias_payloads[key] = source['payload']
            match = source_matches.loc[source['pl_name']]
            alias_queries.append({key_name: value for key_name, value in source.items() if key_name != 'payload'} | {
                'source_file': f'{key}_{tag}.json', 'archive_planet_name': match['archive_planet_name'],
                'match_method': match['match_method'],
            })
        tables['eaot_nasa_alias_queries'] = pd.DataFrame(alias_queries)
    if alias_sources or alternate_sources:
        source_matches = tables['exoatmospheres_planets'].set_index('pl_name')
        alias_queries = []
        for index, source in enumerate([*alias_sources, *alternate_sources], start=1):
            key = f'exoatmospheres_nasa_alias_{index:03d}'
            alias_payloads[key] = source['payload']
            source_name = source.get('iac_planet_name', source['pl_name'])
            match = source_matches.loc[source_name]
            alias_queries.append({key_name: value for key_name, value in source.items() if key_name != 'payload'} | {
                'pl_name': source_name, 'queried_name': source['pl_name'],
                'source_file': f'{key}_{tag}.json', 'archive_planet_name': match['archive_planet_name'],
                'match_method': match['match_method'],
            })
        tables['exoatmospheres_nasa_alias_queries'] = pd.DataFrame(alias_queries)
    report_payloads = {}
    if report_sources:
        query_rows = []
        source_matches = tables['exoatmospheres_planets'].set_index('pl_name')
        for index, (report, source) in enumerate(zip(reports, report_sources), start=1):
            key = f'exoatmospheres_report_{index:03d}'
            report_payloads[key] = source['payload']
            match = source_matches.loc[source['pl_name']]
            report['archive_planet_name'] = match['archive_planet_name']
            report['match_method'] = match['match_method']
            report['matched_archive_planet'] = bool(match['matched_archive_planet'])
            query_rows.append({key_name: value for key_name, value in source.items() if key_name != 'payload'} | {
                'source_file': f'{key}_{tag}.html', 'feature_rows': len(report),
                'archive_planet_name': match['archive_planet_name'], 'match_method': match['match_method'],
                'matched_archive_planet': bool(match['matched_archive_planet']),
            })
        tables['exoatmospheres_reports'] = pd.concat(reports, ignore_index=True)
        tables['exoatmospheres_report_queries'] = pd.DataFrame(query_rows)
    paths = {name: output_directory / f"exoplanet_{name}_{tag}.csv" for name in tables}
    raw_paths = {} if eaot is None else {
        'count_bytes': output_directory / f'eaot_nexsci_count_{tag}.json',
        'page_bytes': output_directory / f'eaot_nexsci_response_{tag}.json',
    }
    if exo_source is not None:
        raw_paths['exoatmospheres'] = output_directory / f'exoatmospheres_table_{tag}.html'
    raw_paths.update({name: output_directory / f'{name}_{tag}.html' for name in report_payloads})
    raw_paths.update({name: output_directory / f'{name}_{tag}.json' for name in alias_payloads})
    if any(path.exists() or path.is_symlink() for path in (*paths.values(), *raw_paths.values())):
        raise FileExistsError("This exoplanet catalog snapshot already exists")
    output_directory.mkdir(parents=True, exist_ok=True)
    for name, path in paths.items():
        print(f"Writing to {path}...")
        tables[name].to_csv(path, index=False)
    for name, path in raw_paths.items():
        print(f'Writing to {path}...')
        with path.open('xb') as stream:
            content = (exo_source['payload'] if name == 'exoatmospheres' else report_payloads[name]
                       if name in report_payloads else alias_payloads[name] if name in alias_payloads else eaot.attrs[name])
            stream.write(content)


if __name__ == "__main__":
    main()