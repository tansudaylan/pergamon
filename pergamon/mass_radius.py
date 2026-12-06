"""Reusable mass-radius figures and discovery-year animations.

Masses and radii use Earth units. Discovery animations reveal current catalog
measurements by discovery year, not by the date of their mass measurements.
"""

import csv
from datetime import datetime, timezone
from io import BytesIO, StringIO
import json
import math
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
from matplotlib.animation import FuncAnimation, PillowWriter
import numpy as np
from scipy.interpolate import PchipInterpolator
from tdpy.plotting import apply_plot_theme, plot_background_colors
from tdpy.paths import utc_microsecond_timestamp
from tdpy.serialization import file_sha256, read_bytes, read_json, write_bytes, write_json
from tdpy.verbosity import print

from .paths import get_data_path, get_visuals_path


ZENG_MODELS = {
    "Rocky": "massradiusEarthlikeRocky.txt",
    "50% water, 700 K": "massradius_50percentH2O_700K_1mbar.txt",
    "1% H2, 300 K": "Earthlike1h300K1mbar.txt",
    "1% H2, 700 K": "Earthlike1h700K1mbar.txt",
    "1% H2, 1000 K": "Earthlike1h1000K1mbar.txt",
}
ZENG_BASE_URL = "https://lweb.cfa.harvard.edu/~lzeng/tables/"
ARCHIVE_QUERY = (
    "select pl_name,hostname,disc_year,pl_bmasse,pl_bmasseerr1,pl_bmasseerr2,"
    "pl_bmasselim,pl_rade,pl_radeerr1,pl_radeerr2,pl_radelim,pl_bmassprov "
    "from pscomppars where tran_flag=1 and pl_rade between 1.16 and 4.12"
)


def select_discovery_planets(rows, *, highlight_hosts=(), radius_range=(1.16, 4.12),
                             max_mass=20, max_mass_fractional_error=.3,
                             max_radius_fractional_error=.1):
    """Select measured archive masses; retain highlighted radii without masses.

    Accept CSV-style mappings or a pandas DataFrame. Minimum masses, limits,
    and mass-radius inferred masses are excluded from the measured sample.
    Neither the supplied rows nor their uncertainty values are modified.
    """
    if hasattr(rows, "to_dict"):
        rows = rows.to_dict("records")
    if (len(radius_range) != 2 or not 0 < radius_range[0] < radius_range[1]
            or not math.isfinite(max_mass) or max_mass <= 0
            or not math.isfinite(max_mass_fractional_error) or max_mass_fractional_error < 0
            or not math.isfinite(max_radius_fractional_error) or max_radius_fractional_error < 0):
        raise ValueError("Invalid mass-radius selection bounds.")
    measured, highlighted = [], []
    highlight_hosts = set(highlight_hosts)
    for row in rows:
        try:
            year_value = float(row["disc_year"])
            if not math.isfinite(year_value) or not year_value.is_integer():
                continue
            year = int(year_value)
            radius = float(row["pl_rade"])
            radius_error = [abs(float(row["pl_radeerr2"])), float(row["pl_radeerr1"])]
        except (KeyError, TypeError, ValueError):
            continue
        if (not 1900 <= year <= 2100 or not math.isfinite(radius)
                or not all(math.isfinite(value) and value >= 0 for value in radius_error)
                or not radius_range[0] <= radius <= radius_range[1]
                or row.get("pl_radelim") not in (0, "0", 0.0)):
            continue
        record = {"name": str(row["pl_name"]), "discovery_year": year,
                  "radius": radius, "radius_error": radius_error}
        is_highlight = row.get("hostname") in highlight_hosts
        try:
            mass = float(row["pl_bmasse"])
            mass_error = [abs(float(row["pl_bmasseerr2"])), float(row["pl_bmasseerr1"])]
            valid_mass = (row.get("pl_bmassprov") == "Mass"
                          and row.get("pl_bmasselim") in (0, "0", 0.0)
                          and math.isfinite(mass) and 0 < mass <= max_mass
                          and all(math.isfinite(value) and value >= 0 for value in mass_error)
                          and max(mass_error) / mass <= max_mass_fractional_error
                          and max(radius_error) / radius <= max_radius_fractional_error)
        except (KeyError, TypeError, ValueError):
            valid_mass = False
        if valid_mass:
            record.update(mass=mass, mass_error=mass_error, highlighted=is_highlight)
            measured.append(record.copy())
        if is_highlight:
            highlighted.append(record.copy())
    ordering = lambda planet: (planet["discovery_year"], planet["name"])
    return sorted(measured, key=ordering), sorted(highlighted, key=ordering)


def _mass_radius_scene(models, planets, highlighted, *, typeplotback, highlight_label,
                       model_reference, catalog_reference, model_styles,
                       mass_limits, radius_limits, radius_band):
    if typeplotback not in ("white", "dark"):
        raise ValueError("typeplotback must be white or dark")
    if not planets or not models:
        raise ValueError("Measured planets and model curves are required.")
    background, foreground = plot_background_colors(typeplotback)
    planet_names = {planet["name"] for planet in planets}
    highlighted_by_name = {planet["name"]: planet for planet in highlighted}
    measured_highlights = [
        {**planet, "display_name": highlighted_by_name[planet["name"]].get(
            "display_name", planet["name"].split()[-1])}
        for planet in highlighted
        if "mass" in planet and planet["name"] not in planet_names
    ]
    plotted_planets = [*planets, *measured_highlights]
    radius_only = [planet for planet in highlighted if "mass" not in planet]
    font_size = 16  # [point]
    with plt.rc_context({"font.size": font_size, "axes.labelsize": font_size,
                         "axes.titlesize": font_size, "xtick.labelsize": font_size,
                         "ytick.labelsize": font_size, "legend.fontsize": 13,
                         "axes.grid": False, "figure.facecolor": "white",
                         "axes.facecolor": "white", "text.color": "black"}):
        figure, axis = plt.subplots(figsize=(12, 6))
        axes = [axis]
        figure.subplots_adjust(left=.085, right=.985, bottom=.19, top=.69)
        curves = {}
        for index, (label, values) in enumerate(models.items()):
            values = np.asarray(values, dtype=float)
            if (values.ndim != 2 or values.shape[1] != 2 or len(values) < 2
                    or not np.isfinite(values).all() or np.any(values <= 0)
                    or np.any(np.diff(values[:, 0]) <= 0)):
                raise ValueError(f"Invalid mass-radius curve {label}.")
            color, linestyle = (model_styles or {}).get(label, (f"C{index % 10}", "-"))
            low_mass = max(mass_limits[0], values[0, 0])
            high_mass = min(mass_limits[1], values[-1, 0])
            if high_mass <= low_mass:
                raise ValueError(f"Mass-radius curve {label} does not overlap the displayed mass range.")
            sampled_mass = np.linspace(low_mass, high_mass, 500)
            sampled_radius = PchipInterpolator(values[:, 0], values[:, 1])(sampled_mass)
            curves[label], = axes[0].plot(sampled_mass, sampled_radius, color=color,
                                          ls=linestyle, lw=2, label=label)
        axes[0].set(xlabel=r"Mass [$M_\oplus$]", ylabel=r"Radius [$R_\oplus$]",
                    xlim=mass_limits, ylim=radius_limits)
        axes[0].set_xticks([2.5, 5, 7.5, 10, 12.5, 15, 17.5, 20])
        if radius_band is not None:
            axes[0].axhspan(*radius_band, color="#d5b95e", alpha=.15, zorder=-5)
        ordinary = axes[0].errorbar([], [], xerr=np.empty((2, 0)), yerr=np.empty((2, 0)),
                                    fmt="o", color=foreground, ms=3, lw=.5, alpha=.5)
        emphasized = axes[0].errorbar([], [], xerr=np.empty((2, 0)), yerr=np.empty((2, 0)),
                                      fmt="o", color="#e4a834", ms=9, lw=1.2)
        radius_only_markers = None
        radius_only_errors = []
        if radius_only:
            # This position is an annotation lane, not a mass coordinate.
            radius_only_x = .025
            radius_only_transform = blended_transform_factory(
                axes[0].transAxes, axes[0].transData)
            radius_only_markers = axes[0].scatter(
                np.full(len(radius_only), radius_only_x),
                [planet["radius"] for planet in radius_only],
                transform=radius_only_transform, marker="D", s=70,
                color="#e4a834", edgecolor=foreground, linewidth=1,
                zorder=5, clip_on=False,
            )
            radius_only_markers.set_gid("radius-only-planets")
            for planet in radius_only:
                radius, error_low = planet["radius"], planet["radius_error"][0]
                error_high = planet["radius_error"][1]
                error_line, = axes[0].plot(
                    [radius_only_x, radius_only_x],
                    [radius - error_low, radius + error_high],
                    transform=radius_only_transform, color="#e4a834",
                    linewidth=1.2, zorder=4, clip_on=False,
                )
                radius_only_errors.append(error_line)
            axes[0].text(.025, .98, "Radius only\nmass not measured",
                         transform=axes[0].transAxes, ha="left", va="top",
                         color="#e4a834", fontsize=11)
        clock = figure.text(.985, .76, "", ha="right", va="top", fontsize=18)
        count = figure.text(.085, .87, "", va="top", fontsize=18)
        highlight_legend_handle = Line2D(
            [], [], color="#e4a834", marker="o", linestyle="None", markersize=7,
            markeredgecolor=foreground,
        )
        measured_annotations = []
        for planet in measured_highlights:
            annotation = axes[0].annotate(
                planet["display_name"], (planet["mass"], planet["radius"]),
                xytext=(6, 5), textcoords="offset points", color="#e4a834",
                fontsize=11, zorder=6, clip_on=True,
            )
            annotation.set_visible(False)
            measured_annotations.append((annotation, planet["discovery_year"]))
        apply_plot_theme(figure, typeplotback)
        all_planets = plotted_planets + radius_only
        years = list(range(min(planet["discovery_year"] for planet in all_planets) - 1,
                           max(planet["discovery_year"] for planet in all_planets) + 1))

        def update(frame_index):
            year = years[frame_index]
            for artist, highlighted_group in ((ordinary, False), (emphasized, True)):
                selected = [planet for planet in plotted_planets
                            if planet["discovery_year"] <= year
                            and bool(planet.get("highlighted", False)) == highlighted_group]
                artist.lines[0].set_data([planet["mass"] for planet in selected],
                                         [planet["radius"] for planet in selected])
                horizontal = [[(planet["mass"] - planet["mass_error"][0], planet["radius"]),
                               (planet["mass"] + planet["mass_error"][1], planet["radius"])]
                              for planet in selected]
                vertical = [[(planet["mass"], planet["radius"] - planet["radius_error"][0]),
                             (planet["mass"], planet["radius"] + planet["radius_error"][1])]
                            for planet in selected]
                artist.lines[2][0].set_segments(horizontal)
                artist.lines[2][1].set_segments(vertical)
            if radius_only_markers is not None:
                visible = [planet["discovery_year"] <= year for planet in radius_only]
                offsets = [[radius_only_x, planet["radius"]] if show else [np.nan, np.nan]
                           for planet, show in zip(radius_only, visible)]
                radius_only_markers.set_offsets(offsets)
                for error_line, show in zip(radius_only_errors, visible):
                    error_line.set_visible(show)
            for annotation, discovery_year in measured_annotations:
                annotation.set_visible(discovery_year <= year)
            clock.set_text(f"{year}")
            count.set_text(
                f"{sum(planet['discovery_year'] <= year for planet in plotted_planets)} "
                "exoplanets with mass-radius measurements"
            )
            legend_handles = list(curves.values())
            legend_labels = list(curves)
            if any(planet["discovery_year"] <= year for planet in highlighted):
                legend_handles.append(highlight_legend_handle)
                legend_labels.append(highlight_label)
            axes[0].legend(
                handles=legend_handles, labels=legend_labels, loc="lower left",
                bbox_to_anchor=(0, 1.02), ncol=3, title=model_reference or None,
                frameon=True, fancybox=True, framealpha=1, facecolor=background,
                edgecolor=foreground, labelcolor=foreground,
            )
            axes[0].get_legend().get_title().set_color(foreground)
            return (clock, count)

        return figure, update, years, curves


def create_mass_radius_figure(models, planets, highlighted=(), *, typeplotback="white",
                             highlight_label="Highlighted hosts", model_reference="",
                             catalog_reference="NASA Exoplanet Archive", model_styles=None,
                             mass_limits=(.5, 20.5), radius_limits=(1.1, 4.2), radius_band=None):
    """Return a static figure with all curves and measured planets visible."""
    figure, update, years, _ = _mass_radius_scene(
        models, planets, highlighted, typeplotback=typeplotback, highlight_label=highlight_label,
        model_reference=model_reference, catalog_reference=catalog_reference,
        model_styles=model_styles, mass_limits=mass_limits, radius_limits=radius_limits,
        radius_band=radius_band)
    update(len(years) - 1)
    return figure


def create_discovery_animation(models, planets, highlighted=(), *, typeplotback="white",
                               highlight_label="Highlighted hosts", model_reference="",
                               catalog_reference="NASA Exoplanet Archive", model_styles=None,
                               mass_limits=(.5, 20.5), radius_limits=(1.1, 4.2),
                               variant="timeseries_radiusmass", emphasis_models=None,
                               radius_band=None):
    """Return ``figure, animation, frame_labels`` for discovery or model emphasis.

    Discovery mode keeps every model fixed and reveals current measurements by
    year. Temperature mode keeps every data point fixed and cycles through the
    caller's ``emphasis_models`` labels. No host or model family is required.
    """
    if variant not in ("timeseries_radiusmass", "temperature"):
        raise ValueError("variant must be timeseries_radiusmass or temperature")
    if variant == "temperature" and (not emphasis_models or not set(emphasis_models) <= set(models)):
        raise ValueError("Temperature mode requires valid emphasis_models labels.")
    figure, reveal, years, curves = _mass_radius_scene(
        models, planets, highlighted, typeplotback=typeplotback, highlight_label=highlight_label,
        model_reference=model_reference, catalog_reference=catalog_reference,
        model_styles=model_styles, mass_limits=mass_limits, radius_limits=radius_limits,
        radius_band=radius_band)
    if variant == "timeseries_radiusmass":
        update, frames = reveal, years
    else:
        frames = list(emphasis_models)

        def update(frame_index):
            reveal(len(years) - 1)
            for label, line in curves.items():
                line.set_alpha(1 if label == frames[frame_index] else .28)
                line.set_linewidth(3.2 if label == frames[frame_index] else 1)
            figure.texts[0].set_text(frames[frame_index])
            return tuple(curves.values())

    update(0)
    animation = FuncAnimation(figure, update, frames=len(frames), interval=600, blit=False)
    return figure, animation, frames


def load_mass_radius_models(directory=None, *, download=False, mass_range=(3, 20)):
    """Load five Zeng et al. (2019) model tables, retaining their source hashes.

    The default cache is under ``PERGAMON_PATH/data/mass_radius``. Downloads
    fill missing files only. Renderers also accept arbitrary caller-owned models.
    """
    directory = Path(directory) if directory is not None else Path(get_data_path()) / "mass_radius"
    if len(mass_range) != 2 or not 0 < mass_range[0] < mass_range[1]:
        raise ValueError("Invalid model mass range.")
    models, sources = {}, {}
    for label, filename in ZENG_MODELS.items():
        target = directory / filename
        if not target.is_file():
            if not download:
                raise FileNotFoundError(f"Missing {target}; enable download once.")
            print(f"Reading from {ZENG_BASE_URL + filename}...")
            with urlopen(ZENG_BASE_URL + filename, timeout=60) as response:
                content = response.read()
            directory.mkdir(parents=True, exist_ok=True)
            write_bytes(target, content)
        content = read_bytes(target)
        values = np.loadtxt(BytesIO(content), ndmin=2)
        values = values[(values[:, 0] >= mass_range[0]) & (values[:, 0] <= mass_range[1])]
        if (len(values) < 2 or values.shape[1] != 2 or not np.isfinite(values).all()
                or np.any(values <= 0) or np.any(np.diff(values[:, 0]) <= 0)):
            raise ValueError(f"Invalid model table {target}.")
        models[label] = values
        sources[filename] = {"url": ZENG_BASE_URL + filename, "sha256": file_sha256(target)}
    return models, sources


def read_discovery_inputs(directory=None, download=False, *, highlight_hosts=(),
                          radius_range=(1.16, 4.12), **selection):
    """Read a hashed archive snapshot with configurable selection and highlights.

    No highlighted system is required. Existing cache bytes are never refreshed
    silently. Different radius domains require a separate cache directory.
    """
    if len(radius_range) != 2 or not 0 < radius_range[0] < radius_range[1]:
        raise ValueError("Invalid radius range.")
    directory = Path(directory) if directory is not None else Path(get_data_path()) / "mass_radius"
    table_path = directory / "timeseries_radiusmass_archive.csv"
    metadata_path = table_path.with_suffix(".json")
    query = ARCHIVE_QUERY.replace("between 1.16 and 4.12",
                                  f"between {radius_range[0]:g} and {radius_range[1]:g}")
    url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode(
        {"query": query, "format": "csv"})
    if not table_path.is_file():
        if not download:
            raise FileNotFoundError(f"Missing {table_path}; enable download once.")
        print(f"Reading from {url}...")
        with urlopen(url, timeout=90) as response:
            content = response.read()
        rows = list(csv.DictReader(StringIO(content.decode("utf-8-sig"))))
        planets, _ = select_discovery_planets(rows, highlight_hosts=highlight_hosts,
                                              radius_range=radius_range, **selection)
        if not planets:
            raise ValueError("Archive response contains no selected measured planets.")
        directory.mkdir(parents=True, exist_ok=True)
        write_bytes(table_path, content)
        write_json(metadata_path, {"url": url, "query": query,
                                    "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                                    "sha256": file_sha256(table_path)})
    metadata = read_json(metadata_path)
    if metadata["sha256"] != file_sha256(table_path) or metadata["query"] != query:
        raise ValueError("Discovery-table provenance does not match the cached input.")
    content = read_bytes(table_path)
    rows = list(csv.DictReader(StringIO(content.decode("utf-8-sig"))))
    planets, highlighted = select_discovery_planets(rows, highlight_hosts=highlight_hosts,
                                                    radius_range=radius_range, **selection)
    return planets, highlighted, metadata


def write_mass_radius_series(models, planets, highlighted=(), output_directory=None, *,
                            typeplotback="white", typefileplot="png",
                            variant="timeseries_radiusmass", stem=None,
                            overwrite=False, source_provenance=None, **plot_options):
    """Save a static PNG/PDF or GIF plus final frame and a provenance manifest.

    Default filenames contain a UTC timestamp under Pergamon's visuals folder.
    Explicit stems support project adapters. Existing outputs are refused unless
    ``overwrite=True`` is explicitly requested. Return the JSON-compatible manifest.
    """
    if typefileplot not in ("png", "pdf") or typeplotback not in ("white", "dark"):
        raise ValueError("Invalid figure format or background.")
    if variant not in ("static", "timeseries_radiusmass", "temperature"):
        raise ValueError("Invalid mass-radius variant.")
    stamp = utc_microsecond_timestamp()
    stem = stem if stem is not None else f"{variant}_{typeplotback}_{stamp}"
    if not isinstance(stem, str) or not stem or Path(stem).name != stem or stem in (".", ".."):
        raise ValueError("stem must be a filename without directory components.")
    directory = Path(output_directory) if output_directory is not None else Path(get_visuals_path())
    preview_path = directory / f"{stem}.{typefileplot}"
    metadata_path = directory / f"{stem}.json"
    animation_path = directory / f"{stem}.gif"
    outputs = [preview_path, metadata_path] + ([] if variant == "static" else [animation_path])
    if not overwrite:
        for output in outputs:
            if output.exists():
                raise FileExistsError(f"Refusing to overwrite {output}.")
    original_source = file_sha256(__file__)
    if variant == "static":
        figure = create_mass_radius_figure(models, planets, highlighted,
                                           typeplotback=typeplotback, **plot_options)
        frames = []
    else:
        figure, animation, frames = create_discovery_animation(
            models, planets, highlighted, typeplotback=typeplotback, variant=variant, **plot_options)
    directory.mkdir(parents=True, exist_ok=True)
    try:
        if variant != "static":
            print(f"Writing to {animation_path}...")
            animation.save(animation_path, writer=PillowWriter(fps=2), dpi=120,
                           savefig_kwargs={"facecolor": figure.get_facecolor()})
            animation._func(len(frames) - 1)
        print(f"Writing to {preview_path}...")
        figure.savefig(preview_path, dpi=300, facecolor=figure.get_facecolor())
    finally:
        plt.close(figure)
    if file_sha256(__file__) != original_source:
        raise RuntimeError("Mass-radius renderer changed during generation.")
    figures = [preview_path] + ([] if variant == "static" else [animation_path])
    highlighted_names = {planet["name"] for planet in planets}
    plotted_planets = list(planets) + [
        planet for planet in highlighted
        if "mass" in planet and planet["name"] not in highlighted_names
    ]
    manifest = {
        "version": variant, "renderer_module": __name__, "source_sha256": original_source,
        "generated_utc": datetime.now(timezone.utc).isoformat(), "typeplotback": typeplotback,
        "years": frames if variant == "timeseries_radiusmass" else [],
        "frame_labels": frames,
        "frame_counts": ([sum(planet["discovery_year"] <= year for planet in plotted_planets) for year in frames]
                         if variant == "timeseries_radiusmass" else []),
        "measured_planets": plotted_planets, "highlighted_planets": highlighted,
        "provenance": source_provenance or {},
        "scope": "Current measurements revealed by discovery year, not historical mass-measurement availability. Highlighted measured planets use gold circles; radius-only hosts use gold diamonds in an axes-relative lane.",
        "figure_sha256": {output.name: file_sha256(output) for output in figures},
    }
    write_json(metadata_path, manifest)
    return manifest