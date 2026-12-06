"""Selected exoplanet features, preserving missing values and catalog identity."""

from datetime import datetime, timezone
from io import BytesIO
from itertools import combinations
import math
from pathlib import Path
import re
from urllib.parse import urlencode
from urllib.request import urlopen

import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import Normalize
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, MaxNLocator, NullFormatter
import numpy as np
import pandas as pd
from tdpy.plotting import apply_plot_theme, plot_background_colors
from tdpy.paths import utc_microsecond_timestamp
from tdpy.serialization import file_sha256, read_bytes, read_json, write_bytes, write_json
from tdpy.verbosity import print

from .paths import get_data_path, get_visuals_path


FEATURES = {
    "radius": ("pl_rade", "pl_radelim", r"Radius [$R_\oplus$]"),
    "mass": ("pl_bmasse", "pl_bmasselim", r"Mass [$M_\oplus$]"),
    "equilibrium_temperature": ("pl_eqt", "pl_eqtlim", "Equilibrium temperature [K]"),
    "age": ("st_age", "st_agelim", "Host-star age [Gyr]"),
    "orbital_period": ("pl_orbper", "pl_orbperlim", "Orbital period [d]"),
    "inclination": ("pl_orbincl", "pl_orbincllim", "Orbital inclination [deg]"),
}


def prepare_exoplanet_population(data, features, *, source="nasa", selection=None,
                                 highlight_hosts=("HD 108236", "TOI-1233"),
                                 feature_definitions=None):
    """Normalize NASA composite-planet or TOI columns without inventing features.

    Rows are unique planets/candidates. Limits and nonfinite values are missing.
    Only true measured masses are accepted. Each plot applies its own available-
    feature mask, so missing masses do not remove a planet's measured radius.
    ``selection`` maps feature names to inclusive lower/upper bounds.
    """
    definitions = FEATURES | dict(feature_definitions or {})
    if any(len(specification) != 3 for specification in definitions.values()):
        raise ValueError("Feature definitions require column, limit column (or None), and axis label.")
    features = tuple(features)
    if not features or len(set(features)) != len(features) or not set(features) <= set(definitions):
        raise ValueError(f"features must be unique names from {tuple(definitions)}")
    if source not in ("nasa", "toi"):
        raise ValueError("source must be nasa or toi")
    frame = pd.DataFrame(data).copy(deep=True)
    identity = "pl_name" if source == "nasa" else "toi"
    if identity not in frame or frame[identity].isna().any() or frame[identity].duplicated().any():
        raise ValueError("Population rows require unique nonmissing planet/candidate identifiers.")
    result = pd.DataFrame(index=frame.index)
    result["name"] = (frame[identity].astype(str) if source == "nasa" else
                      "TOI-" + frame[identity].astype(str).str.removeprefix("TOI-"))
    if result["name"].str.strip().eq("").any() or result["name"].duplicated().any():
        raise ValueError("Normalized population identifiers must be unique and nonblank.")
    host = frame.get("hostname", pd.Series("", index=frame.index)).astype("string")
    result["highlighted"] = (host.isin(highlight_hosts)
                              | result["name"].str.match(r"^TOI-1233(?:\.|\s|$)", na=False))
    if source == "nasa":
        years = pd.to_numeric(frame.get("disc_year", pd.Series(np.nan, index=frame.index)), errors="coerce")
    else:
        dates = pd.to_datetime(frame.get("toi_created", pd.Series(None, index=frame.index)),
                               errors="coerce", utc=True).dt.normalize()
        years = dates.dt.year
        result["discovery_date"] = dates.where(years.between(1900, 2100))
    result["discovery_year"] = years.where(np.isfinite(years) & years.between(1900, 2100)
                                            & years.eq(np.floor(years)))
    for feature in set(features) | set(selection or {}):
        if feature not in definitions:
            raise ValueError(f"Unknown selection feature {feature}")
        column, limit, _ = definitions[feature]
        values = pd.to_numeric(frame.get(column, pd.Series(np.nan, index=frame.index)), errors="coerce")
        if limit in frame:
            values = values.where(pd.to_numeric(frame[limit], errors="coerce").eq(0))
        if feature == "mass":
            provenance = frame.get("pl_bmassprov", pd.Series("", index=frame.index))
            values = values.where(provenance.eq("Mass"))
        valid = np.isfinite(values)
        if feature in FEATURES:
            valid &= values.ge(0) if feature in ("age", "inclination") else values.gt(0)
        if feature == "inclination":
            valid &= values.le(180)
        result[feature] = values.where(valid)
    for feature, bounds in (selection or {}).items():
        if len(bounds) != 2 or (bounds[0] is not None and bounds[1] is not None and bounds[0] > bounds[1]):
            raise ValueError("Selection bounds must be ordered lower/upper pairs.")
        keep = result[feature].notna()
        if bounds[0] is not None:
            keep &= result[feature].ge(bounds[0])
        if bounds[1] is not None:
            keep &= result[feature].le(bounds[1])
        result = result.loc[keep]
    return result.reset_index(drop=True)


def load_population_catalog(source="nasa", *, cache_directory=None, download=False,
                            feature_definitions=None):
    """Return a cached NASA composite-planet or TOI table with query and hash metadata.

    Downloads fill missing snapshots only. TOIs are candidates and retain their
    dispositions. The two sources are never silently combined or crossmatched.
    """
    if source not in ("nasa", "toi"):
        raise ValueError("source must be nasa or toi")
    directory = Path(cache_directory) if cache_directory is not None else Path(get_data_path()) / "population_visualization"
    table = directory / f"population_{source}.csv"
    metadata = table.with_suffix(".json")
    if source == "nasa":
        columns = ["pl_name", "hostname", "tic_id", "disc_year", "pl_bmassprov"]
        for column, flag, _ in (FEATURES | dict(feature_definitions or {})).values():
            columns.append(column)
            if flag is not None:
                columns.append(flag)
        query = f"select {','.join(dict.fromkeys(columns))} from pscomppars"
    else:
        query = ("select toi,tid,toipfx,tfopwg_disp,toi_created,pl_rade,pl_radelim,"
                 "pl_eqt,pl_eqtlim,pl_orbper,pl_orbperlim from toi")
    url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urlencode({"query": query, "format": "csv"})
    if not table.exists():
        if not download:
            raise FileNotFoundError(f"Missing {table}; use download=True once.")
        print(f"Reading from {url}...")
        with urlopen(url, timeout=120) as response:
            content = response.read()
        frame = pd.read_csv(BytesIO(content), dtype={"toi": "string"} if source == "toi" else None)
        if frame.empty or ("pl_name" if source == "nasa" else "toi") not in frame:
            raise ValueError("Archive response is empty or lacks population identities.")
        directory.mkdir(parents=True, exist_ok=True)
        write_bytes(table, content)
        write_json(metadata, {"source": source, "query": query, "url": url,
                               "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                               "sha256": file_sha256(table)})
    provenance = read_json(metadata)
    if provenance["query"] != query or provenance["sha256"] != file_sha256(table):
        raise ValueError("Population cache and provenance disagree.")
    frame = pd.read_csv(BytesIO(read_bytes(table)), dtype={"toi": "string"} if source == "toi" else None)
    frame.attrs["population_provenance"] = provenance
    return frame


def _feature_geometry(population, feature, scale, bins, label):
    values = population[feature].to_numpy(dtype=float)
    finite = values[np.isfinite(values)]
    if scale not in ("linear", "log"):
        raise ValueError("Feature scales must be linear or log.")
    if scale == "log":
        finite = finite[finite > 0]
    if len(finite):
        lower, upper = float(finite.min()), float(finite.max())
        if lower == upper:
            lower, upper = (lower / 1.2, upper * 1.2) if scale == "log" else (lower - .5, upper + .5)
    else:
        lower, upper = ((.1, 1.) if scale == "log" else (0., 1.))
    edges = np.geomspace(lower, upper, bins + 1) if scale == "log" else np.linspace(lower, upper, bins + 1)
    bounds = (lower / 1.08, upper * 1.08) if scale == "log" else (
        lower - .05 * (upper - lower), upper + .05 * (upper - lower))
    return {"scale": scale, "edges": edges, "bounds": bounds, "label": label}


def _feature_mask(population, features, geometry):
    mask = np.ones(len(population), dtype=bool)
    for feature in features:
        values = population[feature].to_numpy(dtype=float)
        mask &= np.isfinite(values)
        if geometry[feature]["scale"] == "log":
            mask &= values > 0
    return mask


def _format_feature_axis(axis, configuration, coordinate):
    target = axis.xaxis if coordinate == "x" else axis.yaxis
    lower, upper = configuration["edges"][[0, -1]]
    if configuration["scale"] == "log":
        if upper / lower < 50:
            ticks = MaxNLocator(nbins=4).tick_values(lower, upper)
            target.set_major_locator(FixedLocator(ticks[(ticks >= lower) & (ticks <= upper)]))
            target.set_major_formatter(FuncFormatter(lambda value, position: f"{value:g}"))
        else:
            target.set_major_locator(LogLocator(numticks=4))
        target.set_minor_formatter(NullFormatter())
    else:
        target.set_major_locator(MaxNLocator(nbins=4))


def _histogram_panel(axis, population, feature, geometry, foreground):
    config = geometry[feature]
    valid = _feature_mask(population, (feature,), geometry)
    edges = config["edges"]
    counts = np.histogram(population.loc[valid, feature], bins=edges)[0]
    bars = axis.bar(edges[:-1], counts, width=np.diff(edges), align="edge",
                    color=foreground, alpha=.65)
    highlights = axis.scatter([], [], s=70, color="#e4a834", edgecolor=foreground,
                               transform=axis.get_xaxis_transform(), zorder=4)
    axis.set(xlabel=config["label"], ylabel="Catalog entries per bin", xlim=config["bounds"],
             ylim=(0, max(1, counts.max(initial=0)) * 1.18))
    axis.set_xscale(config["scale"])
    _format_feature_axis(axis, config, "x")
    axis.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
    label = axis.text(.97, .94, "", ha="right", va="top", transform=axis.transAxes)
    if not valid.any():
        axis.text(.5, .5, "No reported\nvalues", ha="center", transform=axis.transAxes)

    def update(active):
        visible = valid & active
        counts = np.histogram(population.loc[visible, feature], bins=edges)[0]
        for rectangle, count in zip(bars, counts):
            rectangle.set_height(count)
        highlighted = visible & population["highlighted"].to_numpy(dtype=bool)
        values = population.loc[highlighted, feature].to_numpy(dtype=float)
        highlights.set_offsets(np.column_stack((values, np.full(len(values), .04))))
        label.set_text(f"N = {visible.sum()}")

    return update, valid


def _scatter_panel(axis, population, features, geometry, foreground, *, four=False,
                   show_count=True):
    x_feature, y_feature = features[:2]
    valid = _feature_mask(population, features, geometry)
    selected = population.loc[valid]
    ordinary = axis.scatter([], [], s=16, color=foreground, alpha=.5, linewidths=0)
    highlighted = axis.scatter([], [], s=70, color="#e4a834", edgecolor=foreground,
                                linewidths=.9, zorder=5)
    axis.set(xlabel=geometry[x_feature]["label"], ylabel=geometry[y_feature]["label"],
             xlim=geometry[x_feature]["bounds"], ylim=geometry[y_feature]["bounds"])
    axis.set_xscale(geometry[x_feature]["scale"])
    axis.set_yscale(geometry[y_feature]["scale"])
    _format_feature_axis(axis, geometry[x_feature], "x")
    _format_feature_axis(axis, geometry[y_feature], "y")
    sizes = np.full(len(population), 16.)
    colors = None
    if four:
        size_feature, color_feature = features[2:]
        size_values = selected[size_feature].to_numpy(dtype=float)
        transform = np.log10 if geometry[size_feature]["scale"] == "log" else lambda values: values
        if len(size_values):
            transformed = transform(size_values)
            span = np.ptp(transformed)
            sizes[valid] = 18 + 112 * ((transformed - transformed.min()) / span if span > 0 else .5)
        colors = population[color_feature].to_numpy(dtype=float)
        color_values = colors[valid]
        lower, upper = ((float(color_values.min()), float(color_values.max()))
                        if len(color_values) else (0., 1.))
        if lower == upper:
            lower, upper = lower - .5, upper + .5
        for artist in (ordinary, highlighted):
            artist.set_cmap("viridis")
            artist.set_norm(Normalize(lower, upper))
        axis.figure.colorbar(ordinary, ax=axis, pad=.025, label=geometry[color_feature]["label"])
        if len(size_values):
            values = np.unique(np.quantile(size_values, [0, .5, 1]))
            lower_size, upper_size = transform(size_values).min(), transform(size_values).max()
            span = upper_size - lower_size
            areas = 18 + 112 * ((transform(values) - lower_size) / span if span > 0 else np.full(len(values), .5))
            handles = [axis.scatter([], [], s=area, facecolor="none", edgecolor=foreground)
                       for area in areas]
            legend = axis.legend(handles, [f"{value:.2g}" for value in values],
                                 title=f"Marker area: {geometry[size_feature]['label']}",
                                 loc="lower left", bbox_to_anchor=(0, 1.02), ncol=3,
                                 frameon=True, fancybox=True, framealpha=1)
            axis.add_artist(legend)
    label = axis.text(.97, .95, "", ha="right", va="top", transform=axis.transAxes)
    if not valid.any():
        axis.text(.5, .5, "No jointly\navailable values", ha="center", transform=axis.transAxes)

    def update(active):
        visible = valid & active
        gold = population["highlighted"].to_numpy(dtype=bool)
        for artist, mask, multiplier in ((ordinary, visible & ~gold, 1),
                                          (highlighted, visible & gold, 3)):
            artist.set_offsets(population.loc[mask, [x_feature, y_feature]].to_numpy(dtype=float))
            artist.set_sizes(sizes[mask] * multiplier if four else np.full(mask.sum(), 70 if multiplier == 3 else 16))
            if four:
                artist.set_array(colors[mask])
        label.set_text(f"N = {visible.sum()}" if show_count else "")

    return update, valid


def _population_figure(population, features, geometry, kind, source, typeplotback,
                       font_size, *, show_context=True):
    _, foreground = plot_background_colors(typeplotback)
    updates, masks = [], []
    if kind == "corner":
        count = len(features)
        figure, axes = plt.subplots(count, count, figsize=(2.65 * count + 1, 2.65 * count + 1),
                                    squeeze=False)
        figure.subplots_adjust(left=.1, right=.97,
                       bottom=max(.12, 1.5 / figure.get_figheight()),
                       top=.88, hspace=.45, wspace=.45)
        for row, y_feature in enumerate(features):
            for column, x_feature in enumerate(features):
                axis = axes[row, column]
                if column > row:
                    axis.set_visible(False)
                    continue
                update, mask = (_histogram_panel(axis, population, x_feature, geometry, foreground)
                                if row == column else
                                _scatter_panel(axis, population, (x_feature, y_feature), geometry,
                                               foreground, show_count=show_context))
                updates.append(update)
                masks.append(mask)
    else:
        figure, axis = plt.subplots(figsize=(8.5, 6))
        figure.subplots_adjust(left=.14, right=.94 if kind != "four" else .88, bottom=.18,
                               top=.78 if kind == "four" else .86)
        update, mask = (_histogram_panel(axis, population, features[0], geometry, foreground)
                        if kind == "histogram" else
                        _scatter_panel(axis, population, features, geometry, foreground,
                                       four=kind == "four", show_count=show_context))
        updates, masks = [update], [mask]
    clock = None
    if show_context:
        title = "Confirmed planets" if source == "nasa" else "TESS Objects of Interest"
        figure.suptitle(title, y=.985, fontsize=font_size + 2)
        clock = figure.text(.985, .965, "", ha="right", va="top", fontsize=font_size)
        note = "NASA Exoplanet Archive | Selected catalog entries, not occurrence rates"
        figure.text(.02, .025, note, fontsize=font_size)
        if population["highlighted"].any():
            figure.text(.02, .06,
                        "TOI-1233 / HD 108236: larger markers; omitted only where required features are missing",
                        fontsize=font_size)
    apply_plot_theme(figure, typeplotback)

    def update(moment=None):
        chronology = "discovery_year" if source == "nasa" else "discovery_date"
        active = (np.ones(len(population), dtype=bool) if moment is None else
                  population[chronology].le(moment).fillna(False).to_numpy(dtype=bool))
        for draw in updates:
            draw(active)
        if clock is not None:
            clock.set_text("" if moment is None else
                           f"Discovery year {moment}" if source == "nasa" else
                           f"TOI identification date {moment:%Y-%m-%d}")

    update()
    return figure, update, masks


def visualize_exoplanet_population(features=("radius", "mass", "equilibrium_temperature", "age"),
                                   *, source="nasa", data=None, selection=None,
                                   output_directory=None, cache_directory=None, download=False,
                                   highlight_hosts=("HD 108236", "TOI-1233"),
                                   scales=None, bins=20, typeplotback="white", typefileplot="png",
                                   animated=True, time_tag=None, font_size=10,
                                   feature_definitions=None, show_context=True):
    """Export corner, pairwise, histogram, and N-choose-4 population views.

    Four-feature combinations follow input order as x, y, marker area, and color.
    Every static view has a separate ``_timeseries.gif`` when ``animated=True``.
    Axes, bins, size mapping, and color range stay fixed across frames. Missing
    discovery dates remain in static plots but not animations. TOI dates refer to
    catalog creation rather than planet discovery. No missing feature is imputed.
    Return paths, selected rows, and a source-hashed manifest with per-view counts.
    """
    features = tuple(features)
    if typeplotback not in ("white", "dark") or typefileplot not in ("png", "pdf"):
        raise ValueError("Invalid output format or background.")
    if isinstance(bins, bool) or not isinstance(bins, int) or bins < 2:
        raise ValueError("bins must be an integer >=2")
    time_tag = time_tag or utc_microsecond_timestamp()
    if not isinstance(time_tag, str) or not re.fullmatch(r"\d{8}_\d{6}(?:_\d{6})?", time_tag):
        raise ValueError("time_tag must be YYYYMMDD_HHMMSS with optional microseconds")
    if data is None:
        data = load_population_catalog(source, cache_directory=cache_directory, download=download,
                        feature_definitions=feature_definitions)
    provenance = dict(getattr(data, "attrs", {}).get("population_provenance", {}))
    population = prepare_exoplanet_population(data, features, source=source, selection=selection,
                                              highlight_hosts=highlight_hosts,
                                              feature_definitions=feature_definitions)
    if population.empty:
        raise ValueError("The population selection contains no rows.")
    scales = dict(scales or {})
    definitions = FEATURES | dict(feature_definitions or {})
    geometry = {feature: _feature_geometry(population, feature, scales.get(feature, "linear"), bins,
                                           definitions[feature][2])
                for feature in features}
    chronology = "discovery_year" if source == "nasa" else "discovery_date"
    dated = population[chronology].dropna()
    if animated and dated.empty:
        raise ValueError("Discovery/catalog dates are required for animations.")
    if source == "nasa":
        moments = list(range(int(dated.min()) - 1, int(dated.max()) + 1)) if len(dated) else []
    else:
        moments = sorted(dated.unique())
        if moments:
            moments.insert(0, moments[0] - pd.Timedelta(days=1))
    specifications = [("corner", features)]
    specifications += [("histogram", (feature,)) for feature in features]
    specifications += [("pairwise", pair) for pair in combinations(features, 2)]
    specifications += [("four", group) for group in combinations(features, 4)]
    directory = Path(output_directory) if output_directory is not None else Path(get_visuals_path()) / "population"
    stem = f"exoplanet_population_{source}_{time_tag}"
    paths = []
    for kind, group in specifications:
        suffix = kind if kind == "corner" else f"{kind}_{'_'.join(group)}"
        paths.append((kind, group, directory / f"{stem}_{suffix}.{typefileplot}",
                      directory / f"{stem}_{suffix}_timeseries.gif"))
    manifest_path = directory / f"{stem}_manifest.json"
    catalog_path = directory / f"{stem}_selected.csv"
    expected = [manifest_path, catalog_path]
    for _, _, static, animation in paths:
        expected.append(static)
        if animated:
            expected.append(animation)
    for output in expected:
        if output.exists() or output.is_symlink():
            raise FileExistsError(f"Refusing to overwrite {output}")
    original_hash = file_sha256(__file__)
    directory.mkdir(parents=True, exist_ok=True)
    print(f"Writing to {catalog_path}...")
    population.to_csv(catalog_path, index=False)
    views = []
    with plt.rc_context({"font.size": font_size, "axes.labelsize": font_size,
                         "axes.titlesize": font_size, "xtick.labelsize": font_size,
                         "ytick.labelsize": font_size, "legend.fontsize": font_size,
                         "axes.grid": False}):
        for kind, group, static_path, animation_path in paths:
            figure, update, masks = _population_figure(
                population, group, geometry, kind, source, typeplotback, font_size,
                show_context=show_context)
            try:
                print(f"Writing to {static_path}...")
                figure.savefig(static_path, dpi=300, facecolor=figure.get_facecolor())
                if animated:
                    update(moments[0])
                    animation = FuncAnimation(figure, lambda index: update(moments[index]),
                                               frames=len(moments), interval=500, blit=False)
                    print(f"Writing to {animation_path}...")
                    animation.save(animation_path, writer=PillowWriter(fps=2), dpi=90,
                                   savefig_kwargs={"facecolor": figure.get_facecolor()})
            finally:
                plt.close(figure)
            valid = np.logical_or.reduce(masks)
            views.append({"kind": kind, "features": group, "static": str(static_path),
                          "animation": str(animation_path) if animated else None,
                          "eligible_rows": int(valid.sum()),
                          "highlighted_rows": int((valid & population["highlighted"]).sum()),
                          "frame_counts": [int((valid & population[chronology].le(moment).fillna(False)).sum())
                                           for moment in moments] if animated else []})
    if file_sha256(__file__) != original_hash:
        raise RuntimeError("Population renderer changed during generation.")
    manifest = {"features": features, "source": source, "source_sha256": original_hash,
                "feature_definitions": {feature: definitions[feature] for feature in features},
                "provenance": provenance, "selection": selection or {}, "selected_rows": len(population),
                "undated_rows": int(population[chronology].isna().sum()),
                "highlighted_rows": int(population["highlighted"].sum()),
                "chronology": "discovery year" if source == "nasa" else "TOI identification date",
                "years": moments if source == "nasa" else [moment.year for moment in moments],
                "dates": [] if source == "nasa" else [moment.strftime("%Y-%m-%d") for moment in moments],
                "scales": {feature: config["scale"] for feature, config in geometry.items()},
                "histogram_edges": {feature: config["edges"].tolist() for feature, config in geometry.items()},
                "four_feature_roles": "Input-combination order gives x, y, marker area, color; highlights have 3x marker area.",
                "views": views, "selected_catalog": str(catalog_path),
                "files": {output.name: file_sha256(output) for output in expected if output != manifest_path}}
    write_json(manifest_path, manifest)
    return {"manifest": manifest_path, "catalog": catalog_path, "views": views,
            "population": population}