import numpy as np
import pandas as pd
import pytest

from pergamon.population_visualization import (
    FEATURES, _feature_geometry, _population_figure,
    prepare_exoplanet_population, visualize_exoplanet_population,
)


def catalog():
    return pd.DataFrame({
        "pl_name": ["HD 108236 b", "Other b", "Other c"],
        "hostname": ["HD 108236", "Other", "Other"], "disc_year": [2020, 2010, 2012],
        "pl_rade": [1.6, 2., 3.], "pl_radelim": [0, 0, 1],
        "pl_bmasse": [4., 5., 8.], "pl_bmassprov": ["M-R relationship", "Mass", "Msini"],
        "pl_bmasselim": [0, 0, 0], "pl_eqt": [1000., 700., 500.],
        "pl_eqtlim": [0, 0, 0], "st_age": [5., np.nan, 2.], "st_agelim": [0, 0, 0],
    })


def test_population_preserves_missing_features_and_highlights():
    data = catalog()
    original = data.copy(deep=True)
    result = prepare_exoplanet_population(data, ["radius", "mass", "equilibrium_temperature", "age"])
    assert result["radius"].notna().sum() == 2
    assert result["mass"].notna().sum() == 1
    assert result.loc[0, "highlighted"] and np.isnan(result.loc[0, "mass"])
    pd.testing.assert_frame_equal(data, original)


def test_toi_dates_and_missing_mass_age_are_explicit():
    data = pd.DataFrame({"toi": ["1233.01", "100.01"], "pl_rade": [2., 3.],
                         "pl_radelim": [0, 0], "toi_created": ["2020-01-02", "2019-02-01"]})
    result = prepare_exoplanet_population(data, ["radius", "mass", "age"], source="toi")
    assert result["discovery_year"].tolist() == [2020, 2019]
    assert result["discovery_date"].dt.strftime("%Y-%m-%d").tolist() == ["2020-01-02", "2019-02-01"]
    assert result["mass"].isna().all() and result["age"].isna().all()
    assert result.loc[0, "highlighted"]


def test_toi_animation_reveals_individual_identification_dates(tmp_path):
    import json
    from PIL import Image

    data = pd.DataFrame({"toi": ["1.01", "2.01", "3.01", "4.01"],
                         "pl_rade": [1., 2., 3., 4.], "pl_radelim": [0, 0, 0, 0],
                         "toi_created": ["2020-01-02", "2020-01-05", "2020-01-05", None]})
    result = visualize_exoplanet_population(["radius"], data=data, source="toi",
                                            output_directory=tmp_path, time_tag="20261129_120000")
    manifest = json.loads(result["manifest"].read_text())
    assert manifest["chronology"] == "TOI identification date"
    assert manifest["dates"] == ["2020-01-01", "2020-01-02", "2020-01-05"]
    assert manifest["undated_rows"] == 1
    for view in result["views"]:
        assert view["frame_counts"] == [0, 1, 3]
        with Image.open(view["animation"]) as animation:
            assert animation.n_frames == 3


def test_toi_date_updates_keep_geometry_and_exclude_undated_rows():
    import matplotlib.pyplot as plt

    data = pd.DataFrame({"toi": ["1.01", "2.01", "3.01"], "pl_rade": [1., 2., 3.],
                         "pl_radelim": [0, 0, 0],
                         "toi_created": ["2020-01-02", "2020-01-05", None]})
    population = prepare_exoplanet_population(data, ["radius"], source="toi")
    geometry = {"radius": _feature_geometry(population, "radius", "linear", 5, FEATURES["radius"][2])}
    figure, update, _ = _population_figure(population, ("radius",), geometry, "histogram", "toi", "white", 10)
    axis = figure.axes[0]
    limits = axis.get_xlim(), axis.get_ylim()
    assert sum(rectangle.get_height() for rectangle in axis.patches) == 3
    update(pd.Timestamp("2020-01-02", tz="UTC"))
    assert sum(rectangle.get_height() for rectangle in axis.patches) == 1
    update(pd.Timestamp("2020-01-05", tz="UTC"))
    assert sum(rectangle.get_height() for rectangle in axis.patches) == 2
    assert (axis.get_xlim(), axis.get_ylim()) == limits
    assert any(text.get_text() == "TOI identification date 2020-01-05" for text in figure.texts)
    plt.close(figure)


def test_feature_selection_and_bad_identity():
    result = prepare_exoplanet_population(catalog(), ["radius"], selection={"radius": (1, 1.8)})
    assert result["name"].tolist() == ["HD 108236 b"]
    with pytest.raises(ValueError):
        prepare_exoplanet_population(catalog(), ["radius", "radius"])
    with pytest.raises(ValueError):
        prepare_exoplanet_population(pd.concat([catalog(), catalog()]), ["radius"])


@pytest.mark.parametrize("theme", ["white", "dark"])
def test_native_scatter_and_histograms_reveal_years_with_fixed_geometry(theme):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    import matplotlib.pyplot as plt

    data = catalog()
    data.loc[0, "pl_bmassprov"] = "Mass"
    data.loc[1, "st_age"] = 2.
    population = prepare_exoplanet_population(data, ["radius", "mass", "equilibrium_temperature", "age"])
    geometry = {feature: _feature_geometry(population, feature, "linear", 5, FEATURES[feature][2])
                for feature in ("radius", "mass", "equilibrium_temperature", "age")}
    figure, update, _ = _population_figure(population, ("radius", "mass", "equilibrium_temperature", "age"),
                                          geometry, "four", "nasa", theme, 10)
    FigureCanvasAgg(figure)
    figure.canvas.draw()
    axis = figure.axes[0]
    limits = axis.get_xlim(), axis.get_ylim()
    assert axis.get_xlabel() == geometry['radius']['label']
    assert axis.get_ylabel() == geometry['mass']['label']
    assert figure.axes[1].get_ylabel() == geometry['age']['label']
    color_limits = axis.collections[0].norm.vmin, axis.collections[0].norm.vmax
    update(2009)
    assert len(axis.collections[0].get_offsets()) == 0
    update(2010)
    assert len(axis.collections[0].get_offsets()) == 1
    assert len(axis.collections[1].get_offsets()) == 0
    np.testing.assert_array_equal(axis.collections[0].get_offsets(), [[2., 5.]])
    np.testing.assert_array_equal(axis.collections[0].get_array(), [2.])
    np.testing.assert_array_equal(axis.collections[0].get_sizes(), [18.])
    update(2020)
    assert len(axis.collections[1].get_offsets()) == 1
    np.testing.assert_array_equal(axis.collections[1].get_offsets(), [[1.6, 4.]])
    np.testing.assert_array_equal(axis.collections[1].get_array(), [5.])
    assert axis.collections[1].get_sizes()[0] == pytest.approx(3 * 130)
    assert (axis.get_xlim(), axis.get_ylim()) == limits
    assert (axis.collections[0].norm.vmin, axis.collections[0].norm.vmax) == color_limits
    plt.close(figure)
    figure, update, _ = _population_figure(population, ("radius",), geometry, "histogram", "nasa", theme, 10)
    update(2010)
    assert sum(rectangle.get_height() for rectangle in figure.axes[0].patches) == 1
    update(2020)
    assert sum(rectangle.get_height() for rectangle in figure.axes[0].patches) == 2
    plt.close(figure)


def test_four_feature_export_counts_outputs_and_preserves_inputs(tmp_path):
    import json
    from PIL import Image, ImageChops
    import pergamon

    data = catalog()
    data.loc[0, "pl_bmassprov"] = "Mass"
    data.loc[1, "st_age"] = 2.
    data["disc_year"] = [2020, 2021, 2021]
    original = data.copy(deep=True)
    result = pergamon.visualize_exoplanet_population(data=data, output_directory=tmp_path,
                                                    time_tag="20261102_190000", bins=5)
    assert len(result["views"]) == 12
    assert sum(view["kind"] == "four" for view in result["views"]) == 1
    assert sum(view["kind"] == "pairwise" for view in result["views"]) == 6
    assert sum(view["kind"] == "histogram" for view in result["views"]) == 4
    manifest = json.loads(result["manifest"].read_text())
    assert manifest["years"] == [2019, 2020, 2021]
    for view in result["views"]:
        assert "_timeseries.gif" in view["animation"]
        with Image.open(view["animation"]) as animation:
            assert animation.n_frames == 3
            first = animation.convert("RGB").copy()
            animation.seek(2)
            assert ImageChops.difference(first, animation.convert("RGB")).getbbox()
    pd.testing.assert_frame_equal(data, original)
    hashes = {path.name: path.read_bytes() for path in tmp_path.iterdir()}
    with pytest.raises(FileExistsError):
        visualize_exoplanet_population(data=data, output_directory=tmp_path,
                                       time_tag="20261102_190000", bins=5)
    assert hashes == {path.name: path.read_bytes() for path in tmp_path.iterdir()}


def test_population_export_reuses_shared_generated_tag(tmp_path, monkeypatch):
    from pathlib import Path
    from unittest.mock import Mock
    from pergamon import population_visualization
    from tdpy.paths import utc_microsecond_timestamp

    assert population_visualization.utc_microsecond_timestamp is utc_microsecond_timestamp
    tag = "20261124_120102_000003"
    shared_time = Mock(return_value=tag)
    monkeypatch.setattr(population_visualization, "utc_microsecond_timestamp", shared_time)
    result = visualize_exoplanet_population(["radius"], data=catalog(), output_directory=tmp_path,
                                           animated=False, bins=4)
    shared_time.assert_called_once_with()
    assert tag in result["manifest"].name and tag in result["catalog"].name
    assert all(tag in Path(view["static"]).name for view in result["views"])
    with pytest.raises(FileExistsError):
        visualize_exoplanet_population(["radius"], data=catalog(), output_directory=tmp_path,
                                       animated=False, bins=4, time_tag=tag)
    shared_time.assert_called_once_with()


@pytest.mark.parametrize('suffix', [
    'selected.csv', 'manifest.json', 'corner.png', 'corner_timeseries.gif',
])
def test_population_export_refuses_dangling_output_symlinks(tmp_path, suffix):
    tag = '20261126_120000'
    output = tmp_path / f'exoplanet_population_nasa_{tag}_{suffix}'
    target = tmp_path / 'unrelated-target'
    output.symlink_to(target.name)
    with pytest.raises(FileExistsError, match='Refusing to overwrite'):
        visualize_exoplanet_population(['radius'], data=catalog(), output_directory=tmp_path,
                                       time_tag=tag, bins=4)
    assert output.is_symlink() and not target.exists()
    assert {path.name for path in tmp_path.iterdir()} == {output.name}


def test_custom_features_support_more_than_four_dimensions(tmp_path):
    data = catalog()
    data["custom_value"] = [1., 2., 3.]
    result = visualize_exoplanet_population(
        ["radius", "mass", "equilibrium_temperature", "age", "custom"], data=data,
        feature_definitions={"custom": ("custom_value", None, "Custom quantity [unit]")},
        animated=False, output_directory=tmp_path, time_tag="20261102_190001", bins=4)
    assert sum(view["kind"] == "four" for view in result["views"]) == 5


def test_log_feature_ticks_do_not_overlap_in_corner_panels():
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    population = prepare_exoplanet_population(catalog(), ["radius", "mass"])
    geometry = {feature: _feature_geometry(population, feature, "log", 5, FEATURES[feature][2])
                for feature in ("radius", "mass")}
    figure, _, _ = _population_figure(population, ("radius", "mass"), geometry, "corner", "nasa", "white", 10)
    FigureCanvasAgg(figure)
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    for axis in figure.axes:
        if not axis.get_visible():
            continue
        ticks = [label.get_window_extent(renderer) for label in axis.get_xticklabels()
                 if label.get_visible() and label.get_text()]
        for index, bounds in enumerate(ticks):
            assert all(not bounds.overlaps(other) for other in ticks[index + 1:])
    plt.close(figure)


@pytest.mark.parametrize("source", ["nasa", "toi"])
def test_source_cache_replays_offline_and_rejects_tampering(tmp_path, monkeypatch, source):
    from io import BytesIO
    from pergamon import population_visualization as visualization

    data = catalog() if source == "nasa" else pd.DataFrame({
        "toi": ["1233.01"], "toi_created": ["2020-01-02"], "pl_rade": [2.]})
    content = data.to_csv(index=False).encode()
    calls = []

    def retrieve(url, **kwargs):
        calls.append(url)
        return BytesIO(content)

    monkeypatch.setattr(visualization, "urlopen", retrieve)
    first = visualization.load_population_catalog(source, cache_directory=tmp_path, download=True)
    second = visualization.load_population_catalog(source, cache_directory=tmp_path)
    pd.testing.assert_frame_equal(first, second)
    assert len(calls) == 1
    target = tmp_path / f"population_{source}.csv"
    target.write_bytes(target.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="provenance"):
        visualization.load_population_catalog(source, cache_directory=tmp_path)


def test_missing_dates_remain_static_and_custom_signed_values_are_preserved(tmp_path):
    data = catalog()
    data["disc_year"] = np.nan
    data["metallicity"] = [-.5, 0., .5]
    features = {"metallicity": ("metallicity", None, "Metallicity [dex]")}
    selected = prepare_exoplanet_population(data, ["metallicity"], feature_definitions=features)
    assert selected["metallicity"].tolist() == [-.5, 0., .5]
    result = visualize_exoplanet_population(["metallicity"], data=data, feature_definitions=features,
                                            output_directory=tmp_path, animated=False,
                                            time_tag="20261102_190002")
    assert len(result["views"]) == 2
    with pytest.raises(ValueError, match="dates"):
        visualize_exoplanet_population(["radius"], data=data, output_directory=tmp_path,
                                       time_tag="20261102_190003")


def test_toi_prefix_aliases_cannot_duplicate_a_candidate():
    data = pd.DataFrame({"toi": ["1233.01", "TOI-1233.01"]})
    with pytest.raises(ValueError, match="Normalized"):
        prepare_exoplanet_population(data, ["radius"], source="toi")


@pytest.mark.parametrize("kind,features", [
    ("corner", ("radius", "mass", "age")),
    ("histogram", ("radius",)),
    ("pairwise", ("radius", "mass")),
    ("four", ("radius", "mass", "equilibrium_temperature", "age")),
])
def test_population_plot_layouts_fit_their_canvas(kind, features):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    population = prepare_exoplanet_population(catalog(), list(features))
    geometry = {feature: _feature_geometry(population, feature, "linear", 5, FEATURES[feature][2])
                for feature in features}
    figure, _, _ = _population_figure(population, features, geometry, kind, "nasa", "white", 10)
    FigureCanvasAgg(figure)
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    for axis in figure.axes:
        if axis.get_visible():
            bounds = axis.get_tightbbox(renderer)
            assert bounds.x0 >= 0 and bounds.y0 >= 0
            assert bounds.x1 <= figure.bbox.x1 and bounds.y1 <= figure.bbox.y1
    for text in figure.texts:
        bounds = text.get_window_extent(renderer)
        assert bounds.x0 >= 0 and bounds.y0 >= 0
        assert bounds.x1 <= figure.bbox.x1 and bounds.y1 <= figure.bbox.y1
    plt.close(figure)


def test_population_figure_can_leave_explanation_to_slide_bullets():
    import matplotlib.pyplot as plt

    features = ("radius", "mass")
    population = prepare_exoplanet_population(catalog(), list(features))
    geometry = {
        feature: _feature_geometry(population, feature, "linear", 5, FEATURES[feature][2])
        for feature in features
    }
    figure, _, _ = _population_figure(
        population, features, geometry, "pairwise", "nasa", "white", 10,
        show_context=False,
    )
    assert figure._suptitle is None
    assert not figure.texts
    assert all(axis.get_title() == "" for axis in figure.axes)
    plt.close(figure)