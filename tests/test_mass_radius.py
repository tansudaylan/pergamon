import copy

from matplotlib.backends.backend_agg import FigureCanvasAgg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from pergamon.mass_radius import (
    create_discovery_animation, create_mass_radius_figure, select_discovery_planets,
    write_mass_radius_series,
)


def example_rows():
    common = {"disc_year": 2020, "pl_rade": 2., "pl_radeerr1": .1,
              "pl_radeerr2": -.1, "pl_radelim": 0, "pl_bmasse": 5.,
              "pl_bmasseerr1": 1., "pl_bmasseerr2": -1., "pl_bmasselim": 0}
    return [dict(common, pl_name="Other b", hostname="Other", pl_bmassprov="Mass"),
            dict(common, pl_name="Custom c", hostname="Custom", pl_bmassprov="M-R relationship")]


def test_selection_accepts_dataframes_and_configurable_highlights():
    rows = example_rows()
    original = copy.deepcopy(rows)
    planets, highlighted = select_discovery_planets(pd.DataFrame(rows), highlight_hosts=["Custom"])
    assert [planet["name"] for planet in planets] == ["Other b"]
    assert [planet["name"] for planet in highlighted] == ["Custom c"]
    assert "mass" not in highlighted[0]
    assert rows == original


@pytest.mark.parametrize("theme", ["white", "dark"])
def test_arbitrary_models_and_no_highlighted_host(theme):
    planets, _ = select_discovery_planets(example_rows())
    models = {"User model": np.array([[1., 1.], [10., 3.]])}
    figure, animation, years = create_discovery_animation(models, planets, typeplotback=theme)
    FigureCanvasAgg(figure)
    figure.canvas.draw()
    assert len(figure.axes) == 1
    assert len(figure.axes[0].containers[0].lines[0].get_xdata()) == 0
    animation._func(len(years) - 1)
    assert len(figure.axes[0].containers[0].lines[0].get_xdata()) == 1
    model_line = figure.axes[0].lines[0]
    assert len(model_line.get_xdata()) == 500
    assert model_line.get_xdata()[0] == pytest.approx(1.0)
    assert model_line.get_xdata()[-1] == pytest.approx(10.0)
    np.testing.assert_allclose(
        np.interp(models["User model"][:, 0], model_line.get_xdata(), model_line.get_ydata()),
        models["User model"][:, 1],
    )
    plt.close(figure)


def test_static_and_temperature_variants():
    planets, highlights = select_discovery_planets(example_rows(), highlight_hosts=["Custom"])
    models = {"Cool": np.array([[1., 1.], [10., 2.]]),
              "Hot": np.array([[1., 2.], [10., 3.]])}
    figure = create_mass_radius_figure(models, planets, highlights, highlight_label="Custom")
    assert len(figure.axes[0].containers[0].lines[0].get_xdata()) == 1
    plt.close(figure)
    figure, animation, labels = create_discovery_animation(
        models, planets, variant="temperature", emphasis_models=["Cool", "Hot"])
    FigureCanvasAgg(figure)
    figure.canvas.draw()
    animation._func(1)
    assert labels == ["Cool", "Hot"]
    assert figure.axes[0].lines[1].get_alpha() == 1
    assert figure.axes[0].lines[0].get_alpha() == .28
    plt.close(figure)


def test_radius_only_highlights_share_the_main_mass_radius_axes():
    planets, highlights = select_discovery_planets(
        example_rows(), highlight_hosts=["Custom"])
    figure = create_mass_radius_figure(
        {"Cool": np.array([[1., 1.], [10., 2.]]),
         "Hot": np.array([[1., 2.], [10., 3.]])},
        planets, highlights, highlight_label="Custom",
    )
    assert len(figure.axes) == 1
    labels = [text.get_text().lower() for text in figure.findobj() if hasattr(text, "get_text")]
    assert any("mass not measured" in label for label in labels)
    plt.close(figure)


def test_discovery_animation_reveals_radius_only_markers_on_main_axes():
    planets, highlights = select_discovery_planets(
        example_rows(), highlight_hosts=["Custom"])
    figure, animation, years = create_discovery_animation(
        {"Cool": np.array([[1., 1.], [10., 2.]]),
         "Hot": np.array([[1., 2.], [10., 3.]])},
        planets, highlights,
    )
    FigureCanvasAgg(figure)
    figure.canvas.draw()
    assert len(figure.axes) == 1
    radius_only = next(collection for collection in figure.axes[0].collections
                       if collection.get_gid() == "radius-only-planets")
    animation._func(0)
    assert np.isnan(np.asarray(radius_only.get_offsets(), dtype=float)).all()
    animation._func(len(years) - 1)
    offsets = np.asarray(radius_only.get_offsets(), dtype=float)
    np.testing.assert_allclose(offsets[:, 0], [.025])
    np.testing.assert_allclose(offsets[:, 1], [highlights[0]["radius"]])
    assert figure.texts[0].get_text() == str(years[-1])
    assert figure.axes[0].get_legend()._ncols == 3
    plt.close(figure)


def test_discovery_animation_reveals_measured_highlights_with_asymmetric_errors():
    planets, _ = select_discovery_planets(example_rows())
    highlighted = [
        {"name": "TOI-1233 d", "display_name": "d", "discovery_year": 2021,
         "mass": 2.61, "mass_error": [1.42, 1.60], "radius": 2.610,
         "radius_error": [.035, .036], "highlighted": True,
         "mass_source": "Esmer et al., Table 4",
         "mass_annotation": "Planet d is marginally constrained."},
        {"name": "TOI-1233 f", "display_name": "f", "discovery_year": 2021,
         "mass": 1.37, "mass_error": [.97, 1.73], "radius": 1.827,
         "radius_error": [.05, .05], "highlighted": True,
         "mass_source": "Esmer et al., Table 4",
         "mass_annotation": "Planet f's mass posterior is upper-limit dominated."},
    ]
    figure, animation, years = create_discovery_animation(
        {"Cool": np.array([[1., 1.], [10., 2.]]),
         "Hot": np.array([[1., 2.], [10., 3.]])},
        planets, highlighted, typeplotback="dark",
    )
    FigureCanvasAgg(figure)
    figure.canvas.draw()
    axis = figure.axes[0]
    emphasized = axis.containers[1]
    animation._func(years.index(2020))
    assert len(emphasized.lines[0].get_xdata()) == 0
    assert "Highlighted hosts" not in {
        text.get_text() for text in axis.get_legend().get_texts()
    }
    animation._func(years.index(2021))
    np.testing.assert_allclose(emphasized.lines[0].get_xdata(), [2.61, 1.37])
    np.testing.assert_allclose(emphasized.lines[0].get_ydata(), [2.610, 1.827])
    assert {text.get_text() for text in axis.texts if text.get_visible()} >= {"d", "f"}
    np.testing.assert_allclose(
        emphasized.lines[2][0].get_segments()[0], [[1.19, 2.610], [4.21, 2.610]])
    np.testing.assert_allclose(
        emphasized.lines[2][0].get_segments()[1], [[.40, 1.827], [3.10, 1.827]])
    np.testing.assert_allclose(
        emphasized.lines[2][1].get_segments()[0], [[2.61, 2.575], [2.61, 2.646]])
    np.testing.assert_allclose(
        emphasized.lines[2][1].get_segments()[1], [[1.37, 1.777], [1.37, 1.877]])
    assert figure.texts[1].get_text() == "3 exoplanets with mass-radius measurements"
    assert figure.texts[0].get_position()[1] == pytest.approx(.76)
    assert figure.texts[1].get_position()[1] == pytest.approx(.87)
    assert "Highlighted hosts" in {
        text.get_text() for text in axis.get_legend().get_texts()
    }
    assert not any("NASA Exoplanet Archive" in text.get_text()
                   or "Gold circles mark" in text.get_text()
                   for text in figure.texts)
    assert not any(collection.get_gid() == "radius-only-planets"
                   for collection in axis.collections)
    figure.canvas.draw()
    from matplotlib.text import Text
    renderer = figure.canvas.get_renderer()
    legend = axis.get_legend()
    assert legend.get_frame().get_facecolor() == (0.0, 0.0, 0.0, 1.0)
    count_bounds = figure.texts[1].get_window_extent(renderer)
    legend_bounds = legend.get_window_extent(renderer)
    assert count_bounds.y0 >= legend_bounds.y1
    assert figure.texts[0].get_window_extent(renderer).y0 >= axis.get_window_extent(renderer).y1
    for text in figure.findobj(Text):
        if text.get_visible() and text.get_text():
            bounds = text.get_window_extent(renderer)
            assert bounds.x0 >= 0 and bounds.y0 >= 0
            assert bounds.x1 <= figure.bbox.x1 and bounds.y1 <= figure.bbox.y1
    plt.close(figure)


@pytest.mark.parametrize("stem", [None, "custom"])
def test_mass_radius_export_reuses_shared_generated_tag(tmp_path, monkeypatch, stem):
    from unittest.mock import Mock
    from pergamon import mass_radius
    from tdpy.paths import utc_microsecond_timestamp

    assert mass_radius.utc_microsecond_timestamp is utc_microsecond_timestamp
    tag = "20261124_120102_000003"
    shared_time = Mock(return_value=tag)
    monkeypatch.setattr(mass_radius, "utc_microsecond_timestamp", shared_time)
    planets, highlights = select_discovery_planets(example_rows(), highlight_hosts=["Custom"])
    models = {"Cool": np.array([[1., 1.], [10., 2.]])}
    write_mass_radius_series(models, planets, highlights, tmp_path, variant="static", stem=stem)
    shared_time.assert_called_once_with()
    expected_stem = stem if stem is not None else f"static_white_{tag}"
    assert (tmp_path / f"{expected_stem}.json").is_file()
    assert (tmp_path / f"{expected_stem}.png").is_file()


@pytest.mark.parametrize("variant", ["static", "timeseries_radiusmass", "temperature"])
def test_export_variants_preserve_inputs_and_refuse_overwrite(tmp_path, variant):
    import json
    from PIL import Image

    planets, highlights = select_discovery_planets(example_rows(), highlight_hosts=["Custom"])
    models = {"Cool": np.array([[1., 1.], [10., 2.]]),
              "Hot": np.array([[1., 2.], [10., 3.]])}
    original = copy.deepcopy(planets)
    options = {"emphasis_models": ["Cool", "Hot"]} if variant == "temperature" else {}
    result = write_mass_radius_series(models, planets, highlights, tmp_path, variant=variant,
                                      stem=variant, **options)
    assert result["renderer_module"] == "pergamon.mass_radius"
    assert json.loads((tmp_path / f"{variant}.json").read_text())["version"] == variant
    assert planets == original
    if variant != "static":
        with Image.open(tmp_path / f"{variant}.gif") as animation:
            assert animation.n_frames == 2
    snapshot = {output.name: output.read_bytes() for output in tmp_path.iterdir()}
    with pytest.raises(FileExistsError):
        write_mass_radius_series(models, planets, highlights, tmp_path, variant=variant,
                                  stem=variant, **options)
    assert snapshot == {output.name: output.read_bytes() for output in tmp_path.iterdir()}


def test_cached_inputs_use_pergamon_paths_and_remain_offline(tmp_path, monkeypatch):
    import csv
    import json
    from tdpy.serialization import file_sha256
    from pergamon import mass_radius

    monkeypatch.setenv("PERGAMON_PATH", str(tmp_path))
    cache = tmp_path / "data" / "mass_radius"
    cache.mkdir(parents=True)
    for filename in mass_radius.ZENG_MODELS.values():
        (cache / filename).write_text("1 1\n3 1.5\n10 3\n", encoding="utf-8")
    rows = example_rows()
    table = cache / "timeseries_radiusmass_archive.csv"
    with table.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    table.with_suffix(".json").write_text(json.dumps({
        "sha256": file_sha256(table), "query": mass_radius.ARCHIVE_QUERY,
        "url": "fixture", "retrieved_utc": "2026-11-03T00:00:00Z"}), encoding="utf-8")
    monkeypatch.setattr(mass_radius, "urlopen", lambda *args, **kwargs: pytest.fail("Cache replay made a network request"))
    models, sources = mass_radius.load_mass_radius_models()
    planets, highlighted, _ = mass_radius.read_discovery_inputs(highlight_hosts=["Custom"])
    assert len(models) == 5 and len(sources) == 5
    assert len(planets) == 1 and len(highlighted) == 1
    table.write_text(table.read_text() + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="provenance"):
        mass_radius.read_discovery_inputs()


def test_public_api_exports_and_pdf_output(tmp_path):
    import pergamon

    assert pergamon.create_discovery_animation is create_discovery_animation
    assert pergamon.create_mass_radius_figure is create_mass_radius_figure
    planets, _ = pergamon.select_discovery_planets(example_rows())
    models = {"Custom": np.array([[1., 1.], [10., 3.]])}
    pergamon.write_mass_radius_series(models, planets, output_directory=tmp_path,
                                      variant="static", typefileplot="pdf", stem="custom")
    assert (tmp_path / "custom.pdf").read_bytes().startswith(b"%PDF")


@pytest.mark.parametrize("options", [{"stem": "../outside"}, {"typefileplot": "jpeg"},
                                     {"variant": "unknown"}, {"typeplotback": "unknown"}])
def test_export_invalid_options_do_not_create_outputs(tmp_path, options):
    planets, _ = select_discovery_planets(example_rows())
    with pytest.raises(ValueError):
        write_mass_radius_series({"Custom": np.array([[1., 1.], [10., 3.]])},
                                  planets, output_directory=tmp_path, **options)
    assert not list(tmp_path.iterdir())