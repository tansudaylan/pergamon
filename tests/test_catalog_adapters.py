import json

import numpy as np
import pytest

from pergamon import catalogs


@pytest.mark.parametrize('dtype', [np.float32, np.float64, np.int64, np.uint64])
def test_toi_catalog_tess_epochs_use_shared_integer_reference(dtype):
    import ast
    from importlib import import_module
    from pathlib import Path
    from types import SimpleNamespace
    from unittest.mock import Mock
    from tdpy.astro import tess_bjd_reference
    from tdpy.verbosity import print

    main = import_module('pergamon.main')
    source_path = Path(main.__file__)
    print(f'Reading from {source_path}...')
    tree = ast.parse(source_path.read_text(), filename=str(source_path))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and any(isinstance(target, ast.Subscript) and isinstance(target.slice, ast.Constant)
                           and target.slice.value == 'epocmtraplantess' for target in node.targets)]
    assert len(assignments) == 1
    epochs = np.array([2457000, 2458000, 2459000], dtype=dtype)  # [BJD day]
    original = epochs.copy()
    state = SimpleNamespace(dictpopl={'totl': {'epocmtracomp': [epochs]}})
    assert main.tess_bjd_reference is tess_bjd_reference
    shared = Mock(wraps=tess_bjd_reference)
    namespace = {'gdat': state, 'strgelem': 'comp', 'tess_bjd_reference': shared}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source_path), 'exec'), namespace)
    actual = state.dictpopl['totl']['epocmtraplantess']
    expected = epochs - 2457000
    np.testing.assert_array_equal(actual, expected)
    assert actual.dtype == expected.dtype
    np.testing.assert_array_equal(epochs, original)
    shared.assert_called_once_with()


@pytest.mark.parametrize('dtype', [np.int64, np.float32, np.float64])
def test_toi_depth_radius_ratio_reuses_tdpy(dtype):
    import ast
    from pathlib import Path
    from unittest.mock import Mock
    import pergamon.catalogs as catalogs
    from tdpy.exoplanet import radius_ratio_from_transit_depth
    from tdpy.verbosity import print

    source = Path(catalogs.__file__)
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    call = next(node for node in ast.walk(tree) if isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name) and node.func.id == 'radius_ratio_from_transit_depth')
    depth = np.array([0, 4, 25], dtype=dtype)
    original = depth.copy()
    assert catalogs.radius_ratio_from_transit_depth is radius_ratio_from_transit_depth
    shared = Mock(wraps=radius_ratio_from_transit_depth)
    result = eval(compile(ast.Expression(call), str(source), 'eval'),
                  {'dicttoii': {'depttrancomp': [depth]}, 'radius_ratio_from_transit_depth': shared})
    expected = np.sqrt(depth * 1e-3)
    np.testing.assert_array_equal(result, expected)
    assert result.dtype == expected.dtype
    np.testing.assert_array_equal(depth, original)
    shared.assert_called_once_with(depth, depth_scale=1e-3)


def test_toi_catalog_tess_epoch_uses_tdpy():
    import subprocess
    import sys

    code = '''
import tdpy.astro
import tdpy.util
assert callable(tdpy.astro.tess_bjd_reference)
from pergamon.main import tess_bjd_reference
assert tess_bjd_reference() == 2457000
assert type(tess_bjd_reference()) is int
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_tic_catalog_first_read_and_cached_read_have_identical_value_label_contract(monkeypatch, tmp_path):
    monkeypatch.setenv('PERGAMON_PATH', str(tmp_path))
    monkeypatch.delenv('EPHESOS_PATH', raising=False)
    rows = [{'ID': 12, 'ra': 10.0, 'dec': -20.0, 'Tmag': 5.0, 'rad': 0.8, 'mass': 0.9}]
    calls = []

    def query(request):
        calls.append(request)
        return [], json.dumps({'data': rows})

    monkeypatch.setattr(catalogs, 'quer_mast', query)
    first = catalogs.retr_dictpopltic8('TIC_m060', typeverb=0)
    cached = catalogs.retr_dictpopltic8('TIC_m060', typeverb=0)

    assert len(calls) == 1
    assert calls[0]['service'] == 'Mast.Catalogs.Filtered.Tic.Rows'
    assert calls[0]['params']['columns'] == 'ID, ra, dec, Tmag, rad, mass'
    assert calls[0]['params']['filters'] == [
        {'paramName': 'Tmag', 'values': [{'min': -100.0, 'max': 6.0}]}
    ]
    assert first.keys() == cached.keys()
    for name in first:
        np.testing.assert_array_equal(first[name][0], cached[name][0])
        assert first[name][1] == cached[name][1]
    assert first['radistar'][1] == r'$R_{\odot}$'


def test_host_catalog_groups_planets_and_roundtrips_companion_arrays(monkeypatch, tmp_path):
    monkeypatch.setenv('PERGAMON_PATH', str(tmp_path))
    monkeypatch.delenv('EPHESOS_PATH', raising=False)
    values = {
        'namestar': ['host', 'host', 'other'], 'radistar': [1.0, 1.0, 0.5],
        'massstar': [1.0, 1.0, 0.5], 'booltran': [True, False, True],
        'epocmtracomp': [1.0, 2.0, 3.0], 'pericomp': [3.0, 10.0, 4.0],
        'duratrantotl': [1.0, np.nan, 2.0], 'radicomp': [1.0, 2.0, 1.5],
        'masscomp': [1.0, 8.0, 3.0],
    }
    monkeypatch.setattr(catalogs, 'retr_dictexar', lambda: {name: [np.asarray(data), ''] for name, data in values.items()})

    first = catalogs.retr_dicthostplan('exar', typeverb=0)
    cached = catalogs.retr_dicthostplan('exar', typeverb=0)

    np.testing.assert_array_equal(first['numbplanstar'], [2, 1])
    np.testing.assert_array_equal(first['numbplantranstar'], [1, 1])
    for actual, expected in zip(cached['pericomp'], first['pericomp']):
        np.testing.assert_array_equal(actual, expected)


def test_toi_matching_and_faint_star_selection_use_value_arrays(monkeypatch):
    catalog = {'TICID': [np.array([12, 34]), ''], 'TOIID': [np.array([8.01, 9.01]), ''],
               'strgcomm': [np.array(['found in faint-star QLP search', 'other']), ''],
               'nametoii': [np.array(['TOI-8.01', 'TOI-9.01']), '']}
    monkeypatch.setattr(catalogs, 'retr_dicttoii', lambda **kwargs: catalog)

    assert catalogs.retr_toiitici(12, typeverb=0) == 8
    np.testing.assert_array_equal(catalogs.retr_toiifstr(), ['8.01'])


def test_missing_local_target_returns_none_before_derived_calculations(monkeypatch):
    import pandas as pd

    monkeypatch.setattr(catalogs.pd, 'read_csv', lambda *args, **kwargs: pd.DataFrame({'hostname': ['known']}))
    assert catalogs.retr_dictexar('unknown', typeverb=0) is None