from types import SimpleNamespace

import numpy as np
import pytest

from pergamon.vetting_workflow import synthetic_target_truth, validated_classification


def test_vetting_initialization_reuses_local_timestamp(monkeypatch):
    import ast
    from datetime import datetime
    from pathlib import Path
    from unittest.mock import Mock
    import pergamon.vetting_workflow as workflow
    import tdpy.paths as paths
    from tdpy.verbosity import print

    source = Path(workflow.__file__)
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text())
    assignment, = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and len(node.targets) == 1 and isinstance(node.targets[0], ast.Attribute)
                   and node.targets[0].attr == 'strgtimestmp']
    instant = datetime(2026, 3, 8, 1, 59, 59)
    clock = Mock(wraps=datetime)
    clock.now.return_value = instant
    monkeypatch.setattr(paths, 'datetime', clock)
    assert workflow.local_second_timestamp is paths.local_second_timestamp
    shared = Mock(wraps=paths.local_second_timestamp)
    state = SimpleNamespace()
    exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(source), 'exec'),
         {'gdat': state, 'local_second_timestamp': shared})
    assert state.strgtimestmp == instant.strftime('%Y%m%d_%H%M%S')
    assert type(state.strgtimestmp) is str
    shared.assert_called_once_with()
    clock.now.assert_called_once_with()


def test_vetting_plot_offset_reuses_tess_epoch():
    import ast
    from pathlib import Path
    from unittest.mock import Mock
    import pergamon.vetting_workflow as workflow
    from tdpy.astro import tess_bjd_reference
    from tdpy.verbosity import print

    source = Path(workflow.__file__)
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    assignment = next(node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                      and any(isinstance(target, ast.Attribute) and target.attr == 'timeoffs'
                              for target in node.targets))
    assert workflow.tess_bjd_reference is tess_bjd_reference
    shared = Mock(wraps=tess_bjd_reference)
    state = SimpleNamespace()
    exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(source), 'exec'),
         {'gdat': state, 'tess_bjd_reference': shared})
    assert state.timeoffs == 2457000.0
    assert type(state.timeoffs) is float
    shared.assert_called_once_with()


def test_synthetic_truth_uses_each_class_local_target_including_negatives():
    def population(first, second):
        return {
            'listnamefeatbody': ['massstar'], 'listnamefeatlimbonly': ['masscomp'],
            'dictpopl': {
                'star': {'star_SyntheticPopulation_All': {'massstar': [np.array(first), '']}},
                'comp': {'compstar_SyntheticPopulation_All': {'masscomp': [np.array(second), '']}},
            },
        }

    state = SimpleNamespace(
        listnameclastruetype=['PlanetarySystem', 'StellarBinary'],
        dictindxtarg={'PlanetarySystem': np.array([0, 1]), 'StellarBinary': np.array([2, 3])},
        dicttroy={'true': {'PlanetarySystem': population([1, 2], [10, 20]),
                           'StellarBinary': population([3, 4], [30, 40])}},
        namepoplstartotl='star_SyntheticPopulation_All',
        namepoplcomptotl='compstar_SyntheticPopulation_All',
    )
    assert [synthetic_target_truth(state, index)['masscomp'].tolist() for index in range(4)] == [[10], [20], [30], [40]]
    assert synthetic_target_truth(state, 3)['typemodl'] == 'StellarBinary'


def test_miletos_classification_requires_real_complete_results():
    result = {'boolcalclspe': False, 'boolsrchboxsperi': False,
              'boolsrchoutlperi': True, 'boolposianls': [True, False],
              'dictoutlperi': {'minmfrddtimeoutlsort': [0.07], 'boolposi': True}}
    assert validated_classification(result, 2).tolist() == [True, False]
    for invalid in ({}, {**result, 'dictoutlperi': {}},
                    {**result, 'dictoutlperi': {'boolposi': np.nan}},
                    {**result, 'boolsrchoutlperi': False, 'boolposianls': [True]}):
        with pytest.raises(ValueError, match='classification'):
            validated_classification(invalid, 2)


@pytest.mark.parametrize('lspe, boxs, expected', [
    (False, True, [False, True]),
    (True, False, [True, False]),
    (True, True, [True, False, False, True]),
])
def test_detector_classification_uses_only_enabled_miletos_slots(lspe, boxs, expected):
    result = {'boolcalclspe': lspe, 'boolsrchboxsperi': boxs,
              'boolsrchoutlperi': False,
              'boolposianls': np.array([False, True, False, True])}
    assert validated_classification(result, len(expected)).tolist() == expected
    with pytest.raises(ValueError, match='classification'):
        validated_classification({**result, 'boolposianls': [False]}, len(expected))


def test_balanced_worker_analyzes_each_synthetic_class(monkeypatch):
    import pergamon.vetting_workflow as main

    def population(stellar_mass):
        return {'listnamefeatbody': ['massstar'], 'listnamefeatlimbonly': ['masscomp'],
                'dictpopl': {'star': {'star_SyntheticPopulation_All': {'massstar': [np.array([stellar_mass]), '']}},
                             'comp': {'compstar_SyntheticPopulation_All': {'masscomp': [np.array([5.0]), '']}}}}

    state = SimpleNamespace(
        listindxtarg=[np.array([0, 1])], boolsimusome=True, indxtypeclastrue=range(1),
        boolreletarg=[[False, False]], dictindxtarg={'rele': [np.array([0])],
                                                       'PlanetarySystem': np.array([0]),
                                                       'StellarBinary': np.array([1])},
        listnameclastruetype=['PlanetarySystem', 'StellarBinary'],
        dicttroy={'true': {'PlanetarySystem': population(1.0),
                           'StellarBinary': population(2.0)}},
        namepoplstartotl='star_SyntheticPopulation_All',
        namepoplcomptotl='compstar_SyntheticPopulation_All',
        typepopl='SyntheticPopulation', labltarg=['planet', 'binary'],
        strgtarg=['planet', 'binary'], numbtarget=2, numbtarg=2,
        numbtargplot=0, boolplotmile=False, numbtarganimtrue=0,
        dictmileinptglob={}, indxdatatser=[], listlablinst=[],
    )
    calls = []

    def analyze(**inputs):
        calls.append(inputs['dicttrue'])
        positive = inputs['dicttrue']['typemodl'] == 'PlanetarySystem'
        return {'boolcalclspe': False, 'boolsrchboxsperi': False,
                'boolsrchoutlperi': True,
                'dictoutlperi': {'boolposi': positive,
                                 'minmfrddtimeoutlsort': [0.05 if positive else 0.5]}}

    monkeypatch.setattr(main, '_get_miletos', lambda: SimpleNamespace(init=analyze))
    main.mile_work(state, 0)
    assert [item['typemodl'] for item in calls] == ['PlanetarySystem', 'StellarBinary']
    assert state.booltargproc.tolist() == [True, True]
    assert state.boolpositarg[0].tolist() == [True, False]
    assert state.boolpositarg[1].tolist() == [False, True]