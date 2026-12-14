"""The diagnostic callback must not alter predictions or existing callbacks."""
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import pytest


scripts = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(scripts))
spec = importlib.util.spec_from_file_location('colabfold_trace_under_test', scripts/'run_colabfold_trace.py')
trace = importlib.util.module_from_spec(spec)
spec.loader.exec_module(trace)


def result():
    return {'plddt': np.array([80, 90, 20], dtype=np.float16),
            'predicted_aligned_error': np.array([[0, 1, 10], [1, 0, 12], [10, 12, 0]], dtype=np.float16),
            'ptm': np.float16(.7), 'iptm': np.float16(.5), 'tol': np.float16(2)}


def test_trace_preserves_prediction_identity_and_existing_callback(tmp_path):
    output = result()
    feature = {'asym_id': np.array([1, 1, 2])}
    events = []

    class Model:
        def predict(self, feat, random_seed=0, return_representations=False, callback=None):
            assert feat is feature and random_seed == 23 and return_representations
            callback(output, 0)
            callback(output, 1)
            return output, 1

    trace.install_trace(Model, tmp_path)

    def existing_callback(value, recycle):
        assert value is output
        events.append(recycle)
        value.pop('tol', None)  # ColabFold itself removes this at recycle zero.

    returned, recycle = Model().predict(feature, 23, True, existing_callback)
    assert returned is output and recycle == 1 and events == [0, 1]
    rows = [json.loads(line) for line in (tmp_path/'recycles.jsonl').read_text().splitlines()]
    assert rows[0]['tol'] == 2 and rows[1]['tol'] is None
    assert rows[0]['chain_confidence']['2']['mean_plddt'] == 20
    assert returned['plddt'].dtype == np.float16
    assert returned['predicted_aligned_error'].dtype == np.float16


def test_failed_prediction_keeps_earlier_recycles_and_propagates_error(tmp_path):
    class Model:
        def predict(self, feat, random_seed=0, return_representations=False, callback=None):
            callback(result(), 0)
            raise RuntimeError('simulated inference failure')

    trace.install_trace(Model, tmp_path)
    with pytest.raises(RuntimeError, match='simulated inference failure'):
        Model().predict({'asym_id': np.array([1, 1, 2])}, random_seed=17)
    assert (tmp_path/'call001_seed17_r0_scores.json').is_file()


@pytest.mark.parametrize('bad', ['nonfinite', 'wrong_chain_length'])
def test_invalid_trace_is_not_reported_as_valid(tmp_path, bad):
    output = result()
    feat = {'asym_id': np.array([1, 1, 2])}
    if bad == 'nonfinite':
        output['plddt'][0] = np.nan
    else:
        feat['asym_id'] = np.array([1, 2])
    with pytest.raises(ValueError):
        trace.write_trace(output, feat, tmp_path, 1, 17, 0)
    assert list(tmp_path.iterdir()) == []
