"""Synthetic pairing, ordering and map-reduction checks for v2.1 additions."""
import json
from pathlib import Path
import numpy as np
import pytest
from scipy import stats
from scipy.io import savemat
from analysis.extended_data.reward_core import holm, paired
from analysis.extended_data.reward import condition_means, run
from analysis.extended_data.method_maps import group_maps, correlations


def test_pairing_removes_shared_subject_intercept():
    r = np.random.default_rng(91)
    shared = r.normal(0, 1000, (50, 3)); d = r.normal(.2, .7, (50, 3))
    a = paired(shared+d, shared, np.random.default_rng(1), 999, 499)
    b = paired(d, d*0, np.random.default_rng(1), 999, 499)
    np.testing.assert_allclose(a['paired_t'], stats.ttest_rel(shared+d, shared).statistic)
    np.testing.assert_allclose(a['ci_low'], b['ci_low'], atol=1e-12)
    np.testing.assert_array_equal(a['signflip_p'], b['signflip_p'])


def test_holm_and_contrast_reversal():
    np.testing.assert_allclose(holm([.03, .001, .04]), [.06, .003, .06])
    d = np.random.default_rng(21).normal(.3, 1, (40, 3))
    a = paired(d, d*0, np.random.default_rng(2), 999, 499)
    b = paired(-d, d*0, np.random.default_rng(2), 999, 499)
    np.testing.assert_array_equal(a['signflip_p'], b['signflip_p'])
    np.testing.assert_allclose(a['ci_low'], -b['ci_high'])


def test_condition_mask_rejects_absent_condition():
    with pytest.raises(AssertionError, match='Missing condition'):
        condition_means(np.ones((5, 9, 2)), np.zeros(9))


def test_welford_maps_equal_direct_sample_standardization():
    x = np.random.default_rng(3).normal(size=(13, 37, 4, 2))
    np.testing.assert_allclose(group_maps(iter(x)),
        x.mean(0)/(x.std(0, ddof=1)+np.finfo(float).eps), atol=1e-14)


def test_method_motif_order_and_signed_correlation():
    y = np.arange(20, dtype=float)
    x = np.empty((20, 4, 3))
    signs = np.array([[1, -1, 1, -1], [-1, 1, -1, 1], [1, 1, -1, -1]])
    for m in range(3):
        for k in range(4): x[:, k, m] = signs[m, k]*y + 17*m+k
    np.testing.assert_allclose(correlations(x, y), signs, atol=1e-14)
    with pytest.raises(AssertionError): correlations(x, y*0)


def test_reward_end_to_end_and_no_overwrite(tmp_path):
    g = tmp_path/'group';g.mkdir(); prefix='tfMRI_GUESSING_AP'
    n, t = 8, 32; e = np.tile(np.arange(t)%3, (n, 1))
    st = np.zeros((2, 3, n))
    savemat(g/f'{prefix}_EVs.mat', dict(Events=e, Stim_Type_subs=st))
    savemat(g/f'{prefix}_SubList.mat', dict(subjectList=np.array([f's{i}' for i in range(n)], dtype=object)))
    r = np.random.default_rng(9)
    for metric, pre in [('numPattern','Num'),('sizePattern','Size')]:
        savemat(g/f'task-{prefix}_{metric}_global_LR_COF.mat',
                {pre+k: r.normal(size=(n,t)) for k in ['Source','Sink','CCVortex','CVortex']})
    savemat(g/f'task-{prefix}_orderParam_global_LR_COF.mat', dict(order_param_global=r.normal(size=(n,t))))
    c = dict(group=str(g), output_dir=str(tmp_path/'result'), n_input=n,n_selected=n,
             n_frames=t,edge_trim=1,seed=20261153,permutations=99,bootstrap=99)
    f = tmp_path/'config.json';f.write_text(json.dumps(c))
    rows = run(f)
    assert len(rows)==27 and all(x['n']==n for x in rows)
    assert (tmp_path/'result/provenance.json').is_file()
    with pytest.raises(FileExistsError): run(f)


def test_figure_map_has_all_figures_and_resolvable_files():
    root=Path(__file__).resolve().parents[2]
    m=json.loads((root/'docs/FIGURE_MAP.json').read_text())
    assert set(x['figure'] for x in m['entries']) == {f'Fig. {i}' for i in range(1,7)} | {f'ED{i}' for i in range(1,13)}
    for row in m['entries']:
        for f in row['code']: assert (root/f).is_file(), (row['figure'],f)
