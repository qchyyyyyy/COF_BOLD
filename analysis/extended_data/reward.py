"""ED9b/d/f: adopted 626-participant paired sign-flip analysis, Holm27."""
import argparse
import csv
import numpy as np
from ..common.io import Inputs, dump, load_config, output_directory, path
from ..common.matlab import read_mat, scalar_string, subject_list
from .reward_core import paired


def condition_means(a, events):
    if events.ndim == 1:
        events = np.broadcast_to(events, a.shape[:2])
    values, counts = [], []
    for k in range(3):
        mask = events == k
        count = mask.sum(1)
        assert (count > 0).all(), 'Missing condition'
        values.append(np.einsum('ntm,nt->nm', a, mask)/count[:, None])
        counts.append(count)
    return np.stack(values, 1), np.stack(counts, 1)


def run(filename):
    c = load_config(filename); inputs = Inputs(c)
    group = path(c, 'group'); prefix = 'tfMRI_GUESSING_AP'
    def read(suffix):
        return read_mat(inputs.add(group / (prefix + suffix)))
    e = read('_EVs.mat')
    sidfile = inputs.add(group / (prefix + '_SubList.mat'))
    ids = [scalar_string(v) for v in subject_list(sidfile).ravel()]
    events = np.asarray(e['Events'], float); st = np.asarray(e['Stim_Type_subs'], float)
    assert events.shape == (c['n_input'], c['n_frames'])
    assert len(ids) == c['n_input'] and len(set(ids)) == len(ids)
    assert st.ndim == 3 and st.shape[1:] == (3, c['n_input'])
    assert np.isfinite(events).all() and np.isfinite(st).all()
    assert set(np.unique(events)) <= {0., 1., 2.}
    settings = st[:, 2, :]
    keep = ((settings-settings.mean(1, keepdims=True))**2).sum(0) < 1
    assert keep.sum() == c['n_selected'], 'Historical common-order selection differs'
    motifs = ['Source', 'Sink', 'CCVortex', 'CVortex']; arrays = []
    for metric, pre in [('numPattern', 'Num'), ('sizePattern', 'Size')]:
        v = read_mat(inputs.add(group / f'task-{prefix}_{metric}_global_LR_COF.mat'))
        arrays.extend(np.asarray(v[pre + name], float) for name in motifs)
    v = read_mat(inputs.add(group / f'task-{prefix}_orderParam_global_LR_COF.mat'))
    arrays.append(np.asarray(v['order_param_global'], float))
    assert all(v.shape == events.shape and np.isfinite(v).all() for v in arrays)
    a = np.stack(arrays, axis=2); trim = c['edge_trim']
    assert 0 < trim < c['n_frames']/2
    sl = slice(trim, -trim)
    values, counts = condition_means(a[keep, sl], events[keep].mean(0)[sl])
    names = [('PQ', m) for m in motifs] + [('PS', m) for m in motifs] + [('OP', 'Global')]
    contrasts = [('Control-Fixation', 1, 0), ('Task-Fixation', 2, 0), ('Task-Control', 2, 1)]
    x = np.concatenate([values[:, hi, :] for _, hi, _ in contrasts], 1)
    y = np.concatenate([values[:, lo, :] for _, _, lo in contrasts], 1)
    result = paired(x, y, np.random.default_rng(c['seed']), c['permutations'], c['bootstrap'])
    out = output_directory(c); rows = []
    for ci, (contrast, _, _) in enumerate(contrasts):
        for mi, (metric, motif) in enumerate(names):
            j = ci*9 + mi
            rows.append(dict(metric=metric, motif=motif, contrast=contrast, n=len(x),
                             **{k: float(v[j]) for k, v in result.items()}))
    with (out / 'comparisons.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    dump(out / 'summary.json', dict(n=len(x), comparisons=27, family_adjusted=False,
         condition_frame_counts_min=counts.min(0), condition_frame_counts_max=counts.max(0),
         source_row_identity='Inherited from the common SubList; arrays have no embedded IDs.'))
    inputs.finish(out)
    return rows


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--config', required=True)
    run(p.parse_args().config)
