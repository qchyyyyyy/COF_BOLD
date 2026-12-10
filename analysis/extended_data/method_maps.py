"""ED7f: signed correlation of current OF/PG/COF task maps in MMP360.

This panel is descriptive. The main-text spin/Holm12 family remains in
analysis.spatial; do not replace it with a method-comparison correction family.
"""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from ..common.io import Inputs, dump, load_config, output_directory, path, resolve_path
from ..common.matlab import read_mat, scalar_string
from ..spatial.operators import operator


def group_maps(copes):
    mean = m2 = None
    n = 0
    for n, x in enumerate(copes, 1):
        x = np.asarray(x, float)
        assert x.ndim == 3 and x.shape[1:] == (4, 2) and np.isfinite(x).all()
        if mean is None:
            mean = np.zeros_like(x); m2 = np.zeros_like(x)
        assert x.shape == mean.shape
        delta = x-mean; mean += delta/n; m2 += delta*(x-mean)
    assert n > 1
    return mean / (np.sqrt(m2/(n-1)) + np.finfo(float).eps)


def correlations(regional, bold):
    assert regional.ndim == 3 and regional.shape[1:] == (4, 3)
    assert len(bold) == len(regional) and np.isfinite(regional).all() and np.isfinite(bold).all()
    assert np.std(bold) > 0 and (regional.std(axis=0) > 0).all()
    return np.array([[np.corrcoef(regional[:, k, m], bold)[0, 1]
                      for k in range(4)] for m in range(3)])


def run(filename):
    c = load_config(filename); inputs = Inputs(c)
    manifest = inputs.add(path(c, 'participant_files_csv'))
    with manifest.open(encoding='utf-8-sig', newline='') as f: rows = list(csv.DictReader(f))
    assert len(rows) == c['n_subjects'] and len({r['Subject'] for r in rows}) == len(rows)
    files = [inputs.add(resolve_path(c, r['path'])) for r in rows]
    assert len(set(files)) == len(files), 'Duplicate participant input file'
    def copes():
        for i, (row, f) in enumerate(zip(rows, files), 1):
            z = loadmat(f, simplify_cells=True)
            assert int(z['index']) == i and scalar_string(z['subject']) == row['Subject']
            assert np.asarray(z['cope']).shape == (45990, 4, 2)
            yield z['cope']
    dz = group_maps(copes())
    cof = read_mat(inputs.add(path(c, 'cof_group_file')))['cohens_d']
    assert cof.shape == (45990, 3, 4) and np.isfinite(cof).all()
    all_dz = np.concatenate([dz, cof[:, 2, :, None]], axis=2)
    F = loadmat(inputs.add(path(c, 'fig2_maps_file')))
    mask = F['mask'].astype(bool)
    assert int(mask.sum()) == 45990
    with np.load(inputs.add(path(c, 'geometry_file')), allow_pickle=False) as A:
        _, V = operator(A, mask)
        regional = (V @ all_dz.reshape(45990, 12)).reshape(360, 4, 3)
        bold_grid = F['maps'][:, :, 3, 2].ravel(order='F')[mask.ravel(order='F')]
        bold = V @ bold_grid
        parcel_ids = A['parcel_ids'].copy()
    obs = correlations(regional, bold)
    out = output_directory(c)
    methods = ['OF', 'PG', 'COF']; metrics = ['diverging', 'converging', 'CC-spiral', 'C-spiral']
    result = [dict(method=m, motif=k, r=float(obs[i, j]), n_parcels=360,
                   n_participants=c['n_subjects']) for i, m in enumerate(methods) for j, k in enumerate(metrics)]
    with (out / 'correlations.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(result[0])); w.writeheader(); w.writerows(result)
    np.savez_compressed(out / 'regional_maps.npz', regional=regional, bold=bold, parcel_ids=parcel_ids)
    dump(out / 'summary.json', dict(method_order=methods, motif_order=metrics, matrix_r=obs,
         contrast='2-back minus 0-back', mode='descriptive; no new hypothesis tests',
         required_cohort='OF/PG and external COF/BOLD caches must use the same locked participant cohort.'))
    inputs.finish(out)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--config', required=True)
    run(p.parse_args().config)
