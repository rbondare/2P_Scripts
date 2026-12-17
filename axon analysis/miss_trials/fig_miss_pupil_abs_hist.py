"""Histograms of the ABSOLUTE pupil area on hit and strict-miss trials, for the three recordings of panel g of FigureMissDip_strict.

    miniforge3\\python.exe -B fig_miss_pupil_abs_hist.py      (needs miss_scan.mat, miss_pupil.mat and the v4 xs cache; Z: is only read, for px_per_mm)

Per trial: mean pupil area over the camera frames of the window, bad frames left out.  Windows as in panel g: before = -3..-0.5 s, during = 0..3 s from
square onset.  Area in mm^2 = px^2 / px_per_mm^2 (the eye camera's nominal scale stored in the aggregated file).
Check: every trial's value is compared with the session-z value that panel g was built from (miss_pupil.mat).
"""
import os, sys, csv
import numpy as np
import scipy.io as sio
import h5py
sys.path.insert(0, r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\paper')
import paper_common as pc
from paper_common import plt, INK, INK2

ADIR = r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\miss_trials'
CACHE = r'C:\Users\rbondarenko\2P_cache\v4'
AGG = r'Z:\Group Members\Rima\Aggregated'
MISS, HIT_FILL = '#B5341B', '#b4b4b4'
SESSIONS = [('AnimalRB24_261104_1540', '11-04 15:40'), ('AnimalRB24_261105_1423', '11-05 14:23'), ('AnimalRB24_261105_1520', '11-05 15:20')]
WINDOWS = [('pre', 'before the square (\u22123 to \u22120.5 s)', -3.0, -0.5, 'trial_pre'), ('during', 'after square onset (0 to 3 s)', 0.0, 3.0, 'trial_during')]


def trials(session):
    """onsets of the hit trials then the strict-miss trials, the order of the trial_* vectors in miss_pupil.mat"""
    with h5py.File(os.path.join(ADIR, 'miss_scan.mat'), 'r') as f:
        A = f['ALL'][session]
        on = np.ravel(A['info']['on'][()])
        hit, miss = (np.ravel(A['R'][g]['idx'][()]).astype(int) - 1 for g in ('hit', 'nolick03'))
    return np.r_[on[hit], on[miss]], np.r_[np.zeros(len(hit), bool), np.ones(len(miss), bool)]


def pupil(session):
    X = sio.loadmat(os.path.join(CACHE, session + '_xs.mat'), squeeze_me=True, variable_names=['tcam', 'PupilArea', 'PupilBad'])
    with h5py.File(os.path.join(AGG, session + '_preprocessed.mat'), 'r') as f:
        px_per_mm = float(np.ravel(f['VideoParams']['Eye']['px_per_mm'][()])[0])
    area = np.asarray(X['PupilArea'], float) / px_per_mm ** 2
    area[np.asarray(X['PupilBad'], float) > 0] = np.nan
    return np.asarray(X['tcam'], float), area


def main():
    Z = sio.loadmat(os.path.join(ADIR, 'miss_pupil.mat'), squeeze_me=True)
    keys = [str(k) for k in Z['sessions']]
    data, rows = [], []
    for session, name in SESSIONS:
        on, miss = trials(session); t, area = pupil(session); s = keys.index(session)
        assert np.array_equal(miss, np.asarray(Z['trial_miss'][s]).astype(bool)), 'trial order differs from miss_pupil.mat'
        vals = {}
        for key, _, a, b, zname in WINDOWS:
            v = np.full(len(on), np.nan)
            for i, o in enumerate(on):
                w = area[(t >= o + a) & (t < o + b)]
                if np.isfinite(w).any(): v[i] = np.nanmean(w)
            z = np.asarray(Z[zname][s], float); ok = np.isfinite(v) & np.isfinite(z)
            r = np.corrcoef(v[ok], z[ok])[0, 1]
            print('%s %-6s check against the panel g values: r = %.4f over %d trials' % (name, key, r, ok.sum()))
            vals[key] = v
            for lab, sel in (('hit', ~miss), ('miss', miss)):
                x = v[sel & np.isfinite(v)]; q = np.percentile(x, [25, 50, 75])
                rows.append((name, key, lab, len(x), q[1], q[0], q[2], x.min(), x.max(), 2 * np.sqrt(q[1] / np.pi)))
        data.append((name, miss, vals))

    top = max(np.nanmax(v) for _, _, vals in data for v in vals.values())
    step = 0.1 if top < 2.5 else 0.2 if top < 5 else 0.5
    bins = np.arange(0, top + step, step)
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.1), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.855, bottom=0.11, wspace=0.08, hspace=0.62)
    for r, (key, wlabel, *_) in enumerate(WINDOWS):
        for c, (name, miss, vals) in enumerate(data):
            ax, v = axes[r, c], vals[key]
            h, m = v[~miss & np.isfinite(v)], v[miss & np.isfinite(v)]
            ax.hist(h, bins, color=HIT_FILL, lw=0, label='hit')
            ax.hist(m, bins, color=MISS, alpha=0.85, lw=0, label='miss')
            for x, col in ((np.median(h), INK), (np.median(m), MISS)):
                ax.axvline(x, color=col, lw=1, ls=(0, (3, 2)))
            ax.set_title('%s   %d hit / %d miss\nmedian %.2f / %.2f mm\u00b2' % (name, len(h), len(m), np.median(h), np.median(m)), fontsize=6.5, loc='left')
            if c == 0: ax.set_ylabel('trials', labelpad=2, fontsize=7)
            if c == 1: ax.set_xlabel('pupil area, %s (mm\u00b2)' % wlabel, labelpad=2, fontsize=7)
            ax.tick_params(labelsize=6.5)
    xs = np.concatenate([v[np.isfinite(v)] for _, _, vals in data for v in vals.values()])
    axes[0, 0].set_xlim(max(0, np.floor(xs.min() / step) * step - step), np.ceil(xs.max() / step) * step + step)
    axes[0, 2].legend(loc='upper right', fontsize=6, frameon=False, handlelength=1.0)
    fig.text(0.075, 0.975, 'Absolute pupil area on hit and miss trials (RB24; dashed line = median)', fontsize=8, fontweight='bold', va='top')
    pc.OUT = ADIR
    pc.save(fig, 'FigureMissPupilAbsHist')
    with open(os.path.join(ADIR, 'FigureMissPupilAbsHist_numbers.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['recording', 'window', 'trials', 'n', 'median_mm2', 'q25_mm2', 'q75_mm2', 'min_mm2', 'max_mm2', 'median_equivalent_diameter_mm'])
        w.writerows([r[:4] + tuple('%.3f' % x for x in r[4:]) for r in rows])
    for r in rows:
        print('%s %-6s %-4s n %2d  median %.3f mm2 (quartiles %.3f-%.3f, range %.3f-%.3f), diameter %.2f mm' % r)


if __name__ == '__main__':
    main()
