"""Per-recording files of the recordings database: the pipeline dF/F traces and a one-page image / trace summary  (axon analysis/brightness_qc)

    miniforge3\\envs\\suite2p_venv\\python.exe save_outputs.py [session ...] [--force]
build_recdb.py calls update(); only new or changed recordings are done.
  <Recordings_DB>\\traces\\<session>_dff.mat   CaData.Ca_dFF (copied from the aggregated file; computed with the pipeline function where there is none),
                                             time, suite2p ROI index, class, stimulus blocks.  Written by save_dff_traces.m (needs MATLAB).
  <Recordings_DB>\\pages\\<session>.png         mean image on one photon scale for all recordings and on its own contrast with the ROIs, how the
                                             recording compares with the others, dF/F of the mean and of the 8 most active ROIs, face motion.
NB the pipeline dF/F divides by the typical spread above the baseline, not by the baseline: noise has the same size at any brightness.
"""
import os, sys, csv, json, math, shutil, datetime, subprocess, tempfile, warnings
import numpy as np
from scipy import ndimage as ndi
import scipy.io as sio
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
for _p in (HERE, os.path.join(AX, 'cross_session')):
    if _p not in sys.path: sys.path.insert(0, _p)
import brightness_qc as bq
import qc_all as qa

VERSION = 'out1'
CACHE = os.path.join(bq.CACHE, 'outputs')
AGG = os.path.join(bq.ZROOT, 'Aggregated')
DB = os.environ.get('RECDB_DIR') or os.path.join(bq.ZROOT, 'Recordings_DB')
PHOTON_VMAX = 1.5                    # photons per pixel at the top of the common grey scale (all pages)
N_ACTIVE = 8
CLASS_COL = {'signal': '#26e0e0', 'noise': '#ffd633', 'neuropil': '#ff7373', '': '#4dff4d'}
INK, INK2, GRID_C, DOT = '#0b0b0b', '#52514e', '#d8d7d0', '#b9b8b0'
HI = '#eb6834'


def read_csv(p):
    with open(p, newline='', encoding='utf-8-sig') as f: return list(csv.DictReader(f))


def num(x):
    try:
        v = float(x); return v if math.isfinite(v) else None
    except (TypeError, ValueError): return None


def paths(db, s): return os.path.join(db, 'traces', s + '_dff.mat'), os.path.join(db, 'pages', s + '.png')


def mtime(p): return int(os.path.getmtime(p)) if os.path.isfile(p) else 0


def state(s):
    p = os.path.join(CACHE, s + '.json')
    return json.load(open(p)) if os.path.isfile(p) else {}


def save_state(s, d): json.dump(d, open(os.path.join(CACHE, s + '.json'), 'w'), indent=1)


# ------------------------------------------------------------------------------------------------ 1. traces
def trace_meta(s, row, rois, blocks):
    """ROI order of the dF/F rows and the stimulus blocks, from the database tables"""
    mine = [r for r in rois if r['session'] == s and r['accepted'] == 'yes']
    if row['has_aggregated'] == 'yes':
        mine = sorted((r for r in mine if r['agg_row'] != ''), key=lambda r: int(r['agg_row']))
    bl = [b for b in blocks if b['session'] == s and num(b['t_start_2p']) is not None and num(b['t_end_2p']) is not None]
    return mine, bl


def prepare_job(db, s, row, rois, blocks, tmp):
    """input file of save_dff_traces.m, or None when the recording has nothing to export"""
    agg = os.path.join(AGG, s + '_preprocessed.mat') if row['has_aggregated'] == 'yes' else ''
    if agg and not os.path.isfile(agg): agg = ''
    pl = qa.planes(s)
    if not agg and not (pl and row['n_roi_accepted'] not in ('', '0')): return None
    mine, bl = trace_meta(s, row, rois, blocks)
    sig = json.dumps([VERSION, mtime(agg) if agg else [mtime(os.path.join(bq.s2p_dir(s, p), f)) for p in pl for f in ('F.npy', 'iscell.npy')],
                      [(r['roi'], r['class']) for r in mine], [(b['key'], b['t_start_2p'], b['t_end_2p']) for b in bl]])
    if state(s).get('trace_sig') == sig and os.path.isfile(paths(db, s)[0]): return None
    M = dict(block_key=np.array([b['key'] for b in bl], dtype=object).reshape(-1, 1), block_t0=np.array([float(b['t_start_2p']) for b in bl]),
             block_t1=np.array([float(b['t_end_2p']) for b in bl]), stale=row.get('stale') == 'yes')
    if agg:
        M.update(roi=np.array([int(r['roi']) for r in mine], float), plane=np.zeros(len(mine)), roi_class=np.array([r['class'] for r in mine], dtype=object).reshape(-1, 1))
    else:
        F, Fn, roi, plane = [], [], [], []
        for p in pl:
            ic = np.load(os.path.join(bq.s2p_dir(s, p), 'iscell.npy'))[:, 0] > 0
            f, fn = np.load(os.path.join(bq.s2p_dir(s, p), 'F.npy')), np.load(os.path.join(bq.s2p_dir(s, p), 'Fneu.npy'))
            F += list(f[ic]); Fn += list(fn[ic]); roi += list(np.flatnonzero(ic)); plane += [p] * int(ic.sum())
        n = min(len(v) for v in F); fs = qa.frame_layout(s)['volume_hz']
        M.update(F=np.array([v[:n] for v in F], np.float32), Fneu=np.array([v[:n] for v in Fn], np.float32), TimeCa=np.arange(n) / fs,
                 roi=np.array(roi, float), plane=np.array(plane, float), roi_class=np.array([''] * len(roi), dtype=object).reshape(-1, 1))
    inp = os.path.join(tmp, s + '_in.mat'); sio.savemat(inp, M)
    return dict(session=s, aggregated=agg, input=inp, output=paths(db, s)[0], sig=sig)


def export_traces(db, rows, rois, blocks, force=False):
    os.makedirs(os.path.join(db, 'traces'), exist_ok=True)
    tmp = tempfile.mkdtemp(prefix='dff_jobs_')
    try:
        jobs = []
        for row in rows:
            s = row['session']
            if force: save_state(s, {k: v for k, v in state(s).items() if k != 'trace_sig'})
            try: j = prepare_job(db, s, row, rois, blocks, tmp)
            except Exception as e: print('traces of %s not prepared (%s: %s)' % (s, type(e).__name__, e)); continue
            if j: jobs.append(j)
        if not jobs: return
        matlab = shutil.which('matlab')
        if not matlab: print('MATLAB not found: %d trace files not written' % len(jobs)); return
        print('writing dF/F traces of %d recordings with MATLAB' % len(jobs), flush=True)
        jp = os.path.join(tmp, 'jobs.json'); json.dump(jobs, open(jp, 'w'))
        before = {j['session']: mtime(j['output']) for j in jobs}; started = datetime.datetime.now().timestamp()
        subprocess.run([matlab, '-batch', "addpath('%s'); save_dff_traces('%s')" % (HERE, jp)], check=False)
        for j in jobs:
            if os.path.isfile(j['output']) and os.path.getmtime(j['output']) >= started - 120 and os.path.getmtime(j['output']) != before[j['session']]:
                save_state(j['session'], dict(state(j['session']), trace_sig=j['sig']))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ------------------------------------------------------------------------------------------------ 2. pages
def images(s, row):
    """mean image above dark in photon-equivalents per pixel per raw frame (512-pixel dwell), ROI outlines and where it came from; cached"""
    pl = qa.planes(s) or [p for p in range(12) if os.path.isfile(os.path.join(bq.s2p_dir(s, p), 'ops.npy'))]
    key = json.dumps([VERSION, row['det_gain'], row['dark_counts'], row['frames_summed']] + [mtime(os.path.join(bq.s2p_dir(s, p), f)) for p in pl for f in ('ops.npy', 'iscell.npy')])
    cp = os.path.join(CACHE, s + '_img.npz')
    if os.path.isfile(cp):
        z = np.load(cp, allow_pickle=True)
        if str(z['key']) == key: return z['img'], list(z['outlines']), str(z['source'])
    gain, dark, summed = num(row['det_gain']), num(row['dark_counts']) or 0.0, num(row['frames_summed']) or 1.0
    outlines = []
    if pl:
        counts = {}
        for p in pl:
            f = os.path.join(bq.s2p_dir(s, p), 'iscell.npy'); counts[p] = int((np.load(f)[:, 0] > 0).sum()) if os.path.isfile(f) else 0
        p = max(pl, key=lambda q: counts[q])
        ops = np.load(os.path.join(bq.s2p_dir(s, p), 'ops.npy'), allow_pickle=True).item()
        img = np.asarray(ops['meanImg'], np.float32) / summed - dark
        sf = os.path.join(bq.s2p_dir(s, p), 'stat.npy')
        if counts[p] and os.path.isfile(sf):
            stat = np.load(sf, allow_pickle=True); ic = np.load(os.path.join(bq.s2p_dir(s, p), 'iscell.npy'))[:, 0] > 0
            outlines = [(int(i), np.asarray(stat[i]['ypix']), np.asarray(stat[i]['xpix'])) for i in np.flatnonzero(ic)]
        source = 'suite2p mean image' + (', plane %d of %d' % (p, len(pl)) if len(pl) > 1 else '') + (', planes summed' if summed > 1 else '')
    else:
        import tifffile
        L = qa.frame_layout(s); f = max(bq.tif_files(s), key=os.path.getsize)
        with tifffile.TiffFile(f) as t:
            fr = []
            for i in range(300):
                try: fr.append(t.pages[i * L['stride']].asarray().astype(np.float32))
                except IndexError: break
        img = np.mean(fr, 0) - dark; source = 'mean of %d raw frames, not motion corrected' % len(fr)
    nx = img.shape[1]
    img = img / gain * (nx / 512.0)
    box = np.empty(len(outlines), dtype=object); box[:] = outlines
    np.savez_compressed(cp, img=img, outlines=box, source=source, key=key)
    return img, outlines, source


def strip(ax, rows, s, key, label, fmt):
    v = np.array([num(r.get(key)) if num(r.get(key)) is not None else np.nan for r in rows]); me = next((num(r.get(key)) for r in rows if r['session'] == s), None)
    ok = np.isfinite(v)
    rng = np.random.default_rng(0); ax.scatter(v[ok], rng.uniform(-0.25, 0.25, ok.sum()), s=18, color=DOT, edgecolor='none')
    if me is not None:
        ax.scatter([me], [0], s=110, color=HI, edgecolor='w', lw=1.5, zorder=3)
        ax.set_title('%s: %s  (higher than %d of %d others)' % (label, fmt % me, int(np.sum(v[ok] < me)), ok.sum() - 1), fontsize=9, loc='left')
    else: ax.set_title('%s: not measured' % label, fontsize=9.5, loc='left')
    ax.set_yticks([]); ax.set_ylim(-0.5, 0.5); ax.set_xlim(left=0); ax.tick_params(labelsize=7.5)
    for side in ('left', 'top', 'right'): ax.spines[side].set_visible(False)


def shade(ax, bl_key, t0, t1, duration, labels=False):
    """grey = a stimulus block; blocks that cover most of the session (squares, corridor) are only named"""
    for k, a, b in zip(bl_key, t0, t1):
        if k != 'spont' and (b - a) < 0.5 * duration: ax.axvspan(a / 60, b / 60, color='#ecebe6', lw=0, zorder=0)
        if labels: ax.text((a + b) / 120, 1.02, k.replace('loom_', 'loom '), transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=6.5, color=INK2, clip_on=False)


def face_trace(s):
    """camera times and the pad motion as the face cut sees it: exp of the 1 s smoothed ln"""
    if not os.path.isfile(os.path.join(qa.XS_DIR, s + '_xs.mat')): return None
    import xs_common as xc
    X = xc.load_xs(s)
    tc = np.atleast_1d(np.asarray(X.get('tcam', []), float)); v = np.atleast_1d(np.asarray(X.get('FacePadME', []), float))
    if tc.size < 100 or v.size != tc.size or not np.isfinite(v).any(): return None
    ok = np.isfinite(v); v = np.interp(tc, tc[ok], v[ok])
    return tc, np.exp(ndi.gaussian_filter1d(np.log(np.maximum(v, 1e-6)), 1.0 / float(np.median(np.diff(tc)))))


def clean(ax):
    ax.tick_params(labelsize=7.5)
    for side in ('top', 'right'): ax.spines[side].set_visible(False)


def render(db, s, row, rows, rois):
    tf, pf = paths(db, s)
    img, outlines, source = images(s, row)
    D = sio.loadmat(tf, squeeze_me=False) if os.path.isfile(tf) else None
    pxx, pxy = num(row.get('um_per_px_x')), num(row.get('um_per_px_y'))
    ext = [0, img.shape[1] * (pxx or 1), img.shape[0] * (pxy or 1), 0]
    have = D is not None
    H = 13.5 if have else 6.0
    fig = plt.figure(figsize=(16, H))
    box = lambda x, y_in, w, h_in: fig.add_axes([x, y_in / H, w, h_in / H])      # left and width as figure fractions, bottom and height in inches
    top = H - 1.55                                                              # top edge of the image row (inches)
    ih = 3.9
    a = box(0.03, top - ih, 0.255, ih)
    h = a.imshow(img, cmap='gray', vmin=0, vmax=PHOTON_VMAX, extent=ext, interpolation='antialiased')
    a.set_title('Same photon scale on every page', fontsize=9.5); a.set_xticks([]); a.set_yticks([])
    cax = box(0.292, top - ih + 0.35, 0.007, ih - 0.7); fig.colorbar(h, cax=cax); cax.tick_params(labelsize=7); cax.set_title('photons\nper pixel', fontsize=7, color=INK2)
    a = box(0.345, top - ih, 0.255, ih)
    lo, hi = np.percentile(img, [1, 99.7]); own = np.clip((img - lo) / max(hi - lo, 1e-9), 0, 1) ** 0.8
    rgb = np.dstack([own] * 3)
    cls = {int(r['roi']): r['class'] for r in rois if r['session'] == s and r['accepted'] == 'yes'}
    for i, yp, xp in outlines:
        m = np.zeros(img.shape, bool); m[yp, xp] = True
        rgb[m & ~ndi.binary_erosion(m)] = matplotlib.colors.to_rgb(CLASS_COL.get(cls.get(i, ''), CLASS_COL['']))
    a.imshow(rgb, extent=ext, interpolation='antialiased'); a.set_xticks([]); a.set_yticks([])
    total = num(row.get('n_roi_accepted'))
    a.set_title('Own contrast, %d accepted ROIs outlined%s' % (len(outlines), ' (of %d, all planes)' % total if total and total != len(outlines) else ''), fontsize=9.5)
    if pxx:
        w = ext[1]; a.plot([0.04 * w, 0.04 * w + 20], [0.95 * ext[2]] * 2, color='w', lw=3); a.text(0.04 * w + 10, 0.92 * ext[2], '20 um', color='w', ha='center', fontsize=7)
    fig.text(0.03, (top - ih - 0.22) / H, '%s.   Outlines: cyan signal-like, yellow noise-like, red neuropil-limited, green not classed.' % source, fontsize=7.5, color=INK2)
    fig.text(0.65, (top + 0.12) / H, 'This recording (orange) among all recordings (grey)', fontsize=9.5, fontweight='bold', color=INK)
    for j, (key, label, f) in enumerate((('roi_photons', 'Axon photons per pixel', '%.2f'), ('noise_smooth_pct', 'Noise, % of brightness', '%.1f'), ('slow_rise_pct', 'Slow rises, % of brightness', '%.1f'))):
        strip(box(0.65, top - 0.85 - 1.3 * j, 0.33, 0.55), rows, s, key, label, f)
    if have:
        dff = np.asarray(D['dFF'], float); t = np.asarray(D['t'], float).ravel(); tm = t / 60; dur = float(t[-1] - t[0])
        bk = [str(np.ravel(v)[0]) for v in np.ravel(D['block_key'])]; b0, b1 = np.ravel(D['block_t0']), np.ravel(D['block_t1'])
        fs = 1 / float(np.median(np.diff(t))); w = max(1, int(round(0.5 * fs)))
        sm = ndi.uniform_filter1d(np.nan_to_num(dff), w, axis=1); sm[~np.isfinite(dff)] = np.nan
        gap = ~np.isfinite(dff).any(0)
        roi = np.ravel(D['roi'])
        a = box(0.045, 6.15, 0.9, 1.25); shade(a, bk, b0, b1, dur, labels=True)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)                     # frames without any value (part not processed) stay empty
            mean = np.nanmean(dff, 0); msm = np.nanmean(sm, 0)
        a.plot(tm, mean, color='#c9c8c0', lw=0.35); a.plot(tm, msm, color=INK, lw=0.6)
        a.set_xlim(tm[0], tm[-1]); a.set_ylabel('dF/F', fontsize=8); a.set_ylim(np.nanpercentile(mean, 0.05), max(np.nanmax(msm) * 1.05, 1))
        if gap.mean() > 0.02: a.text(float(np.median(tm[gap])), 0.5, 'no values: this part was not processed', transform=a.get_xaxis_transform(), ha='center', va='center', fontsize=9, color=INK2)
        fig.text(0.045, 7.66 / H, 'dF/F, mean of all %d ROIs  (grey: every frame, black: 0.5 s smoothing; grey background: stimulus block)' % len(dff), fontsize=9.5, fontweight='bold', color=INK)
        order = np.argsort(-np.nanpercentile(sm, 99, axis=1))[:N_ACTIVE]
        a2 = box(0.045, 1.8, 0.9, 3.85); shade(a2, bk, b0, b1, dur)
        step = 6.0
        for k, i in enumerate(order):
            base = (N_ACTIVE - 1 - k) * step
            a2.plot(tm, base + sm[i], color='#1f5fb0', lw=0.45)
            a2.text(1.004, base, ('suite2p %d' % roi[i]) if np.isfinite(roi[i]) else 'row %d' % (i + 1), transform=a2.get_yaxis_transform(), fontsize=7, color=INK2, va='center')
        a2.set_xlim(tm[0], tm[-1]); a2.set_ylim(-3, N_ACTIVE * step); a2.set_yticks([0, 5]); a2.set_ylabel('dF/F, 5-unit steps', fontsize=8)
        fig.text(0.045, 5.72 / H, 'The %d ROIs that reach highest (99th percentile), 0.5 s smoothing; same spacing on every page' % len(order), fontsize=9.5, fontweight='bold', color=INK)
        a3 = box(0.045, 0.45, 0.9, 0.9); shade(a3, bk, b0, b1, dur)
        fc = face_trace(s)
        if fc:
            a3.plot(fc[0] / 60, fc[1], color=INK2, lw=0.4)
            cut = num(row.get('face_cut'))
            if cut: a3.axhline(cut, color=HI, lw=1, ls='--')
            a3.set_ylim(0, np.nanpercentile(fc[1], 99.5) * 1.15); a3.set_ylabel('grey levels', fontsize=8)
            head3 = 'Face motion, 1 s smoothing (below the dashed line = still%s)' % (': %.0f %% of the time' % num(row['face_still_pct']) if num(row.get('face_still_pct')) is not None else '')
        else:
            head3 = 'No face video aligned to this recording'; a3.set_yticks([])
        fig.text(0.045, 1.42 / H, head3, fontsize=9.5, fontweight='bold', color=INK)
        a3.set_xlim(tm[0], tm[-1]); a3.set_xlabel('min', fontsize=8)
        for x in (a, a2, a3): clean(x)
    g = num(row.get('det_gain_512'))
    minutes = row.get('minutes') or ('%.1f' % (dur / 60) if have else '?')
    lines = ['laser %s %%, zoom %s, %s px wide, detector gain %s, %s plane(s), %s min, %s' % (
        row.get('power') or '?', row.get('zoom') or '?', row.get('nx') or '?', '%.0f' % g if g else '?', row.get('n_planes') or '?', minutes, row.get('task_type') or ''),
        (row.get('stimuli') or '')[:170]]
    if row.get('qc_note'): lines.append('Note: ' + row['qc_note'][:180])
    if have:
        note = str(np.ravel(D['note'])[0]) if np.size(D['note']) else ''
        if row.get('qc_note') and 'suite2p processed only part' in note: note = ''        # already in the quality note
        lines.append('dF/F = %s; units are scaled by the noise spread, so noise looks the same size at any brightness.' % str(np.ravel(D['source'])[0]))
        if note: lines.append(note)
    fig.text(0.008, 1 - 0.12 / H, s.replace('Animal', ''), fontsize=15, fontweight='bold', color=INK, va='top')
    fig.text(0.008, 1 - 0.42 / H, '\n'.join(lines), fontsize=9, color=INK2, va='top', linespacing=1.35)
    fig.savefig(pf, dpi=95); plt.close(fig)


def make_pages(db, rows, rois, only=None, force=False):
    os.makedirs(os.path.join(db, 'pages'), exist_ok=True)
    todo = [r for r in rows if not only or r['session'] in only]
    for j, row in enumerate(todo):
        s = row['session']
        if not num(row.get('det_gain')): continue
        tf, pf = paths(db, s)
        sig = json.dumps([VERSION, mtime(tf)] + [str(row.get(k, '')) for k in ('det_gain', 'roi_photons', 'noise_smooth_pct', 'slow_rise_pct', 'face_still_pct', 'face_cut', 'n_roi_accepted', 'qc_note', 'stimuli')])
        if not force and state(s).get('page_sig') == sig and os.path.isfile(pf): continue
        try:
            t0 = datetime.datetime.now(); render(db, s, row, rows, rois)
            save_state(s, dict(state(s), page_sig=sig))
            print('page [%d/%d] %s  %.0f s' % (j + 1, len(todo), s, (datetime.datetime.now() - t0).total_seconds()), flush=True)
        except Exception as e:
            plt.close('all'); print('page of %s not made (%s: %s)' % (s, type(e).__name__, e), flush=True)


def update(db, rows, rois, blocks, only=None, force=False):
    """rows / rois / blocks = the database tables (values as in the CSVs). Returns {session: (traces relative path or '', page relative path or '')}"""
    os.makedirs(CACHE, exist_ok=True)
    sel = [r for r in rows if not only or r['session'] in only]
    export_traces(db, sel, rois, blocks, force=force)
    make_pages(db, rows, rois, only=only, force=force)
    out = {}
    for r in rows:
        tf, pf = paths(db, r['session'])
        out[r['session']] = ('traces/' + os.path.basename(tf) if os.path.isfile(tf) else '', 'pages/' + os.path.basename(pf) if os.path.isfile(pf) else '')
    return out


if __name__ == '__main__':
    only = [a for a in sys.argv[1:] if a != '--force']
    update(DB, read_csv(os.path.join(DB, 'sessions.csv')), read_csv(os.path.join(DB, 'rois.csv')), read_csv(os.path.join(DB, 'blocks.csv')), only=only or None, force='--force' in sys.argv)
