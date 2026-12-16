"""One axon on three days: does its correlation with behaviour change?  RB24 11-05 15:20, 11-06 13:17, 11-09 15:06 (same task: lick task, square 100 %, level 2.5 adaptive, spout)
(axon analysis/state_by_field)      Day 1 = DAY1 (env, default 1520; 1423 gives fewer matches), the fibre = FIBRE (env, number on 0_pick_overview)

    miniforge3\\python.exe -B same_axon_three_days.py pick      every day-1 fibre numbered + measured (length >= 10 um = fibre-like), looked for on days 2 and 3 -> 0_pick_overview, 0_pick_candidates, 0_pick_confirm
    miniforge3\\python.exe -B same_axon_three_days.py survey    the same fibres on the recordings after 11-06 (11-09, 11-11 x2, 11-12, 11-23 x2)             -> 0_survey_later_days, survey_results.txt
    FIBRE=0 miniforge3\\python.exe -B same_axon_three_days.py traces   signal + behaviour of the chosen fibre in the three recordings (+ 11-11 x2 for page 2)  -> cache traces pkl
    FIBRE=0 miniforge3\\python.exe -B same_axon_three_days.py figure   page 1 (2_axon_<fibre>.png) and page 2 (3_fibre_<fibre>_all_days.png);  'all' = traces + figure

NO whole-field registration.  The fibre of day 1 (touching suite2p ROIs; selected by the user from the pick sheet, not by signal-to-noise: that ranking favoured tiny single-ROI pieces) is cut out with
20 um of surroundings; the patch is slid over the mean image of the other recording (masked normalised cross-correlation of band-passed z images, why_1106_images.masked_ncc) within +-25 um
(+-40 um for the later days).  Accepted when r >= 0.45, >= 0.10 above the best peak more than 8 um away, AND the local shift is within 3 um of the whole-field shift of
same_field_days/fov_similarity.csv (used only as a check).  The axon signal = suite2p ROI(s) under the displaced day-1 outline (F.npy / Fneu.npy hold ALL ROIs; accepted ones preferred).
Behaviour = the state trace of threechecks.py (running from the paw video, face, pupil).  r = best of lags -2..+3 s, chance = 95th percentile of the same after circular shifts >= 60 s.
Z: is only read.  Output  plots/state_by_field/same_axon/   caches C:\\Users\\rbondarenko\\2P_cache\\state_by_field\\same_axon_*.pkl
"""
import os, sys, csv, pickle
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import within as W
import pauses_look as PL
import fibres as FB
import why_1106_blocks_analysis as BA
import why_1106_images as WI
import fov_common as C

OUT = os.path.join(sbf.OUT, 'same_axon'); os.makedirs(OUT, exist_ok=True)
TAG = os.environ.get('DAY1', '1520')
CACHE = sbf.CACHE
A = 'AnimalRB24_'
DAY1 = os.environ.get('DAY1', '1520')                          # 11-05 recording used as day 1 (1423 = 53 min, 1520 = 23 min; same field, same task)
DAYS = [A + '261105_' + DAY1, A + '261106_1317', A + '261109_1506']
DAYLAB = [SS.label(n) for n in DAYS]
DCOL = ['#0072B2', '#D55E00', '#009E73']
INK, INK2, GREY = '#1a1a1a', '#666666', '#e3e3e3'
G = WI.G
PATCH_UM, SEARCH_UM, MIN_R, MIN_MARGIN, SEP_UM, MAX_DIFF_UM = 20.0, 25.0, 0.45, 0.10, 8.0, 3.0
N_KEEP, MIN_SPACING_UM = 5, 10.0
LAGS = PL.LAGS
STRETCH_S = 300
INV = SS.inventory()


def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True)
    open(os.path.join(OUT, 'results.txt'), 'a').write(s + '\n')


# ------------------------------------------------------------------------------------------------ images of one recording
def prepare(name):
    S = C.Sess(name, INV, rois=True)
    g, m = WI.prep_array(S.mean, S)
    z = WI.zscore(g, m); b = WI.band(z, m, 0.7, 8.0)
    b = np.where(m, b, 0.0); b = np.clip(b / (b[m].std() + 1e-9), -3, 3)
    info = SS.info(name)
    photons = (np.asarray(S.mean, float) - info['dark'] * info['summed']) / (info['gain'] * info['summed']) * info['dwell']
    return dict(name=name, S=S, m=m, b=b, info=info, photons=photons)


def global_shift(a, b):
    """position of b's pixel (0, 0) in a's frame (um), from the whole-field registration of same_field_days (only a consistency check here)"""
    for r in csv.DictReader(open(os.path.join(sbf.AX, 'plots', 'same_field_days', 'fov_similarity.csv'))):
        if r['a'] == a and r['b'] == b: return np.array([float(r['shift_y_um']), float(r['shift_x_um'])])
        if r['a'] == b and r['b'] == a: return -np.array([float(r['shift_y_um']), float(r['shift_x_um'])])
    return np.array([np.nan, np.nan])


def local_match(P1, P2, centre_um, search_um=None):
    """find the patch around centre_um (um, frame of recording 1) in recording 2.  -> dict(d = (dy, dx) um displacement of the patch in the frame of 2, r, r2, ok)"""
    h = int(round(PATCH_UM / 2 / G)); cy, cx = int(round(centre_um[0] / G)), int(round(centre_um[1] / G)); y0, x0 = cy - h, cx - h
    if y0 < 0 or x0 < 0 or y0 + 2 * h > P1['b'].shape[0] or x0 + 2 * h > P1['b'].shape[1]: return None
    P = P1['b'][y0:y0 + 2 * h, x0:x0 + 2 * h]; mP = P1['m'][y0:y0 + 2 * h, x0:x0 + 2 * h]
    if mP.mean() < 0.95: return None
    r, N = WI.masked_ncc(P2['b'], P2['m'], P, mP)
    ii, jj = np.meshgrid(np.arange(r.shape[0]) - (P.shape[0] - 1), np.arange(r.shape[1]) - (P.shape[1] - 1), indexing='ij')    # patch origin in the frame of 2 (px)
    s = (search_um or SEARCH_UM) / G
    r = np.where((N >= 0.95 * mP.sum()) & (np.abs(ii - y0) <= s) & (np.abs(jj - x0) <= s), r, np.nan)
    if not np.isfinite(r).any(): return None
    i, j = np.unravel_index(np.nanargmax(r), r.shape); r1 = float(r[i, j])
    far = np.hypot(ii - ii[i, j], jj - jj[i, j]) > SEP_UM / G
    r2 = float(np.nanmax(np.where(far, r, np.nan))) if np.isfinite(np.where(far, r, np.nan)).any() else np.nan
    dy = dx = 0.0
    if 0 < i < r.shape[0] - 1 and np.isfinite(r[i - 1:i + 2, j]).all():
        d = r[i - 1, j] - 2 * r[i, j] + r[i + 1, j]; dy = 0.5 * (r[i - 1, j] - r[i + 1, j]) / d if d < 0 else 0.0
    if 0 < j < r.shape[1] - 1 and np.isfinite(r[i, j - 1:j + 2]).all():
        d = r[i, j - 1] - 2 * r[i, j] + r[i, j + 1]; dx = 0.5 * (r[i, j - 1] - r[i, j + 1]) / d if d < 0 else 0.0
    d = np.array([(ii[i, j] + dy - y0) * G, (jj[i, j] + dx - x0) * G])
    return dict(d=d, r=r1, r2=r2, ok=bool(r1 >= MIN_R and (not np.isfinite(r2) or r1 - r2 >= MIN_MARGIN)))


def roi_pixels(S):
    return [(np.asarray(s['ypix'], int), np.asarray(s['xpix'], int)) for s in S.stat]


def fibre_mask_um(P, rois):
    """pixels (um) of the union of ROIs `rois` of recording P"""
    S = P['S']; pix = roi_pixels(S)
    y = np.concatenate([pix[i][0] for i in rois]) * S.py; x = np.concatenate([pix[i][1] for i in rois]) * S.px
    return y, x


def rois_under(P, y_um, x_um, min_frac=0.4):
    """suite2p ROIs of recording P (any, accepted or not) that lie on the outline given by the pixel positions (um): [(roi, share of the ROI inside, accepted)], most overlap first"""
    S = P['S']; pix = roi_pixels(S)
    cells = set(zip(np.round(y_um / S.py).astype(int).tolist(), np.round(x_um / S.px).astype(int).tolist()))
    out = []
    for j, (yy, xx) in enumerate(pix):
        n_in = sum((int(a), int(b)) in cells for a, b in zip(yy, xx))
        if n_in >= 3 and n_in / len(yy) >= min_frac: out.append((j, n_in / len(yy), bool(S.accepted[j]), n_in))
    return sorted(out, key=lambda t: -t[3])


# ------------------------------------------------------------------------------------------------ the shape of a fibre
MIN_LEN_UM = 10.0           # a fibre shorter than this is a bouton / bleb / cell piece, not an axon to follow


def fibre_geometry(P, rois):
    """length (um, extent along the principal axis), mean width (area / length), area, number of ROIs of the union of `rois`"""
    y, x = fibre_mask_um(P, rois); pts = np.c_[y, x] - np.c_[y, x].mean(0)
    if len(y) < 3: return dict(length=0.0, width=0.0, area=0.0, n_roi=len(rois))
    w, v = np.linalg.eigh(np.cov(pts.T)); a = pts @ v[:, 1]
    length = float(np.ptp(a) + P['S'].py); area = len(y) * P['S'].py * P['S'].px
    return dict(length=length, width=area / length, area=area, n_roi=len(rois))


def stage_pick():
    """every fibre of day 1 numbered on the mean image, its shape measured, and the fibre-like ones (length >= MIN_LEN_UM) looked for on days 2 and 3: the sheet to choose from"""
    open(os.path.join(OUT, 'results.txt'), 'w').write('')
    P = [prepare(n) for n in DAYS]
    R1 = W.load(DAYS[0]); n = int(R1['t'][-1])
    good = ~R1['bad5'][np.minimum((np.arange(n) // 300).astype(int), len(R1['bad5']) - 1)]
    cand = []
    for k in range(R1['nf']):
        idx = np.flatnonzero(R1['fib'] == k); rois = [int(i) for i in R1['rois'][idx]]
        y, x = fibre_mask_um(P[0], rois); g = fibre_geometry(P[0], rois)
        x1 = PL.bins(R1['X'][k], R1['t'], n); x1 = np.where(good, x1, np.nan); v = x1[np.isfinite(x1)]
        noise = 1.4826 * np.median(np.abs(np.diff(v))) / np.sqrt(2)
        c = dict(fib=k, rois=rois, centre=(float(y.mean()), float(x.mean())), snr=float((np.percentile(v, 99) - np.median(v)) / max(noise, 1e-9)), area=len(y), geom=g)
        res = []
        for d in (1, 2):
            m = local_match(P[0], P[d], c['centre']); gl = -global_shift(DAYS[0], DAYS[d])
            if m is not None:
                m = dict(m, global_d=gl, diff_um=float(np.hypot(*(m['d'] - gl)))); m['ok'] = bool(m['ok'] and m['diff_um'] <= MAX_DIFF_UM)
            res.append(m)
        cand.append(dict(c, res=res))
    log('day 1 %s: %d fibres (touching ROIs); length = extent along the long axis, width = area / length' % (DAYLAB[0], len(cand)))
    log('fibre  ROIs  length  width  area   SNR   centre(y,x)   11-06 / 11-09 (local match: ok / rejected / outside field)')
    for c in sorted(cand, key=lambda c: -c['geom']['length']):
        st = ['outside' if r is None else ('ok r%.2f' % r['r'] if r['ok'] else 'rejected r%.2f' % r['r']) for r in c['res']]
        log('%4d  %4d  %5.1f  %5.1f  %5.1f  %5.1f  (%3.0f,%3.0f)   %s / %s%s' % (c['fib'], c['geom']['n_roi'], c['geom']['length'], c['geom']['width'], c['geom']['area'], c['snr'], c['centre'][0], c['centre'][1], st[0], st[1],
                                                                            '' if c['geom']['length'] >= MIN_LEN_UM else '   (shorter than %.0f um: not a fibre to follow)' % MIN_LEN_UM))
    pickle.dump(dict(all=cand), open(os.path.join(CACHE, 'same_axon_pick_' + TAG + '.pkl'), 'wb'))
    long_ = sorted([c for c in cand if c['geom']['length'] >= MIN_LEN_UM], key=lambda c: -c['geom']['length'])
    overview(P, cand)
    figure_match(P, long_, os.path.join(OUT, '0_pick_candidates_' + TAG + '.png'), need_both=False)
    confirm_sheet(P, [c for c in long_ if c['res'][0] is not None])
    return cand


def confirm_sheet(P, cands, half=20.0):
    """the fibre in every recording, each on its own contrast (so a dim day can be judged): white dashed = where the day-1 outline falls after the local shift (whole-field shift when the
    local match was rejected), yellow = suite2p ROI(s) found there"""
    fig, axs = plt.subplots(len(cands), 3, figsize=(13.5, 4.3 * len(cands))); axs = np.atleast_2d(axs)
    for r_, c in enumerate(cands):
        for d in range(3):
            ax = axs[r_, d]; ax.set_xticks([]); ax.set_yticks([])
            if d == 0: centre, rois, note = c['centre'], c['rois'], ''
            else:
                res = c['res'][d - 1]
                if res is None: ax.text(0.5, 0.5, 'fibre not in the field of this recording', ha='center', va='center', transform=ax.transAxes); continue
                use = res['d'] if res['ok'] else res['global_d']
                y, x = fibre_mask_um(P[0], c['rois']); under = rois_under(P[d], y + use[0], x + use[1])
                centre = (c['centre'][0] + use[0], c['centre'][1] + use[1]); rois = [u[0] for u in under]
                note = 'local match r %.2f (2nd %.2f), %.1f um from the whole-field shift' % (res['r'], res['r2'], res['diff_um']) if res['ok'] else 'LOCAL MATCH REJECTED (r %.2f, 2nd %.2f): shown at the whole-field position' % (res['r'], res['r2'])
            im = photon_crop(P[d], centre, half, n=240)
            ax.imshow(im, cmap='gray', vmin=np.percentile(im, 1), vmax=np.percentile(im, 99.7), extent=[-half, half, half, -half])
            m0 = mask_crop(P[0], c['rois'], c['centre'], half, n=240)
            ax.contour(np.linspace(-half, half, 240), np.linspace(-half, half, 240), m0, [0.5], colors='w', linewidths=0.8, linestyles='--')
            if d:
                m = mask_crop(P[d], rois, centre, half, n=240)
                if m.max() > 0: ax.contour(np.linspace(-half, half, 240), np.linspace(-half, half, 240), m, [0.5], colors='#ffd400', linewidths=1.0)
            ax.set_title('%s%s%s' % (('FIBRE %d (%.0f um, %d ROIs)  ' % (c['fib'], c['geom']['length'], len(c['rois']))) if d == 0 else '', DAYLAB[d], ('\n' + note) if note else ''), fontsize=8,
                         color='#b00020' if 'REJECTED' in note else INK)
    fig.suptitle('Confirm the fibres: each recording on its own contrast, 40 um crops. White dashed = the day-1 outline moved by the local shift, yellow = suite2p ROI(s) there.', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.98)); fig.savefig(os.path.join(OUT, '0_pick_confirm_' + TAG + '.png'), dpi=80); plt.close(fig)


def overview(P, cand):
    S = P[0]['S']; img = P[0]['photons']; yr, xr = S.yr, S.xr
    fig, ax = plt.subplots(figsize=(15, 8.2)); sub = img[yr[0]:yr[1], xr[0]:xr[1]]
    ext = [xr[0] * S.px, xr[1] * S.px, yr[1] * S.py, yr[0] * S.py]
    ax.imshow(sub, cmap='gray', vmin=np.percentile(sub, 1), vmax=np.percentile(sub, 99.7), extent=ext)
    for c in cand:
        y, x = fibre_mask_um(P[0], c['rois']); long_ = c['geom']['length'] >= MIN_LEN_UM
        m = np.zeros(S.shape, float)
        for i in c['rois']: yy, xx = roi_pixels(S)[i]; m[yy, xx] = 1.0
        ax.contour((np.arange(S.shape[1])) * S.px, (np.arange(S.shape[0])) * S.py, m, [0.5], colors='#00e5ff' if long_ else '#ffd400', linewidths=1.0 if long_ else 0.6)
        if long_: ax.text(x.max() + 0.8, y.mean(), str(c['fib']), color='#00e5ff', fontsize=11, fontweight='bold', va='center')
    gl = {d: -global_shift(DAYS[0], DAYS[d]) for d in (1, 2)}
    h = (yr[1] - yr[0]) * S.py
    for d, col in ((1, '#ff8c00'), (2, '#7fff00')):
        y_hi = h - gl[d][0] if d else h                       # last row of day 1 that is also inside the field of day d (own frame 0 .. h)
        ax.axhline(y_hi + yr[0] * S.py, color=col, lw=1.0, ls='--'); ax.text(xr[0] * S.px + 1, y_hi + yr[0] * S.py - 0.8, '%s field ends here (below this line the axon is not in view)' % DAYLAB[d], color=col, fontsize=8, va='bottom')
    ax.set_title('%s: every fibre (touching suite2p ROIs) outlined; cyan + number = at least %.0f um long (candidates to follow), yellow = shorter (boutons / blebs / pieces). Axes in um.' % (DAYLAB[0], MIN_LEN_UM), fontsize=10)
    ax.set_xlabel('x (um)'); ax.set_ylabel('y (um)')
    fig.tight_layout(); fig.savefig(os.path.join(OUT, '0_pick_overview_' + TAG + '.png'), dpi=110); plt.close(fig)


# ------------------------------------------------------------------------------------------------ other days
LATER = [A + '261109_1506', A + '261111_1452', A + '261111_1626', A + '261112_1408', A + '261123_1410', A + '261123_1459']


def stage_survey(fibres=(0, 2, 13, 4)):
    """is the day-1 fibre found again on the recordings after 11-06?  (search +-40 um, same accept rule: clear peak AND within MAX_DIFF_UM of the whole-field shift)"""
    open(os.path.join(OUT, 'survey_results.txt'), 'w').write('')
    pick = pickle.load(open(os.path.join(CACHE, 'same_axon_pick_' + TAG + '.pkl'), 'rb'))['all']
    chk = {r['recording']: r for r in csv.DictReader(open(os.path.join(sbf.OUT, 'three_checks', 'checks.csv')))}
    names = [DAYS[1]] + LATER; P0 = prepare(DAYS[0]); PP = {n: prepare(n) for n in names}
    cs = {c['fib']: c for c in pick if c['fib'] in fibres}
    table = {}
    for k in fibres:
        c = cs[k]
        for n in names:
            m = local_match(P0, PP[n], c['centre'], search_um=40.0); gl = -global_shift(DAYS[0], n)
            if m is not None:
                m = dict(m, global_d=gl, diff_um=float(np.hypot(*(m['d'] - gl)))); m['ok'] = bool(m['ok'] and m['diff_um'] <= MAX_DIFF_UM)
            table[(k, n)] = m
    with open(os.path.join(OUT, 'survey_results.txt'), 'w') as f:
        hdr = '%-8s ' % 'fibre' + ' '.join('%-17s' % SS.label(n) for n in names)
        f.write('local match of the day-1 (%s) fibres: r (2nd best peak) / km off the whole-field shift / ACCEPTED or rejected\n' % DAYLAB[0])
        f.write('three-check verdict of the recording: ' + '; '.join('%s: %s' % (SS.label(n), chk.get(SS.label(n), {}).get('verdict', 'not in the table')) for n in names) + '\n' + hdr + '\n')
        for k in fibres:
            row = []
            for n in names:
                m = table[(k, n)]
                row.append('%-17s' % ('outside' if m is None else '%.2f(%.2f) %.1f %s' % (m['r'], m['r2'], m['diff_um'], 'OK' if m['ok'] else 'no')))
            f.write('%-8s ' % ('fibre %d' % k) + ' '.join(row) + '\n')
    print(open(os.path.join(OUT, 'survey_results.txt')).read())
    # picture: rows = fibres, columns = day 1 + recordings, own contrast, white dashed = day-1 outline moved by the local shift (whole-field shift where rejected)
    half = 15.0
    fig, axs = plt.subplots(len(fibres), 1 + len(names), figsize=(2.9 * (1 + len(names)), 3.1 * len(fibres)))
    for r_, k in enumerate(fibres):
        c = cs[k]
        for j, n in enumerate([DAYS[0]] + names):
            ax = axs[r_, j]; ax.set_xticks([]); ax.set_yticks([])
            if j == 0: Pn, centre, ttl, col = P0, c['centre'], 'FIBRE %d  %s' % (k, DAYLAB[0]), INK
            else:
                Pn = PP[n]; m = table[(k, n)]
                if m is None: ax.text(0.5, 0.5, 'outside the field', ha='center', va='center', transform=ax.transAxes, fontsize=8); ax.set_title(SS.label(n), fontsize=8); continue
                use = m['d'] if m['ok'] else m['global_d']; centre = (c['centre'][0] + use[0], c['centre'][1] + use[1])
                ttl = '%s  r %.2f (2nd %.2f)\n%s' % (SS.label(n), m['r'], m['r2'], ('%.1f um off, ACCEPTED' % m['diff_um']) if m['ok'] else 'rejected (%.1f um off): whole-field spot' % m['diff_um']); col = INK if m['ok'] else '#b00020'
            im = photon_crop(Pn, centre, half, n=200)
            ax.imshow(im, cmap='gray', vmin=np.percentile(im, 1), vmax=np.percentile(im, 99.7), extent=[-half, half, half, -half])
            m0 = mask_crop(P0, c['rois'], c['centre'], half, n=200)
            ax.contour(np.linspace(-half, half, 200), np.linspace(-half, half, 200), m0, [0.5], colors='w', linewidths=0.7, linestyles='--')
            ax.set_title(ttl, fontsize=7, color=col)
    fig.suptitle('Is the day-1 fibre found again after 11-06?  30 um crops, each on its own contrast; white dashed = day-1 outline moved by the local shift', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(os.path.join(OUT, '0_survey_later_days_' + TAG + '.png'), dpi=72); plt.close(fig)


# ------------------------------------------------------------------------------------------------ search: which fibres are found on 11-05, 11-06 AND a later recording?
SOURCES = [A + '261105_1520', A + '261105_1423', A + '261106_1317']          # fibres of these recordings are the candidates
RECS_11_05_06 = [A + '261105_1520', A + '261105_1423', A + '261106_1317']


def match_any(Ps, Pt, centre, src, tgt):
    """local match with a 20 um patch, and a 14 um patch when the 20 um one does not fit into the field; accept rule as everywhere"""
    global PATCH_UM
    keep, out = PATCH_UM, None
    try:
        for pu in (20.0, 14.0):
            PATCH_UM = pu; m = local_match(Ps, Pt, centre, search_um=40.0)
            if m is not None: out = dict(m, patch=pu); break
    finally: PATCH_UM = keep
    if out is None: return None
    gl = -global_shift(src, tgt); out.update(global_d=gl, diff_um=float(np.hypot(*(out['d'] - gl)))); out['ok'] = bool(out['ok'] and out['diff_um'] <= MAX_DIFF_UM)
    return out


def stage_search():
    open(os.path.join(OUT, 'search_results.txt'), 'w').write('')
    names = RECS_11_05_06 + LATER
    P = {n: prepare(n) for n in names}; tab = SS.sessions_table()
    cands = []
    for src in SOURCES:
        rec = W.mt.Rec(src); rois, fib = W.fibre_ids(rec)
        for k in range(int(fib.max()) + 1):
            rr = [int(i) for i in rois[fib == k]]; g = fibre_geometry(P[src], rr)
            if g['length'] < MIN_LEN_UM: continue
            y, x = fibre_mask_um(P[src], rr)
            cands.append(dict(src=src, fib=k, rois=rr, centre=(float(y.mean()), float(x.mean())), geom=g, res={}))
    print('%d fibre-like (>= %.0f um) fibres in the three source recordings' % (len(cands), MIN_LEN_UM), flush=True)
    for c in cands:
        for t in names:
            if t != c['src']: c['res'][t] = match_any(P[c['src']], P[t], c['centre'], c['src'], t)
    # position in the 11-05 15:20 frame, to drop duplicates of one physical fibre
    ref = SOURCES[0]
    for c in cands:
        if c['src'] == ref: c['pos'] = np.array(c['centre'])
        else:
            m = c['res'][ref]; c['pos'] = None if m is None else np.array(c['centre']) + (m['d'] if m['ok'] else m['global_d'])
    uniq = []
    for c in sorted(cands, key=lambda c: (SOURCES.index(c['src']), -c['geom']['length'])):
        if c['pos'] is not None and any(u['pos'] is not None and np.hypot(*(u['pos'] - c['pos'])) < 6.0 for u in uniq): continue
        uniq.append(c)
    f = open(os.path.join(OUT, 'search_results.txt'), 'w')
    def W_(t): f.write(t + '\n'); print(t, flush=True)
    W_('later recordings: ' + '; '.join('%s = %s, level %s, spout %s' % (SS.label(n), tab[n]['task_type'], tab[n].get('task_level', '?'), tab[n]['spout'] or '-') for n in LATER))
    W_('recordings of 11-05 / 11-06: ' + '; '.join('%s = %s, level %s' % (SS.label(n), tab[n]['task_type'], tab[n].get('task_level', '?')) for n in RECS_11_05_06))
    W_('')
    W_('%d distinct fibre-like fibres (>= %.0f um, source recording, number, length, ROIs).  Cell = local match r / ACCEPTED or rejected (r), - = outside the field of that recording' % (len(uniq), MIN_LEN_UM))
    hdr = '%-22s %5s %4s | ' % ('fibre (source #)', 'um', 'ROIs') + ' '.join('%-11s' % SS.label(n) for n in names)
    W_(hdr)
    rows = []
    for c in uniq:
        cells = []
        for n in names:
            if n == c['src']: cells.append('(source)'); continue
            m = c['res'][n]; cells.append('-' if m is None else ('ok %.2f%s' % (m['r'], '*' if m['patch'] < 20 else '') if m['ok'] else 'no %.2f' % m['r']))
        c['cells'] = cells
        W_('%-22s %5.0f %4d | ' % ('%s #%d' % (SS.label(c['src']), c['fib']), c['geom']['length'], len(c['rois'])) + ' '.join('%-11s' % x for x in cells))
    W_('(* = 14 um patch because 20 um did not fit)')
    W_('')
    def ok_on(c, n): return n == c['src'] or (c['res'].get(n) is not None and c['res'][n]['ok'])
    both = [c for c in uniq if all(ok_on(c, n) for n in (RECS_11_05_06[0], RECS_11_05_06[2]))]
    W_('fibres found on 11-05 15:20 AND 11-06 13:17: %s' % ['%s #%d' % (SS.label(c['src']), c['fib']) for c in both])
    for n in LATER:
        hit = [c for c in both if ok_on(c, n)]
        W_('  also on %s (%s, level %s, spout %s): %s' % (SS.label(n), tab[n]['task_type'], tab[n].get('task_level', '?'), tab[n]['spout'] or '-', ['%s #%d (%.0f um)' % (SS.label(c['src']), c['fib'], c['geom']['length']) for c in hit] or 'none'))
    f.close()
    pickle.dump(dict(uniq=uniq, both=[(c['src'], c['fib']) for c in both]), open(os.path.join(CACHE, 'same_axon_search.pkl'), 'wb'))
    search_figure(P, both, names)


def search_figure(P, both, names, half=15.0):
    show = [c for c in both if sum(1 for n in LATER if (c['res'].get(n) is not None and c['res'][n]['ok'])) >= 1][:8]
    if not show: print('no fibre found on 11-05, 11-06 and a later recording'); return
    fig, axs = plt.subplots(len(show), len(names), figsize=(2.55 * len(names), 2.75 * len(show))); axs = np.atleast_2d(axs)
    for r_, c in enumerate(show):
        src = c['src']
        for j, n in enumerate(names):
            ax = axs[r_, j]; ax.set_xticks([]); ax.set_yticks([])
            if n == src: centre, m, ttl, col = c['centre'], None, '%s fibre %d (%.0f um)\nSOURCE' % (SS.label(n), c['fib'], c['geom']['length']), INK
            else:
                m = c['res'][n]
                if m is None: ax.text(0.5, 0.5, 'outside the field', ha='center', va='center', transform=ax.transAxes, fontsize=8); ax.set_title(SS.label(n), fontsize=7); continue
                use = m['d'] if m['ok'] else m['global_d']; centre = (c['centre'][0] + use[0], c['centre'][1] + use[1])
                ttl = '%s  r %.2f (2nd %.2f)\n%s' % (SS.label(n), m['r'], m['r2'], 'accepted, %.1f um off' % m['diff_um'] if m['ok'] else 'rejected (%.1f um off)' % m['diff_um']); col = INK if m['ok'] else '#b00020'
            im = photon_crop(P[n], centre, half, n=200)
            ax.imshow(im, cmap='gray', vmin=np.percentile(im, 1), vmax=np.percentile(im, 99.7), extent=[-half, half, half, -half])
            m0 = mask_crop(P[src], c['rois'], c['centre'], half, n=200)
            ax.contour(np.linspace(-half, half, 200), np.linspace(-half, half, 200), m0, [0.5], colors='w', linewidths=0.7, linestyles='--')
            ax.set_title(ttl, fontsize=6.5, color=col)
    fig.suptitle('Fibres (>= %.0f um) found on 11-05 15:20 and 11-06 13:17 and on at least one later recording; 30 um crops, each on its own contrast; white dashed = source outline moved by the local shift' % MIN_LEN_UM, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(os.path.join(OUT, '0_search_after_1106.png'), dpi=95); plt.close(fig)


# ------------------------------------------------------------------------------------------------ stage 1
def stage_match():
    open(os.path.join(OUT, 'results.txt'), 'w').write('')
    P = [prepare(n) for n in DAYS]
    R1 = W.load(DAYS[0]); S1 = P[0]['S']; n = int(R1['t'][-1])
    good = ~R1['bad5'][np.minimum((np.arange(n) // 300).astype(int), len(R1['bad5']) - 1)]
    cand = []
    for k in range(R1['nf']):
        idx = np.flatnonzero(R1['fib'] == k); rois = R1['rois'][idx]
        y, x = fibre_mask_um(P[0], rois)
        x1 = PL.bins(R1['X'][k], R1['t'], n); x1 = np.where(good, x1, np.nan); v = x1[np.isfinite(x1)]
        noise = 1.4826 * np.median(np.abs(np.diff(v))) / np.sqrt(2)
        cand.append(dict(fib=k, rois=[int(i) for i in rois], centre=(float(y.mean()), float(x.mean())), snr=float((np.percentile(v, 99) - np.median(v)) / max(noise, 1e-9)), area=len(y)))
    order = sorted(cand, key=lambda c: -c['snr']); pick = []
    for c in order:
        if all(np.hypot(c['centre'][0] - p['centre'][0], c['centre'][1] - p['centre'][1]) >= MIN_SPACING_UM for p in pick): pick.append(c)
    log('day 1 %s: %d fibres, ranked by signal-to-noise (99th percentile - median over the noise of one 1 s step), >= %.0f um apart; %.0f um patches' % (DAYLAB[0], len(cand), MIN_SPACING_UM, PATCH_UM))
    tried = []
    for c in pick:
        res = []
        for d in (1, 2):
            m = local_match(P[0], P[d], c['centre'])
            gl = -global_shift(DAYS[0], DAYS[d])
            if m is not None:
                m = dict(m, global_d=gl, diff_um=float(np.hypot(*(m['d'] - gl)))); m['ok'] = bool(m['ok'] and m['diff_um'] <= MAX_DIFF_UM)
            res.append(m)
        c = dict(c, res=res); tried.append(c)
        txt = '  '.join('%s: %s' % (DAYLAB[d + 1], 'patch not inside the field' if r is None else 'r %.2f (2nd %.2f) %s shift (%+.1f, %+.1f) um, whole-field (%+.1f, %+.1f), differ %.1f um' %
                          (r['r'], r['r2'], 'ACCEPTED' if r['ok'] else 'rejected', r['d'][0], r['d'][1], r['global_d'][0], r['global_d'][1], r['diff_um'])) for d, r in enumerate(res))
        log('  candidate fibre %d at (%.0f, %.0f) um, %d ROIs, SNR %.1f | %s' % (c['fib'], c['centre'][0], c['centre'][1], len(c['rois']), c['snr'], txt))
    keep = [c for c in tried if all(r is not None and r['ok'] for r in c['res'])][:N_KEEP]
    log('accepted on both other days (r >= %.2f, >= %.2f above the best peak more than %.0f um away, within %.0f um of the whole-field shift): fibres %s' % (MIN_R, MIN_MARGIN, SEP_UM, MAX_DIFF_UM, [c['fib'] for c in keep]))
    pickle.dump(dict(tried=tried, keep=[c['fib'] for c in keep]), open(os.path.join(CACHE, 'same_axon_match_' + TAG + '.pkl'), 'wb'))
    figure_match(P, tried)
    return P, tried, keep


def photon_crop(P, centre_um, half_um, n=120):
    S = P['S']; ys = centre_um[0] + np.linspace(-half_um, half_um, n); xs = centre_um[1] + np.linspace(-half_um, half_um, n)
    yy, xx = np.meshgrid(ys / S.py, xs / S.px, indexing='ij')
    return ndi.map_coordinates(P['photons'], [yy, xx], order=1, mode='nearest')


def mask_crop(P, rois, centre_um, half_um, n=120):
    S = P['S']; pix = roi_pixels(S); img = np.zeros(S.shape, float)
    for i in rois: img[pix[i][0], pix[i][1]] = 1.0
    ys = centre_um[0] + np.linspace(-half_um, half_um, n); xs = centre_um[1] + np.linspace(-half_um, half_um, n)
    yy, xx = np.meshgrid(ys / S.py, xs / S.px, indexing='ij')
    return ndi.map_coordinates(img, [yy, xx], order=0, mode='constant')


def located(P, c, res, d):
    """centre of the axon in recording d (um) and the ROIs under the displaced day-1 outline"""
    y, x = fibre_mask_um(P[0], c['rois']); dy, dx = res[d - 1]['d']
    under = rois_under(P[d], y + dy, x + dx)
    return (c['centre'][0] + dy, c['centre'][1] + dx), under, (y + dy, x + dx)


def figure_match(P, tried_all, path=None, need_both=True, title_extra=''):
    tried = [c for c in tried_all if (not need_both) or all(r is not None for r in c['res'])]
    n = len(tried); rows = max(1, (n + 1) // 2)
    fig, axs = plt.subplots(rows, 6, figsize=(15, 2.7 * rows + 0.8)); axs = np.atleast_2d(axs)
    half = 15.0
    for k, c in enumerate(tried):
        r_, c_ = k // 2, (k % 2) * 3
        vmax = np.percentile(photon_crop(P[0], c['centre'], half), 99.7)          # one photon scale per axon, set by its day-1 crop
        for d in range(3):
            ax = axs[r_, c_ + d]; ax.set_xticks([]); ax.set_yticks([])
            if d == 0: centre, rois, res = c['centre'], c['rois'], None
            else:
                res = c['res'][d - 1]
                if res is None: ax.text(0.5, 0.5, 'not in field', ha='center', transform=ax.transAxes); continue
                centre, under, _ = located(P, c, c['res'], d); rois = [u[0] for u in under]
            ax.imshow(photon_crop(P[d], centre, half), cmap='gray', vmin=0, vmax=vmax, extent=[-half, half, half, -half])
            m = mask_crop(P[d], rois, centre, half)
            if m.max() > 0: ax.contour(np.linspace(-half, half, m.shape[1]), np.linspace(-half, half, m.shape[0]), m, [0.5], colors='#00e5ff' if d == 0 else '#ffd400', linewidths=0.8)
            if d == 0: ax.set_title('FIBRE %d  %.0f um long, %d ROIs, SNR %.0f\n%s' % (c['fib'], c['geom']['length'], len(c['rois']), c['snr'], DAYLAB[0]), fontsize=6.5, fontweight='bold') if 'geom' in c else ax.set_title('fibre %d  SNR %.0f\n%s' % (c['fib'], c['snr'], DAYLAB[0]), fontsize=6.5)
            else: ax.set_title('%s  r %.2f (2nd %.2f)\n%.1f um off%s' % (DAYLAB[d], res['r'], res['r2'], res['diff_um'], '' if res['ok'] else ', REJECTED'), fontsize=6.5, color=INK if res['ok'] else '#b00020')
    for k in range(n, rows * 2):
        for d in range(3): axs[k // 2, (k % 2) * 3 + d].axis('off')
    fig.suptitle('Candidate axons of day 1 found again locally on day 2 and day 3 (30 um crops, one photon scale per axon; outline = suite2p ROI(s) under the displaced day-1 outline;\n'
                 'off = distance of the local shift from the whole-field shift). Check that the neighbouring bright spots sit in the same place.', fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig(path or os.path.join(OUT, '1_local_match.png'), dpi=110); plt.close(fig)


# ------------------------------------------------------------------------------------------------ stage 2
FIBRE = int(os.environ.get('FIBRE', '0'))                                   # the fibre confirmed by the user (number on 0_pick_overview)
EXTRA = [A + '261111_1452', A + '261111_1626', A + '261112_1408']          # later recordings of the same fibre, page 2 only


def behaviour(name, n):
    B = FB.usable(name); tc = B['tc']
    X = sbf.xs_vars(name, ['FacePadME', 'PupilArea', 'PupilBad'])
    face = np.log(np.maximum(np.asarray(X['FacePadME'], float), 1e-6))
    pup = np.asarray(X.get('PupilArea', []), float); bad = np.asarray(X.get('PupilBad', []), float)
    pup = np.where((bad > 0) | (pup <= 0), np.nan, pup) if pup.size == tc.size and bad.size == tc.size else np.full(tc.size, np.nan)
    state, _ = BA.state_trace(name, n)
    return dict(state=state, face=PL.bins(face, tc, n)[:n], pupil=PL.bins(pup, tc, n)[:n], run=PL.bins(B['run'].astype(float), tc, n)[:n])


def locate(P0, Pd, c, m):
    """centre (um) of the day-1 fibre in recording d, the suite2p ROIs under its displaced outline"""
    y, x = fibre_mask_um(P0, c['rois']); dy, dx = m['d']
    return (c['centre'][0] + dy, c['centre'][1] + dx), rois_under(Pd, y + dy, x + dx)


def day_axon(P0, Pd, name, c, m):
    """signal of the axon and the behaviour in one recording (m = local match, None = day 1 itself)"""
    R = W.load(name); n = int(R['t'][-1]); fs = R['fs']; nfr = len(R['t'])
    dark = sbf.dark_level(name); dd = sbf.bq.s2p_dir(name)
    F = np.load(os.path.join(dd, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(dd, 'Fneu.npy'), mmap_mode='r')
    if m is None: centre, rois, under = c['centre'], list(c['rois']), None
    else:
        centre, under = locate(P0, Pd, c, m); acc = [u for u in under if u[2]]; use = acc if acc else under
        if not use: return None
        rois = [u[0] for u in use]
    sig = np.mean([sbf.trace(F[i, :nfr], Fn[i, :nfr], fs, dark) for i in rois], 0)
    good = ~R['bad5'][np.minimum((np.arange(n) // 300).astype(int), len(R['bad5']) - 1)]
    x1 = np.where(good, PL.bins(sig, R['t'], n), np.nan)
    return dict(name=name, n=n, good=good, beh=behaviour(name, n), x1=x1, rois=[int(i) for i in rois], accepted=[bool(Pd['S'].accepted[i]) for i in rois],
                under=None if under is None else [(int(u[0]), round(u[1], 2), u[2]) for u in under], centre=centre, match=m)


def stage_traces():
    open(os.path.join(OUT, 'results.txt'), 'w').write('')
    pick = pickle.load(open(os.path.join(CACHE, 'same_axon_pick_' + TAG + '.pkl'), 'rb'))['all']
    c = next(x for x in pick if x['fib'] == FIBRE)
    P0 = prepare(DAYS[0]); T = dict(c=c, days=[], extra=[])
    log('fibre %d of %s: %.0f um long, %d ROIs' % (FIBRE, DAYLAB[0], c['geom']['length'], len(c['rois'])))
    for d, name in enumerate(DAYS):
        m = None if d == 0 else c['res'][d - 1]
        if d and (m is None or not m['ok']): raise SystemExit('fibre %d is not accepted on %s: pick another fibre' % (FIBRE, DAYLAB[d]))
        Pd = P0 if d == 0 else prepare(name)
        day = day_axon(P0, Pd, name, c, m)
        if day is None: raise SystemExit('no suite2p ROI under the fibre on %s' % DAYLAB[d])
        T['days'].append(day); print('traces done', DAYLAB[d], flush=True)
    for name in EXTRA:
        if FB.usable(name) is None: log('%s: no usable behaviour record in the pipeline (running.py LOST / excluded: camera frame drops), left out' % SS.label(name)); continue
        Pd = prepare(name); m = local_match(P0, Pd, c['centre'], search_um=40.0); gl = -global_shift(DAYS[0], name)
        if m is None: log('%s: fibre outside the field, left out' % SS.label(name)); continue
        m = dict(m, global_d=gl, diff_um=float(np.hypot(*(m['d'] - gl)))); m['ok'] = bool(m['ok'] and m['diff_um'] <= MAX_DIFF_UM)
        if not m['ok']: log('%s: local match rejected (r %.2f, 2nd %.2f, %.1f um off), left out' % (SS.label(name), m['r'], m['r2'], m['diff_um'])); continue
        day = day_axon(P0, Pd, name, c, m)
        if day is None: log('%s: no ROI under the fibre, left out' % SS.label(name)); continue
        T['extra'].append(day); print('traces done (extra)', SS.label(name), flush=True)
    pickle.dump(T, open(os.path.join(CACHE, 'same_axon_traces_%s_f%d.pkl' % (TAG, FIBRE)), 'wb'))
    return T


# ------------------------------------------------------------------------------------------------ stats
def link_stats(x1, state, mask=None, seed=0, n=500):
    x, y = x1.copy(), state.copy()
    if mask is not None: x = np.where(mask, x, np.nan); y = np.where(mask, y, np.nan)
    return PL.link(x, y, np.random.default_rng(seed), n=n)


def rolling(x, y, lag, win=300, step=60, min_ok=200):
    ys = np.roll(y, -int(lag)); t, r = [], []
    for s in range(0, len(x) - win + 1, step):
        a, b = x[s:s + win], ys[s:s + win]; ok = np.isfinite(a) & np.isfinite(b)
        t.append(s + win / 2); r.append(np.corrcoef(a[ok], b[ok])[0, 1] if ok.sum() >= min_ok and a[ok].std() > 0 and b[ok].std() > 0 else np.nan)
    return np.array(t), np.array(r)


def rolling_chance(x, y, lag, rng, n=100):
    vals = []
    for _ in range(n):
        t, r = rolling(x, np.roll(y, int(rng.integers(60, len(y) - 60))), lag); vals.append(np.abs(r))
    return float(np.nanpercentile(np.concatenate(vals), 95))


def pick_stretch(day, first_s=1800):
    """5-min stretch with the largest spread of the behaviour state (behaviour only), in the first 30 min, signal complete"""
    st = day['beh']['state']; best, score = None, -1
    for s in range(0, min(first_s, day['n'] - STRETCH_S), 30):
        w = slice(s, s + STRETCH_S)
        if not day['good'][w].all() or np.isfinite(st[w]).mean() < 0.95: continue
        sc = float(np.nanstd(st[w]))
        if sc > score: best, score = s, sc
    return best


# ------------------------------------------------------------------------------------------------ stage 3
def style(ax):
    ax.set_xticks([]); ax.set_yticks([]); ax.patch.set_alpha(0)
    for sp in ax.spines.values(): sp.set_visible(False)


def figure_page1(T, P):
    c = T['c']; days = T['days']
    stat = [link_stats(day['x1'], day['beh']['state'], seed=d) for d, day in enumerate(days)]
    lag1 = stat[0][2]
    fig = plt.figure(figsize=(13, 11.5)); gs = fig.add_gridspec(6, 3, height_ratios=[2.6, 1.5, 0.7, 0.55, 0.55, 1.6], hspace=0.28, wspace=0.12, left=0.07, right=0.95, top=0.9, bottom=0.05)
    half = 15.0
    crops = [(photon_crop(P[d], day['centre'], half), mask_crop(P[d], day['rois'], day['centre'], half)) for d, day in enumerate(days)]
    vmax = np.percentile(crops[0][0], 99.7)
    stretches = [pick_stretch(day) for day in days]
    xs = [day['x1'][s:s + STRETCH_S] for day, s in zip(days, stretches)]
    lo, hi = min(np.nanpercentile(x, 0.5) for x in xs), max(np.nanpercentile(x, 99.5) for x in xs); bar = 10 if hi - lo > 25 else 5
    for d, day in enumerate(days):
        s = stretches[d]; t = np.arange(STRETCH_S); sl = slice(s, s + STRETCH_S); b = day['beh']
        ax = fig.add_subplot(gs[0, d]); style(ax)
        ax.imshow(crops[d][0], cmap='gray', vmin=0, vmax=vmax, extent=[-half, half, half, -half])
        ax.contour(np.linspace(-half, half, 120), np.linspace(-half, half, 120), crops[d][1], [0.5], colors='#ffd400', linewidths=1.0)
        ax.plot([half - 8, half - 3], [half - 1.5, half - 1.5], color='w', lw=2); ax.text(half - 5.5, half - 2.2, '5 um', color='w', ha='center', va='bottom', fontsize=7)
        sub = '' if all(day['accepted']) else '  (some ROIs not accepted in curation)'
        r, ch, lag = stat[d]
        ax.set_title('%s\nr = %+.2f  (lag %+d s, chance <= %.2f)%s' % (DAYLAB[d], r, lag, ch, sub), fontsize=10, color=DCOL[d], fontweight='bold')
        ax = fig.add_subplot(gs[1, d]); style(ax)
        run = np.nan_to_num(b['run'][sl]) > 0.5; edges = np.flatnonzero(np.diff(np.r_[0, run.astype(int), 0]))
        for e0, e1 in zip(edges[::2], edges[1::2]): ax.axvspan(e0 - 0.5, e1 - 0.5, color=GREY, lw=0, zorder=0)
        ax.plot(t, day['x1'][sl], color=INK, lw=0.7); ax.set_xlim(0, STRETCH_S); ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.08 * (hi - lo))
        if d == 0: ax.annotate('axon', xy=(0, 0.5), xycoords='axes fraction', xytext=(-6, 0), textcoords='offset points', ha='right', va='center', fontsize=8)
        if d == 2:
            ax.plot([STRETCH_S * 1.01] * 2, [lo, lo + bar], color=INK, lw=1.4, clip_on=False); ax.annotate('%d %%' % bar, xy=(STRETCH_S * 1.015, lo + bar / 2), va='center', fontsize=7, annotation_clip=False)
        for row, (key, nm) in enumerate((('state', 'behaviour state'), ('face', 'whisker pad\nmotion (log)'), ('pupil', 'pupil'))):
            ax = fig.add_subplot(gs[2 + row, d]); style(ax)
            for e0, e1 in zip(edges[::2], edges[1::2]): ax.axvspan(e0 - 0.5, e1 - 0.5, color=GREY, lw=0, zorder=0)
            ax.plot(t, b[key][sl], color=INK2 if key != 'state' else INK, lw=0.7); ax.set_xlim(0, STRETCH_S)
            if d == 0: ax.annotate(nm, xy=(0, 0.5), xycoords='axes fraction', xytext=(-6, 0), textcoords='offset points', ha='right', va='center', fontsize=7)
            if row == 2:
                ax.plot([STRETCH_S - 60, STRETCH_S], [-0.15, -0.15], color=INK, lw=1.4, transform=ax.get_xaxis_transform(), clip_on=False)
                ax.annotate('1 min  (grey = running; stretch from minute %.0f)' % (s / 60), xy=(STRETCH_S, -0.3), xycoords=ax.get_xaxis_transform(), ha='right', va='top', fontsize=7, color=INK2, annotation_clip=False)
    ax = fig.add_subplot(gs[5, :]); x0 = 0.0; gap = 600.0; rng = np.random.default_rng(5)
    for d, day in enumerate(days):
        t, r = rolling(day['x1'], day['beh']['state'], lag1)
        ch = rolling_chance(day['x1'], day['beh']['state'], lag1, rng)
        ax.fill_between([x0, x0 + day['n']], -ch, ch, color='#d9d9d9', lw=0); ax.plot(x0 + t, r, color=DCOL[d], lw=1.6)
        ax.text(x0 + day['n'] / 2, 0.97, '%s   %.0f min' % (DAYLAB[d], day['n'] / 60), ha='center', va='top', fontsize=9, color=DCOL[d], fontweight='bold')
        x0 += day['n'] + gap
    ax.axhline(0, color=INK2, lw=0.6); ax.set_ylim(-0.6, 1.0); ax.set_xticks([]); ax.set_ylabel('r with behaviour state\n(5-min windows, lag %+d s)' % lag1, fontsize=8)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    ax.text(0.005, 0.03, 'grey band = chance (95th percentile after shifting the behaviour in time)', transform=ax.transAxes, fontsize=7, color=INK2)
    fig.suptitle('The same axon (fibre %d, %.0f um long) on three days, same task (lick task, square level 2.5 adaptive, spout): correlation with behaviour' % (c['fib'], c['geom']['length']), fontsize=12.5, y=0.975)
    fig.text(0.07, 0.935, "crops 30 um on one photon scale, yellow = suite2p ROI(s) of the axon, found again locally (no whole-field registration); traces in % of the axon's brightness, same scale on all days", fontsize=8, color=INK2)
    fig.savefig(os.path.join(OUT, '2_axon_%d.png' % c['fib']), dpi=110); plt.close(fig)
    return stat


def figure_page2(T):
    chk = {r['recording']: r for r in csv.DictReader(open(os.path.join(sbf.OUT, 'three_checks', 'checks.csv')))}
    recs = T['days'] + T['extra']; cols = DCOL + ['#8c8c8c'] * len(T['extra']); st = []
    for i, day in enumerate(recs):
        s_ = day['beh']['state']; run = np.nan_to_num(day['beh']['run']) > 0.5
        st.append(dict(all=link_stats(day['x1'], s_, seed=i), run=link_stats(day['x1'], s_, mask=run, seed=i + 10), pct_run=100 * float(run.mean())))
    fig, axs = plt.subplots(2, 1, figsize=(11.5, 7.5), sharey=True)
    for ax, key, ttl in ((axs[0], 'all', 'whole recording'), (axs[1], 'run', 'only the seconds with the mouse running (the narrow behaviour range of 11-06)')):
        for i, (day, col) in enumerate(zip(recs, cols)):
            val, ch, lag = st[i][key]
            if np.isfinite(val): ax.bar(i, val, 0.7, color=col); ax.plot([i - 0.35, i + 0.35], [ch, ch], color=INK, lw=1.6)
            else: ax.text(i, 0.02, 'n/a', ha='center', fontsize=8, color=INK2)
            if np.isfinite(val): ax.text(i, val + (0.02 if val >= 0 else -0.02), '%+.2f' % val, ha='center', va='bottom' if val >= 0 else 'top', fontsize=8)
        ax.axhline(0, color=INK2, lw=0.6); ax.set_xticks(range(len(recs))); ax.set_ylim(0, 0.68)
        tab = SS.sessions_table()
        ax.set_xticklabels(['%s\n%s, spout %s\nrunning %.0f %% of seconds\nrecording: %s' % (SS.label(d['name']), tab[d['name']]['task_type'], tab[d['name']]['spout'] or '?', st[i]['pct_run'],
                                                                                   chk.get(SS.label(d['name']), {}).get('verdict', 'no verdict').split(':')[0]) for i, d in enumerate(recs)], fontsize=7.5)
        ax.set_ylabel('r with behaviour state'); ax.set_title(ttl, fontsize=10, loc='left'); [ax.spines[s].set_visible(False) for s in ('top', 'right')]
    fig.suptitle('Fibre %d on every recording where it was found again\n(black tick = chance, 95th percentile after shifting the behaviour in time; grey = later days, not in the main figure)' % T['c']['fib'], fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(os.path.join(OUT, '3_fibre_%d_all_days.png' % T['c']['fib']), dpi=110); plt.close(fig)
    return st


def stage_figure():
    T = pickle.load(open(os.path.join(CACHE, 'same_axon_traces_%s_f%d.pkl' % (TAG, FIBRE)), 'rb')); P = [prepare(n) for n in DAYS]
    for d, day in enumerate(T['days']): log('%s: %.0f min, running %.0f %% of the seconds; ROIs used %s (accepted %s)' % (DAYLAB[d], day['n'] / 60, 100 * np.nanmean(np.nan_to_num(day['beh']['run']) > 0.5), day['rois'], day['accepted']))
    st = figure_page1(T, P)
    log('page 1: ' + ' | '.join('%s r %+.2f chance %.2f lag %+d' % (DAYLAB[d], *st[d]) for d in range(3)))
    st2 = figure_page2(T)
    for day, s_ in zip(T['days'] + T['extra'], st2):
        log('%s: all r %+.2f (chance %.2f, lag %+d) | running only r %+.2f (chance %.2f) | running %.0f %% of seconds' % (SS.label(day['name']), *s_['all'], s_['run'][0], s_['run'][1], s_['pct_run']))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; stage = args[0] if args else 'figure'
    if stage == 'pick': stage_pick()
    if stage == 'survey': stage_survey()
    if stage == 'search': stage_search()
    if stage in ('traces', 'all'): stage_traces()
    if stage in ('figure', 'all'): stage_figure()


if __name__ == '__main__':
    main()
