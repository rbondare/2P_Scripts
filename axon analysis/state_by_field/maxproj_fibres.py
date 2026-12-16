"""Fibres chosen from the MAX PROJECTION and followed across all RB24 recordings: which fibre is visible on the most days?  (axon analysis/state_by_field)

    miniforge3\\python.exe -B maxproj_fibres.py            (about 20-30 min; Z: is only read; cache C:\\Users\\rbondarenko\\2P_cache\\state_by_field\\maxproj_fibres.pkl)

1. Candidates.  For one recording per day (the longest one) the suite2p max projection (ops['max_proj'] = Img_max of the aggregated files) is resampled to 0.5 um, z-scored, and a
   bright-ridge filter (Hessian, sigma 0.8-1.8 um, blob-like structures suppressed) is thresholded at its 90th percentile; connected pieces (gaps <= 2 um bridged) that are at least
   10 um long and clearly elongated (length / width >= 4) are the candidate fibres.  No suite2p ROI is used.
2. Following.  Each candidate (20 um patch around its centre, 14 um if that does not fit) is searched in the max projection of EVERY recording (band-passed z images, masked normalised
   cross-correlation, +-40 um).  A match counts when  r >= 0.45,  >= 0.10 above the best peak more than 8 um away,  the fibre is VISIBLE there (mean ridge strength under the displaced
   outline >= 50 % of that of the source), and the shift agrees with the whole-field shift of same_field_days/fov_similarity.csv within 3 um (pairs whose whole-field correlation is
   below 0.6 cannot be checked: 'unverified', not counted).
3. Candidates that are the same fibre (the source of one is matched onto the other, centres within 6 um) are merged; fibres are ranked by the number of DAYS with an accepted match.
Output  plots/state_by_field/maxproj_fibres/  results.txt, fibres.csv, pick_sheet.png
"""
import os, sys, csv, pickle, time
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sbf
import sets as SS
import same_axon_three_days as SA
import why_1106_images as WI
import fov_common as C

OUT = os.path.join(sbf.OUT, 'maxproj_fibres'); os.makedirs(OUT, exist_ok=True)
CACHE = os.path.join(sbf.CACHE, 'maxproj_fibres.pkl')
G = WI.G
MIN_LEN, MIN_ELONG, RIDGE_PCT, VIS_RATIO, GLOBAL_R_MIN, MAX_DIFF = 10.0, 4.0, 90, 0.5, 0.6, 3.0
INK, INK2 = '#1a1a1a', '#666666'
A24 = 'AnimalRB24_'
sim = {}
for _r in csv.DictReader(open(os.path.join(sbf.AX, 'plots', 'same_field_days', 'fov_similarity.csv'))):
    sim[(_r['a'], _r['b'])] = sim[(_r['b'], _r['a'])] = float(_r['r'])


def log(t):
    print(t, flush=True); open(os.path.join(OUT, 'results.txt'), 'a').write(t + '\n')


# ------------------------------------------------------------------------------------------------ images and ridges
def ridge_map(z):
    best = np.zeros_like(z)
    for s_um in (0.8, 1.2, 1.8):
        sg = s_um / G
        Hrr = ndi.gaussian_filter(z, sg, order=(2, 0)); Hcc = ndi.gaussian_filter(z, sg, order=(0, 2)); Hrc = ndi.gaussian_filter(z, sg, order=(1, 1))
        tmp = np.sqrt(((Hrr - Hcc) / 2) ** 2 + Hrc ** 2); l1 = (Hrr + Hcc) / 2 + tmp; l2 = (Hrr + Hcc) / 2 - tmp         # l2 <= l1; bright ridge: l2 << 0, l1 ~ 0
        rb = np.abs(l1) / (np.abs(l2) + 1e-9)
        v = np.where(l2 < 0, np.abs(l2) * np.exp(-rb ** 2 / (2 * 0.5 ** 2)), 0.0) * s_um ** 2
        best = np.maximum(best, v)
    return best


def prep(name):
    S = C.Sess(name, SA.INV, rois=False)
    if S.max_proj is None: return None
    g, m = WI.prep_array(S.max_proj, S); z = WI.zscore(g, m)
    b = WI.band(z, m, 0.7, 8.0); b = np.where(m, b, 0.0); b = np.clip(b / (b[m].std() + 1e-9), -3, 3)
    inner = ndi.binary_erosion(m, iterations=int(round(4.0 / G)))
    ridge = ridge_map(np.clip(z, -3, 8)); ridge = ridge / (np.percentile(ridge[inner], 95) + 1e-9)
    return dict(name=name, S=S, m=m, inner=inner, b=b, z=z, ridge=ridge)


def thin(img):
    """Zhang-Suen thinning of a binary image (skeleton), vectorised"""
    img = np.pad(img.astype(np.uint8), 1); changed = True
    while changed:
        changed = False
        for step in (0, 1):
            Pp = np.pad(img, 1)
            p2, p3, p4, p5 = Pp[:-2, 1:-1], Pp[:-2, 2:], Pp[1:-1, 2:], Pp[2:, 2:]; p6, p7, p8, p9 = Pp[2:, 1:-1], Pp[2:, :-2], Pp[1:-1, :-2], Pp[:-2, :-2]
            nb = [p2, p3, p4, p5, p6, p7, p8, p9]; Bc = sum(x.astype(np.int16) for x in nb)
            A = sum(((nb[i] == 0) & (nb[(i + 1) % 8] == 1)).astype(np.int16) for i in range(8))
            c = ((p2 * p4 * p6) == 0) & ((p4 * p6 * p8) == 0) if step == 0 else ((p2 * p4 * p8) == 0) & ((p2 * p6 * p8) == 0)
            rm = (img == 1) & (Bc >= 2) & (Bc <= 6) & (A == 1) & c
            if rm.any(): img[rm] = 0; changed = True
    return img[1:-1, 1:-1]


MAX_WIDTH = 3.0


def detect(P):
    thr = np.percentile(P['ridge'][P['inner']], RIDGE_PCT)
    mask = (P['ridge'] > thr) & P['inner']
    lab, n = ndi.label(ndi.binary_dilation(mask, iterations=2), structure=np.ones((3, 3)))
    out = []
    for k in range(1, n + 1):
        ii, jj = np.nonzero(mask & (lab == k))
        if len(ii) < 12: continue
        pts = np.c_[ii, jj] * G
        box = np.zeros((ii.max() - ii.min() + 1, jj.max() - jj.min() + 1), np.uint8); box[ii - ii.min(), jj - jj.min()] = 1
        length = float(thin(box).sum() * G); area = len(ii) * G * G                       # length along the skeleton, mean width = area / length
        if length < MIN_LEN or area / length > MAX_WIDTH: continue
        out.append(dict(ii=ii, jj=jj, centre=(float(pts[:, 0].mean()), float(pts[:, 1].mean())), length=length, width=area / length, area=area, vis=float(P['ridge'][ii, jj].mean())))
    return sorted(out, key=lambda c: -c['length'])


def visibility(P, ii, jj, d):
    """mean ridge strength under the outline (grid pixels ii, jj of the source) moved by d (um) in recording P"""
    i2 = np.round(ii + d[0] / G).astype(int); j2 = np.round(jj + d[1] / G).astype(int)
    ok = (i2 >= 0) & (j2 >= 0) & (i2 < P['ridge'].shape[0]) & (j2 < P['ridge'].shape[1])
    return float(P['ridge'][i2[ok], j2[ok]].mean()) if ok.sum() > 0.8 * len(ii) else np.nan


def follow(Ps, Pt, c):
    """match of candidate c (recording Ps) in recording Pt -> dict or None (outside the field)"""
    keep = SA.PATCH_UM; res = None
    try:
        for pu in (20.0, 14.0):
            SA.PATCH_UM = pu; m = SA.local_match(Ps, Pt, c['centre'], search_um=40.0)
            if m is not None: res = dict(m, patch=pu); break
    finally: SA.PATCH_UM = keep
    if res is None: return None
    rg = sim.get((Ps['name'], Pt['name']), np.nan); gl = -SA.global_shift(Ps['name'], Pt['name'])
    res.update(global_r=rg, diff_um=float(np.hypot(*(res['d'] - gl))), vis=visibility(Pt, c['ii'], c['jj'], res['d']))
    res['vis_ratio'] = res['vis'] / c['vis'] if np.isfinite(res['vis']) else np.nan
    local_ok = res['ok'] and np.isfinite(res['vis_ratio']) and res['vis_ratio'] >= VIS_RATIO
    if not local_ok: res['status'] = 'no'
    elif np.isfinite(rg) and rg >= GLOBAL_R_MIN: res['status'] = 'ok' if res['diff_um'] <= MAX_DIFF else 'no'
    else: res['status'] = 'unverified'
    return res


# ------------------------------------------------------------------------------------------------ main
def one_per_day(names, tab):
    best = {}
    for n in names:
        d = n[11:17]; mins = float(tab[n]['minutes'] or 0)
        if d not in best or mins > float(tab[best[d]]['minutes'] or 0): best[d] = n
    return [best[d] for d in sorted(best)]


def run():
    open(os.path.join(OUT, 'results.txt'), 'w').write('')
    tab = SS.sessions_table()
    names = sorted(k for k in tab if k.startswith('AnimalRB24_') and tab[k]['has_suite2p'] == 'yes' and tab[k]['n_planes'] == '1')
    t0 = time.time(); P = {}
    for n in names:
        p = prep(n)
        if p is None: log('%s: no max projection in ops.npy, left out' % n); continue
        P[n] = p
    names = [n for n in names if n in P]; log('%d recordings with a max projection (%.0f s)' % (len(names), time.time() - t0))
    sources = one_per_day(names, tab)
    cands = []
    for s in sources:
        cs = detect(P[s]); log('%s (%s, %.0f min): %d candidate fibres, lengths %s um' % (SS.label(s), tab[s]['task_type'], float(tab[s]['minutes'] or 0), len(cs), ' '.join('%.0f' % c['length'] for c in cs[:12])))
        for k, c in enumerate(cs): c.update(src=s, k=k, res={}); cands.append(c)
    log('%d candidates in total, matching against %d recordings ...' % (len(cands), len(names)))
    for i, c in enumerate(cands):
        for t in names:
            if t != c['src']: c['res'][t] = follow(P[c['src']], P[t], c)
        if i % 10 == 0: log('  matched %d / %d candidates (%.0f s)' % (i + 1, len(cands), time.time() - t0))
    pickle.dump(dict(cands=[{k: v for k, v in c.items()} for c in cands], names=names), open(CACHE, 'wb'))
    return P, cands, names, tab


def cluster(cands):
    par = list(range(len(cands)))
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, ca in enumerate(cands):
        for b, cb in enumerate(cands):
            if a == b or ca['src'] == cb['src']: continue
            m = ca['res'].get(cb['src'])
            if m is not None and m['status'] == 'ok' and np.hypot(*(np.array(ca['centre']) + m['d'] - np.array(cb['centre']))) < 6.0: par[find(a)] = find(b)
    groups = {}
    for i in range(len(cands)): groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def direct(c):
    """recordings where this candidate itself (not a chain of candidates) is accepted, plus its own recording: {recording: (r, (c, match or None))}"""
    per = {c['src']: (1.0, (c, None))}
    for t, m in c['res'].items():
        if m is not None and m['status'] == 'ok': per[t] = (m['r'], (c, m))
    return per


def summarise(P, cands, names, tab):
    rows = []
    for g in cluster(cands):
        best = None
        for i in g:
            c = cands[i]; per = direct(c); days = sorted(set(n[11:17] for n in per))
            key = (len(days), c['length'])
            if best is None or key > best[0]: best = (key, c, per, days)
        _, rep, per, days = best
        unver = sorted(set(t[11:17] for t, m in rep['res'].items() if m is not None and m['status'] == 'unverified') - set(days))
        rows.append(dict(rep=rep, per=per, days=days, unverified_days=unver, length=rep['length'], n_merged=len(g)))
    rows.sort(key=lambda r: (-len(r['days']), -r['length']))
    return rows


def report(rows, tab, names):
    with open(os.path.join(OUT, 'fibres.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['rank', 'source', 'length_um', 'n_days', 'days', 'unverified_extra_days', 'recordings'])
        for k, r in enumerate(rows):
            w.writerow([k + 1, SS.label(r['rep']['src']), '%.0f' % r['length'], len(r['days']), ' '.join(r['days']), ' '.join(r['unverified_days']), '; '.join('%s %s' % (SS.label(n), tab[n]['task_type'][:6]) for n in sorted(r['per']))])
    with open(os.path.join(OUT, 'fibres_detail.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['rank', 'source', 'fibre_len_um', 'recording', 'task', 'r', 'second_peak', 'vis_ratio', 'diff_to_whole_field_um', 'global_r', 'status'])
        for k, r in enumerate(rows):
            c = r['rep']
            for t in names:
                m = c['res'].get(t)
                if t == c['src']: w.writerow([k + 1, SS.label(c['src']), '%.0f' % c['length'], SS.label(t), tab[t]['task_type'], 1, '', 1, 0, '', 'source'])
                elif m is not None: w.writerow([k + 1, SS.label(c['src']), '%.0f' % c['length'], SS.label(t), tab[t]['task_type'], '%.2f' % m['r'], '%.2f' % m['r2'], '%.2f' % m['vis_ratio'] if np.isfinite(m['vis_ratio']) else '', '%.1f' % m['diff_um'], '%.2f' % m['global_r'] if np.isfinite(m['global_r']) else '', m['status']])
    log('\nfibres ranked by the number of days with an accepted DIRECT match (>= 3 days only; thin structures only: skeleton length >= %.0f um, mean width <= %.0f um):' % (MIN_LEN, MAX_WIDTH))
    log('rank  src recording  len  days  which days (task of the best recording)')
    for k, r in enumerate(rows):
        if len(r['days']) < 3: continue
        best = {}
        for n, (rr, _) in r['per'].items():
            d = n[11:17]
            if d not in best or rr > r['per'][best[d]][0]: best[d] = n
        log('%3d   %-12s %4.0f  %3d   %s' % (k + 1, SS.label(r['rep']['src']), r['length'], len(r['days']), '  '.join('%s-%s %s' % (d[2:4], d[4:6], tab[best[d]]['task_type'][:6]) for d in r['days'])))


def sheet(P, rows, tab, top=8, ncol=11, half=15.0):
    sel = [r for r in rows if len(r['days']) >= 3][:top]
    if not sel: log('no fibre on >= 3 days'); return
    fig, axs = plt.subplots(len(sel), ncol, figsize=(2.45 * ncol, 2.65 * len(sel))); axs = np.atleast_2d(axs)
    for i, r in enumerate(sel):
        best = {}
        for n, (rr, _) in r['per'].items():
            d = n[11:17]
            if d not in best or rr > r['per'][best[d]][0]: best[d] = n
        show = [best[d] for d in sorted(best)]
        for j in range(ncol):
            ax = axs[i, j]; ax.set_xticks([]); ax.set_yticks([])
            if j >= len(show): ax.axis('off'); continue
            n = show[j]; c, m = r['per'][n][1]
            if m is None: centre = c['centre']; ttl = '%s  SOURCE\n%s' % (SS.label(n), tab[n]['task_type'][:12])
            else: centre = (c['centre'][0] + m['d'][0], c['centre'][1] + m['d'][1]); ttl = '%s  r %.2f vis %.1f\n%s' % (SS.label(n), m['r'], m['vis_ratio'], tab[n]['task_type'][:12])
            S = P[n]['S']; ys = centre[0] + np.linspace(-half, half, 200); xs = centre[1] + np.linspace(-half, half, 200)
            yy, xx = np.meshgrid(ys / S.py, xs / S.px, indexing='ij')
            img = np.nan_to_num(np.asarray(S.max_proj, float), nan=0.0)
            im = ndi.map_coordinates(img, [yy, xx], order=1, mode='nearest')
            ax.imshow(im, cmap='gray', vmin=np.percentile(im, 1), vmax=np.percentile(im, 99.7), extent=[-half, half, half, -half])
            ii, jj = c['ii'], c['jj']; mk = np.zeros(P[c['src']]['m'].shape, float); mk[ii, jj] = 1.0
            # the outline of the member, moved to this recording: draw its pixels relative to the member's own centre
            ci, cj = c['centre'][0] / G, c['centre'][1] / G
            oy = (ii - ci) * G; ox = (jj - cj) * G
            ax.scatter(ox, oy, s=0.6, c='#ffd400', alpha=0.55, linewidths=0)
            ax.set_title(ttl, fontsize=6.5)
        axs[i, 0].set_ylabel('#%d  %.0f um\n%d days' % (i + 1, r['length'], len(r['days'])), fontsize=8)
    fig.suptitle('Fibres chosen from the max projection (Img_max) and followed across all RB24 recordings: the ones visible on the most days (one recording per day, best DIRECT match; yellow dots = the fibre outline from the max-projection ridge)', fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(os.path.join(OUT, 'pick_sheet.png'), dpi=75); plt.close(fig)


def crop_fibre(rows, rank, rec_names, half=22.0, n=300, tag=''):
    """large crops of one ranked fibre in chosen recordings: max projection without and with the fibre outline (from the ridge mask of the source recording, moved by the local shift),
    and the mean image, each on its own contrast.  Pixels outside the imaged field are black."""
    r = rows[rank - 1]; c = r['rep']; tab = SS.sessions_table()
    box = np.zeros((c['ii'].max() - c['ii'].min() + 1, c['jj'].max() - c['jj'].min() + 1), np.uint8); box[c['ii'] - c['ii'].min(), c['jj'] - c['jj'].min()] = 1
    sk = np.argwhere(thin(box) > 0)                                                                        # centre line of the ridge mask
    sy = (sk[:, 0] + c['ii'].min() - c['centre'][0] / G) * G; sx = (sk[:, 1] + c['jj'].min() - c['centre'][1] / G) * G        # relative to the fibre centre (um)
    cm = plt.get_cmap('gray').copy(); cm.set_bad('black')
    fig, axs = plt.subplots(3, len(rec_names), figsize=(3.7 * len(rec_names), 11.6)); axs = np.atleast_2d(axs).reshape(3, -1)
    ext = [-half, half, half, -half]
    for j, nme in enumerate(rec_names):
        S = C.Sess(nme, SA.INV, rois=False)
        if nme == c['src']: d = np.zeros(2); ttl = 'SOURCE'
        else:
            m = c['res'].get(nme)
            if m is not None and m['status'] in ('ok', 'unverified'): d = m['d']; ttl = 'r %.2f, visible %.2f, %.1f um off' % (m['r'], m['vis_ratio'], m['diff_um'])
            else:       # no accepted local match: place the crop with the whole-field shift and say so
                d = -SA.global_shift(c['src'], nme); ttl = 'NOT MATCHED locally%s: whole-field shift' % ('' if m is None else ' (r %.2f)' % m['r'])
        centre = (c['centre'][0] + d[0], c['centre'][1] + d[1])
        ys = centre[0] + np.linspace(-half, half, n); xs = centre[1] + np.linspace(-half, half, n); yy, xx = np.meshgrid(ys / S.py, xs / S.px, indexing='ij')
        valid = ndi.map_coordinates(S.valid.astype(float), [yy, xx], order=0, mode='constant', cval=0.0) > 0.5
        for i, (img, what) in enumerate(((np.nan_to_num(np.asarray(S.max_proj, float), nan=0.0), 'max projection'), (np.nan_to_num(np.asarray(S.max_proj, float), nan=0.0), 'max projection + outline'), (np.asarray(S.mean, float), 'mean image + outline'))):
            im = ndi.map_coordinates(img, [yy, xx], order=1, mode='constant', cval=0.0); im = np.where(valid, im, np.nan)
            ax = axs[i, j]; ax.set_xticks([]); ax.set_yticks([])
            ax.imshow(im, cmap=cm, vmin=np.nanpercentile(im, 1), vmax=np.nanpercentile(im, 99.7), extent=ext)
            if i > 0: ax.scatter(sx, sy, s=5, c='#ffd400', linewidths=0)
            if i == 0: ax.set_title('%s  (%s)\n%s' % (SS.label(nme), tab[nme]['task_type'], ttl), fontsize=9)
            if j == 0: ax.set_ylabel(what, fontsize=9)
            if i == 2 and j == 0: ax.plot([half - 15, half - 5], [half - 2, half - 2], color='w', lw=2); ax.text(half - 10, half - 3, '10 um', color='w', ha='center', va='bottom', fontsize=8)
    fig.suptitle('Fibre rank %d (%.0f um, from the max projection of %s): %.0f um crops, each on its own contrast, black = outside the imaged field' % (rank, c['length'], SS.label(c['src']), 2 * half), fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); path = os.path.join(OUT, 'crop_rank%d%s.png' % (rank, tag)); fig.savefig(path, dpi=85); plt.close(fig)
    return path


def main():
    if '--cached' in sys.argv and os.path.isfile(CACHE):
        z = pickle.load(open(CACHE, 'rb')); cands, names = z['cands'], z['names']; tab = SS.sessions_table()
        P = {n: prep(n) for n in names}; open(os.path.join(OUT, 'results.txt'), 'w').write('')
    else: P, cands, names, tab = run()
    rows = summarise(P, cands, names, tab)
    if '--crop' in sys.argv:
        rank = int(sys.argv[sys.argv.index('--crop') + 1]); recs = sys.argv[sys.argv.index('--recs') + 1].split(',')
        print(crop_fibre(rows, rank, [A24 + r for r in recs], tag=sys.argv[sys.argv.index('--tag') + 1] if '--tag' in sys.argv else '')); return
    report(rows, tab, names); sheet(P, rows, tab)


if __name__ == '__main__':
    main()
