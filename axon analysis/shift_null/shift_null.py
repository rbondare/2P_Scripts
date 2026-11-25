"""Axon - behaviour correlation against a circular time-shift chance level, signal-like vs rejected ROIs, every usable recording.

usage:  python shift_null.py [--force]      -> plots/shift_null/cache/<session>.pkl, shift_null_per_recording.csv
        python fig_shift_null.py            -> plots/shift_null/shift_null.png / .pdf

Recordings : the usable list of plots/recording_pages/INDEX.md.
Traces     : BestDFF recipe on the 5 Hz grid (xs_common), traces AND behaviour band-passed 1..30 s.
Behaviour  : face motion, whisking index (log), pupil area, ball speed (only where xs_common calls the ball usable).  r at one FIXED lag: 0 s, pupil +1.2 s
             (pupil follows the axons), so there is no search over lags that the chance level would have to repeat.
Chance     : N_SHIFT circular shifts of the behaviour against the axons, shift >= MIN_SHIFT_S either way, on the valid samples (camera pauses removed first).
             Shifting both would be the same thing: only the relative offset enters r.
ROI groups : sig  = accepted ROIs that pass the V3 activity criterion          noise = other accepted ROIs (CSV only)
             rej  = suite2p ROIs with iscell == 0, WITHOUT the pieces of merged ROIs (stat 'inmerge' > 0) and without ROIs of median Fc <= 5 counts
             near = rej with a gap <= NEAR_UM to the closest accepted footprint        far = rej with a gap >= FAR_UM
Check      : axons of one recording against behaviour of N_DONOR OTHER recordings (same pipeline, same shift test): should pass p < ALPHA in about ALPHA of the ROIs.
"""
import os, sys, csv, re, time, zlib, pickle
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AX = os.path.dirname(HERE)
for _p in ('rb24_recordings', 'recording_figures'):
    sys.path.insert(0, os.path.join(AX, _p))
import rb24_common as rc                    # xs search order (newest exports first), crop of partial sessions
from rb24_common import xc
from rec_outlines import um_per_px
from scipy.ndimage import distance_transform_edt

OUT = os.path.join(AX, 'plots', 'shift_null')
CACHE = os.path.join(OUT, 'cache')
INDEX = os.path.join(AX, 'plots', 'recording_pages', 'INDEX.md')
DT = xc.DT
N_SHIFT, MIN_SHIFT_S, ALPHA = 1000, 120.0, 0.01
BEHS = ('face', 'whisk', 'pupil', 'loco')
LAG_S = dict(face=0.0, whisk=0.0, pupil=1.2, loco=0.0)          # behaviour taken at t + lag against the axons at t
NEAR_UM, FAR_UM = 2.0, 10.0
MIN_ROI = dict(sig=3, noise=3, rej=10, near=10, far=10)
N_DONOR = 10
BEHAVIOUR_CAVEATS = ('low_range', 'tracking', 'tracking_pupil', 'prior_flag')      # flags that make the behaviour read-out of a recording doubtful
BINS = np.linspace(-1, 1, 81)
SEP = int(round(MIN_SHIFT_S / DT))
MIN_N = 3 * SEP                                                  # at least 6 min of valid samples


def recordings():
    """usable recordings with their group, codec and flags (table of plots/recording_pages/INDEX.md)"""
    out = []
    for line in open(INDEX, encoding='utf-8').read().split('## No page')[0].splitlines():
        m = re.match(r'\| \[(RB\d+_\d+_\d+)\]\([^)]*\) \| ([^|]*) \| ([^|]*) \| ([^|]*) \|', line)
        if m:
            flags = [f.strip().split(':', 1)[1] for f in m.group(4).split(',') if ':' in f]
            out.append(dict(name='Animal' + m.group(1), group=m.group(2).strip(), codec=m.group(3).strip(), flags=flags,
                            caveat=any(f in BEHAVIOUR_CAVEATS for f in flags)))
    return out


def lagged(x, lag_s):
    k = int(round(lag_s / DT)); y = np.full(len(x), np.nan)
    if k >= 0: y[:len(x) - k] = x[k:]
    else: y[-k:] = x[:k]
    return y


def behaviour(S):
    """band-passed behaviour of one recording at its fixed lag, NaN wherever the raw channel has no sample"""
    out = {}
    for b in BEHS:
        if b not in S.beh: continue
        raw = np.asarray(S.beh[b], float); f = xc.bandpass(raw); f[~np.isfinite(raw)] = np.nan
        out[b] = lagged(f, LAG_S[b]).astype(np.float32)
    return out


def rejected(name, S):
    """dF/F (same recipe as the accepted ROIs) of every rejected suite2p ROI that is not a piece of a merged ROI, and its gap (um) to the closest accepted footprint"""
    p = os.path.join(xc.DATA_DIR, name, 'suite2p', 'plane0')
    ic = np.load(os.path.join(p, 'iscell.npy'))[:, 0] > 0
    stat = np.load(os.path.join(p, 'stat.npy'), allow_pickle=True)
    ops = np.load(os.path.join(p, 'ops.npy'), allow_pickle=True).item()
    F = np.load(os.path.join(p, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(p, 'Fneu.npy'), mmap_mode='r')
    a = int(S.X['_crop'][0]) if '_crop' in S.X else 0
    if F.shape[1] < a + len(S.tca) or (F.shape[1] != len(S.tca) and '_crop' not in S.X):
        raise ValueError('suite2p F has %d frames, session %d' % (F.shape[1], len(S.tca)))
    all_rej = np.where(~ic)[0]
    rid = np.array([i for i in all_rej if int(stat[i].get('inmerge', 0) or 0) <= 0], int)
    info = dict(n_merge_pieces=int(len(all_rej) - len(rid)), n_dim=0)
    if len(rid) == 0:
        return np.zeros((0, S.nb), np.float32), np.zeros(0), info
    sl = slice(a, a + len(S.tca))
    Fg = xc.bin_rows(S.tca, np.asarray(F[rid][:, sl]), S.edges); Fng = xc.bin_rows(S.tca, np.asarray(Fn[rid][:, sl]), S.edges)
    dff, Fc, _ = xc.best_dff_grid(Fg, Fng)
    keep = np.nanmedian(Fc, 1) > 5
    info['n_dim'] = int((~keep).sum())
    mask = np.zeros((ops['Ly'], ops['Lx']), bool)
    for i in np.where(ic)[0]: mask[stat[i]['ypix'], stat[i]['xpix']] = True
    uy, ux = um_per_px(name)
    if np.isfinite(uy) and np.isfinite(ux):
        D = distance_transform_edt(~mask, sampling=(uy, ux)); gap = np.array([D[stat[i]['ypix'], stat[i]['xpix']].min() for i in rid])
    else:
        gap = np.full(len(rid), np.nan)
    return dff[keep], gap[keep], info


def zrows(M):
    M = M - M.mean(-1, keepdims=True); sd = M.std(-1, keepdims=True)
    return M / np.where(sd > 0, sd, np.inf)


def shift_corr(X, y, shifts):
    """X (rows x n) and y (n) z-scored -> r with y, and r with np.roll(y, s) for every s in shifts (rows x shifts), by circular cross-correlation"""
    n = len(y); fy = np.conj(np.fft.rfft(y))
    r = np.empty(len(X)); null = np.empty((len(X), len(shifts)), np.float32)
    for i in range(0, len(X), 64):
        c = np.fft.irfft(np.fft.rfft(X[i:i + 64], axis=1) * fy, n, axis=1) / n
        r[i:i + 64] = c[:, 0]; null[i:i + 64] = c[:, shifts]
    return r, null


def p_values(r, null):
    return (1 + (np.abs(null) >= np.abs(r)[:, None] - 1e-9).sum(1)) / (null.shape[1] + 1)


def group_stats(r, null, p, idx, min_n):
    if len(idx) < min_n: return None
    med = float(np.median(r[idx])); nm = np.median(null[idx], axis=0)
    return dict(n=int(len(idx)), med=med, null_lo=float(np.percentile(nm, 2.5)), null_hi=float(np.percentile(nm, 97.5)),
                p_med=float((1 + (np.abs(nm) >= abs(med)).sum()) / (len(nm) + 1)),
                pos=float(np.mean((p[idx] < ALPHA) & (r[idx] > 0))), neg=float(np.mean((p[idx] < ALPHA) & (r[idx] < 0))))


def analyse(rec, donors, force=False):
    name = rec['name']; outf = os.path.join(CACHE, name + '.pkl')
    if os.path.exists(outf) and not force: return name, 'cached'
    t0 = time.time()
    S = rc.Sess(name, with_rejected=False, verbose=False)
    beh = behaviour(S)
    D_rej, gap, info = rejected(name, S)
    D = np.concatenate([S.dff, D_rej], 0).astype(float)
    n_acc, n_all = len(S.dff), len(D)
    finite = np.isfinite(D).mean(1) > 0.99
    BP = np.full_like(D, np.nan); BP[finite] = xc.bandpass(D[finite])
    acc = np.arange(n_acc); rej = np.arange(n_acc, n_all)
    gap_all = np.r_[np.full(n_acc, np.nan), gap]
    G = dict(sig=acc[S.sig & finite[:n_acc]], noise=acc[S.noise & finite[:n_acc]], rej=rej[finite[rej]])
    G['near'] = G['rej'][gap_all[G['rej']] <= NEAR_UM]
    G['far'] = G['rej'][gap_all[G['rej']] >= FAR_UM]
    R = dict(rec=rec, n_acc=n_acc, n_rej=len(G['rej']), info=info, gap=gap_all, groups=G, beh={})
    rows_ok = np.where(finite)[0]
    pos_of = np.full(n_all, -1); pos_of[rows_ok] = np.arange(len(rows_ok))          # ROI index -> row in the finite-only matrices
    Gm = {k: pos_of[v] for k, v in G.items()}
    for b in BEHS:
        rng = np.random.default_rng(zlib.crc32((name + b).encode()))
        if b not in beh:
            R['beh'][b] = dict(skip='no usable ball' if b == 'loco' else 'not available'); continue
        ok = np.isfinite(beh[b]) & np.isfinite(BP[rows_ok]).all(0)
        n = int(ok.sum())
        if n < MIN_N:
            R['beh'][b] = dict(skip='only %.1f min of valid samples' % (n * DT / 60)); continue
        M = BP[rows_ok][:, ok]; X = zrows(M); y = zrows(beh[b][ok].astype(float))
        shifts = rng.integers(SEP, n - SEP + 1, N_SHIFT)
        r, null = shift_corr(X, y, shifts)
        j = int(rng.integers(N_SHIFT))                                              # self-check of the FFT shortcut against a plain np.roll
        assert np.allclose(null[:3, j], X[:3] @ np.roll(y, shifts[j]) / n, atol=1e-5) and np.allclose(r[:3], X[:3] @ y / n, atol=1e-8)
        p = p_values(r, null)
        d = dict(n_valid_min=n * DT / 60, r=np.full(n_all, np.nan, np.float32), p=np.full(n_all, np.nan, np.float32), stats={}, pop={}, hist={})
        d['r'][rows_ok] = r; d['p'][rows_ok] = p
        for g, idx in Gm.items():
            d['stats'][g] = group_stats(r, null, p, idx, MIN_ROI[g])
            if len(idx) >= MIN_ROI[g]:
                d['hist'][g] = np.histogram(r[idx], BINS)[0]; d['hist']['null_' + g] = np.histogram(null[idx].ravel(), BINS)[0]
                q = zrows(M[idx].mean(0, keepdims=True)); rq, nq = shift_corr(q, y, shifts)      # mean trace of the group
                d['pop'][g] = dict(r=float(rq[0]), p=float(p_values(rq, nq)[0]), null95=float(np.percentile(np.abs(nq), 95)))
        # signal-like vs equally many randomly drawn rejected ROIs (label draw): how often does a random rejected set reach the signal-like median?
        s, q = Gm['sig'], Gm['rej']
        if len(s) >= MIN_ROI['sig'] and len(q) >= len(s):
            sub = np.array([np.median(r[rng.choice(q, len(s), replace=False)]) for _ in range(N_SHIFT)])
            d['label'] = dict(p=float((1 + (sub >= np.median(r[s])).sum()) / (N_SHIFT + 1)), lo=float(np.percentile(sub, 2.5)), hi=float(np.percentile(sub, 97.5)))
        # check of the chance level: behaviour from OTHER recordings
        pool = [k for k, v in donors.items() if k != name and b in v and len(v[b]) >= MIN_N]
        acc_fp = {g: [] for g in Gm}
        for k in rng.choice(sorted(pool), min(N_DONOR, len(pool)), replace=False):
            yd = donors[k][b]; m = min(n, len(yd))
            Xm = zrows(M[:, :m]); ym = zrows(yd[:m].astype(float))
            rd, nd = shift_corr(Xm, ym, rng.integers(SEP, m - SEP + 1, N_SHIFT))
            pd_ = p_values(rd, nd)
            for g, idx in Gm.items():
                if len(idx) >= MIN_ROI[g]: acc_fp[g].append((np.mean((pd_[idx] < ALPHA) & (rd[idx] > 0)), np.mean((pd_[idx] < ALPHA) & (rd[idx] < 0))))
        d['donor'] = {g: (float(np.mean([a[0] for a in v])), float(np.mean([a[1] for a in v]))) for g, v in acc_fp.items() if v}
        R['beh'][b] = d
    pickle.dump(R, open(outf, 'wb'))
    return name, '%d accepted (%d signal-like), %d rejected (%d merge pieces and %d dim ones left out), %.0f s' % (n_acc, len(G['sig']), len(G['rej']), info['n_merge_pieces'], info['n_dim'], time.time() - t0)


def donor_traces(names):
    """valid (compacted) band-passed behaviour of every recording, for the other-recording check"""
    f = os.path.join(CACHE, 'donor_behaviour.pkl')
    if os.path.exists(f): return pickle.load(open(f, 'rb'))
    out = {}
    for n in names:
        B = behaviour(rc.Sess(n, with_rejected=False, verbose=False))
        out[n] = {b: v[np.isfinite(v)] for b, v in B.items()}
        print('  behaviour', n, ' '.join(out[n]), flush=True)
    pickle.dump(out, open(f, 'wb'))
    return out


def stale_exports(names):
    bad = []
    for n in names:
        xs = next((os.path.join(d, n + '_xs.mat') for d in rc.XS_DIRS if os.path.exists(os.path.join(d, n + '_xs.mat'))), None)
        agg = r'Z:\Group Members\Rima\Aggregated\%s_preprocessed.mat' % n
        if xs is None or (os.path.exists(agg) and os.path.getmtime(xs) < os.path.getmtime(agg)): bad.append(n)
    return bad


def write_csv(recs):
    cols = ['recording', 'group', 'codec', 'behaviour_caveat', 'flags', 'behaviour', 'skip', 'valid_min', 'merge_pieces_removed', 'label_p']
    gcols = ['n', 'med_r', 'chance_lo', 'chance_hi', 'p_median', 'frac_pos', 'frac_neg', 'mean_trace_r', 'mean_trace_p', 'mean_trace_chance95', 'other_rec_pos', 'other_rec_neg']
    cols += ['%s_%s' % (g, c) for g in ('sig', 'noise', 'rej', 'near', 'far') for c in gcols]
    with open(os.path.join(OUT, 'shift_null_per_recording.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
        for rec in recs:
            R = pickle.load(open(os.path.join(CACHE, rec['name'] + '.pkl'), 'rb'))
            for b in BEHS:
                d = R['beh'][b]
                row = dict(recording=rec['name'], group=rec['group'], codec=rec['codec'], behaviour_caveat=int(rec['caveat']), flags=';'.join(rec['flags']), behaviour=b,
                           skip=d.get('skip', ''), merge_pieces_removed=R['info']['n_merge_pieces'])
                if 'skip' not in d:
                    row['valid_min'] = round(d['n_valid_min'], 1); row['label_p'] = round(d['label']['p'], 4) if 'label' in d else ''
                    for g in ('sig', 'noise', 'rej', 'near', 'far'):
                        s = d['stats'].get(g)
                        if s is None: continue
                        vals = [s['n'], s['med'], s['null_lo'], s['null_hi'], s['p_med'], s['pos'], s['neg'], d['pop'][g]['r'], d['pop'][g]['p'], d['pop'][g]['null95']]
                        vals += list(d['donor'].get(g, ('', '')))
                        for c, v in zip(gcols, vals): row['%s_%s' % (g, c)] = round(v, 4) if isinstance(v, float) else v
                w.writerow(row)


if __name__ == '__main__':
    import concurrent.futures as cf
    os.makedirs(CACHE, exist_ok=True)
    force = '--force' in sys.argv
    recs = recordings(); names = [r['name'] for r in recs]
    print('%d usable recordings' % len(recs))
    bad = stale_exports(names)
    if bad: sys.exit('xs export missing or older than the aggregated file, re-export first: %s' % ', '.join(bad))
    if force and os.path.exists(os.path.join(CACHE, 'donor_behaviour.pkl')): os.remove(os.path.join(CACHE, 'donor_behaviour.pkl'))
    donors = donor_traces(names)
    failed = []
    with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
        fut = {ex.submit(analyse, r, donors, force): r['name'] for r in recs}
        for f in cf.as_completed(fut):
            try: print('%s: %s' % f.result(), flush=True)
            except Exception as e: failed.append(fut[f]); print('%s FAILED %s: %s' % (fut[f], type(e).__name__, e), flush=True)
    if failed: sys.exit('failed: %s' % ', '.join(failed))
    write_csv(recs)
    print('SHIFT_NULL_DONE')
