"""Stage 1b: image brightness and axon brightness of the recordings of each set, in photons  (axon analysis/same_field_days)

    miniforge3\\envs\\suite2p_venv\\python.exe -B brightness.py [set ...]       (needs match.py to have run for the set)

Currency: photons per pixel = (counts - dark level) / detector gain x (pixels per line / 512); gain and dark level of every recording come from
signal_qc.csv (mean-variance of raw frames).  The detector gain is not logged and differs between days, so raw counts must not be compared.
IMAGE  every number is measured on the SAME physical pixels (the part of the field all recordings of the set cover, 2 um in from the border), the
       images of the other recordings resampled into the reference frame found by match.py.
  field        mean photons per pixel of that region, bright blob left out (RB24)
  background   the same without pixels within 1.5 um of any accepted ROI of any recording of the set
  blob         peak of the bright blob (a non-axon object seen in every RB24 recording, an independent brightness check)
  vessel / fine-detail contrast   SD of the vessel-scale (DoG 3 / 15 um) and axon-scale (DoG 0.8 / 6 um) structure / field brightness.  Each 5-min window gives two
       independent mean images (even and odd sampled frames); the covariance of their structure images is the structure variance with the photon noise removed
  image similarity   median over tiles of the correlation of the axon-scale structure with the reference after the best local shift (match.tile_residual)
  Windows: 100 registered frames per 5-min window, read from data.bin by seeking (no full pass); they give the spread within one recording.
AXONS  per shared ROI and recording, from that recording's own suite2p F / Fneu (current accepted ROIs):
  photons (ROI), surround photons, contrast = (F - Fneu) / (Fneu - dark), baseline F0 above dark after neuropil subtraction (0.5 Fneu), frame noise of F - 0.5 Fneu.
  same place: reference ROIs measured on the mean image at the same footprint in every recording (also where suite2p has no accepted ROI there).
Output  axon analysis/plots/same_field_days/<set>/  1_image.png  2_axon_brightness.png  scorecard_stage1.png  image_measures.csv  axon_brightness.csv
"""
import os, sys, csv, math, pickle, argparse
import numpy as np
from scipy import ndimage as ndi
import sets as SS
import match as mt
import brightness_qc as bq

WIN_S, N_SAMPLE, FG = 300.0, 100, mt.FG
BG_MARGIN_UM, BLOB_UM = 1.5, 12.0


# ------------------------------------------------------------------------------------------------ frames from data.bin
def sample_windows(name):
    """per 5-min window of data.bin: mean of the even and of the odd sampled frames (N_SAMPLE evenly spaced frames per window), counts; cached"""
    ops = np.load(os.path.join(SS.bq.s2p_dir(name), 'ops.npy'), allow_pickle=True).item()
    Ly, Lx = int(ops['Ly']), int(ops['Lx']); p = os.path.join(SS.bq.s2p_dir(name), 'data.bin')
    n = os.path.getsize(p) // (Ly * Lx * 2); fs = SS.info(name)['fs']; wf = int(round(WIN_S * fs)); nwin = max(1, n // wf)
    cp = os.path.join(SS.CACHE, name + '_windows.npz')
    if os.path.isfile(cp):
        z = np.load(cp)
        if int(z['n']) == n and int(z['nwin']) == nwin: return dict(E=z['E'].astype(np.float32), O=z['O'].astype(np.float32), wf=wf, n=n, fs=fs)
    E = np.zeros((nwin, Ly, Lx), np.float16); O = np.zeros((nwin, Ly, Lx), np.float16)
    with open(p, 'rb') as f:
        for w in range(nwin):
            a, b = w * wf, (n if w == nwin - 1 else (w + 1) * wf)
            idx = np.linspace(a, b - 1, N_SAMPLE).astype(int); acc = [np.zeros((Ly, Lx), np.float64), np.zeros((Ly, Lx), np.float64)]
            for k, i in enumerate(idx):
                f.seek(int(i) * Ly * Lx * 2); acc[k % 2] += np.fromfile(f, np.int16, count=Ly * Lx).reshape(Ly, Lx)
            E[w] = acc[0] / len(idx[0::2]); O[w] = acc[1] / len(idx[1::2])
            if w % 5 == 0: print('   frames %s window %d / %d' % (SS.label(name), w + 1, nwin), flush=True)
    np.savez(cp, E=E, O=O, n=n, nwin=nwin)
    return dict(E=E.astype(np.float32), O=O.astype(np.float32), wf=wf, n=n, fs=fs)


def photons(x, info): return (np.asarray(x, float) - info['dark'] * info['summed']) / (info['gain'] * info['summed']) * info['dwell']


# ------------------------------------------------------------------------------------------------ image
def dog_um(a, s1, s2, fill):
    a = np.where(np.isfinite(a), a, fill)
    return ndi.gaussian_filter(a, s1 / FG, mode='nearest') - ndi.gaussian_filter(a, s2 / FG, mode='nearest')


def structure(E, O, region, s1, s2):
    """SD of the structure with the independent photon noise of E and O removed: sqrt(cov(DoG E, DoG O)) over the region"""
    fill = float(np.nanmedian(E[region]))
    de, do = dog_um(E, s1, s2, fill)[region], dog_um(O, s1, s2, fill)[region]
    return math.sqrt(max(float(np.mean((de - de.mean()) * (do - do.mean()))), 0.0))


def build_masks(R, recs, shape, both):
    """background pixels (common region, away from every accepted ROI of every recording and from the blob), field pixels (common region without the blob), blob pixels"""
    rois = np.zeros(shape, bool)
    for n in R['names']:
        M, t = R['transforms'][n]
        for i, ci, cj, m in mt.rasterise(recs[n].S, M, t, recs[n].acc):
            a, b = np.nonzero(m); ok = (ci[a] >= 0) & (ci[a] < shape[0]) & (cj[b] >= 0) & (cj[b] < shape[1]); rois[ci[a][ok], cj[b][ok]] = True
    yy, xx = np.mgrid[:shape[0], :shape[1]]
    blob = np.zeros(shape, bool); blob_near = np.zeros(shape, bool)
    if R['blob'] is not None:
        d = np.hypot(yy * FG - R['blob'][0], xx * FG - R['blob'][1]); blob = d < BLOB_UM / 1.0; blob_near = d < 2.5
    field = both & ~blob
    bg = field & ~ndi.binary_dilation(rois, iterations=int(round(BG_MARGIN_UM / FG)))
    return dict(field=field, bg=bg, blob=blob & both, rois=rois, blob_core=blob_near & both)


def image_measures(R, recs, verbose=True):
    shape, valid, both, box = mt.common_view(R, recs)
    masks = build_masks(R, recs, shape, both)
    out = {}
    ref = recs[R['ref']]
    A, mA = mt.feature_grid(ref)
    for nm in R['names']:
        r = recs[nm]; inf = r.info; M, t = R['transforms'][nm]
        W = sample_windows(nm)
        whole = mt.warp_grid(r.S.mean, r.S, M, t, shape, FG, order=1, cval=np.nan)
        wp = photons(whole, inf)
        win = []
        for w in range(len(W['E'])):
            E = photons(mt.warp_grid(W['E'][w], r.S, M, t, shape, FG, order=1, cval=np.nan), inf); O = photons(mt.warp_grid(W['O'][w], r.S, M, t, shape, FG, order=1, cval=np.nan), inf)
            mean = 0.5 * (E + O); fm = float(np.nanmean(mean[masks['field']]))
            win.append(dict(t_min=(w + 0.5) * WIN_S / 60.0, field=fm, background=float(np.nanmean(mean[masks['bg']])), blob=float(np.nanmax(ndi.gaussian_filter(np.where(np.isfinite(mean), mean, 0), 1.0 / FG * 1.5)[masks['blob']])) if masks['blob'].any() else float('nan'),
                            vessel=structure(E, O, masks['field'], 3.0, 15.0) / fm, fine=structure(E, O, masks['field'], 0.8, 6.0) / fm))
        if nm == R['ref']: tile_r = 1.0; resid = 0.0
        else:
            B, mB = mt.warp_feature(r, shape); res = mt.tile_residual(A, mA, B, mB)
            tile_r = float(np.median(res[:, 0])) if len(res) else float('nan'); resid = float(np.median(np.hypot(res[:, 1], res[:, 2]))) if len(res) else float('nan')
        d = dict(session=nm, label=inf['label'], whole=wp, field=float(np.nanmean(wp[masks['field']])), background=float(np.nanmean(wp[masks['bg']])), field_db=inf['img_photons_db'],
                 laser=inf['laser'], zoom=inf['zoom'], gain=inf['gain'], dark=inf['dark'], windows=win, tile_r=tile_r, residual_um=resid,
                 img_r=[q['r'] for q in R['stats'] if q['session'] == nm][0] if nm != R['ref'] else 1.0)
        for k in ('field', 'background', 'blob', 'vessel', 'fine'): d['win_' + k] = np.array([q[k] for q in win])
        d['vessel'] = float(np.median(d['win_vessel'])); d['fine'] = float(np.median(d['win_fine'])); d['blob'] = float(np.nanmedian(d['win_blob']))
        out[nm] = d
        if verbose: print('   %s: field %.3f  background %.3f  blob %.2f photons/pixel (database whole-image value %.3f)  vessel %.3f  fine %.3f  similarity %.2f' % (
            inf['label'], d['field'], d['background'], d['blob'], d['field_db'], d['vessel'], d['fine'], tile_r), flush=True)
    return dict(shape=shape, masks=masks, box=box, both=both, rec=out)


# ------------------------------------------------------------------------------------------------ axons
def axon_measures(R, recs, verbose=True):
    """per recording: arrays over the shared axons (rows of R['axons']) of photons, surround, contrast, baseline, noise; and per 5-min window"""
    out = {}
    for nm in R['names']:
        inf = recs[nm].info; d = SS.bq.s2p_dir(nm)
        F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(d, 'Fneu.npy'), mmap_mode='r')
        fs = inf['fs']; wf = int(round(WIN_S * fs)); nfr = F.shape[1]; nwin = max(1, nfr // wf)
        rows = [a[nm] for a in R['axons']]
        res = {k: np.full(len(rows), np.nan) for k in ('F', 'Fneu', 'contrast', 'F0', 'noise', 'noise_rel')}
        win = {k: np.full((len(rows), nwin), np.nan) for k in ('F', 'contrast', 'noise', 'F0', 'noise_rel')}
        for k, i in enumerate(rows):
            if i < 0: continue
            f, fn = np.asarray(F[i], float), np.asarray(Fn[i], float)
            dk = inf['dark'] * inf['summed']
            fc = (f - dk) - SS.bq.NEUROPIL * (fn - dk)
            res['F'][k] = photons(f.mean(), inf); res['Fneu'][k] = photons(fn.mean(), inf); res['contrast'][k] = (f.mean() - fn.mean()) / max(fn.mean() - dk, 1e-3)
            res['F0'][k] = photons(float(np.median(bq.running_pct(fc, fs, 60.0, 10))) + dk, inf); res['noise'][k] = bq.hf_noise(fc) / inf['gain'] * inf['dwell']
            res['noise_rel'][k] = bq.hf_noise(fc) / max(f.mean() - dk, 1e-3)
            for w in range(nwin):
                a, b = w * wf, (nfr if w == nwin - 1 else (w + 1) * wf)
                win['F'][k, w] = photons(f[a:b].mean(), inf); win['contrast'][k, w] = (f[a:b].mean() - fn[a:b].mean()) / max(fn[a:b].mean() - dk, 1e-3)
                win['noise'][k, w] = bq.hf_noise(fc[a:b]) / inf['gain'] * inf['dwell']
                win['F0'][k, w] = photons(float(np.percentile(fc[a:b], 10)) + dk, inf); win['noise_rel'][k, w] = bq.hf_noise(fc[a:b]) / max(f[a:b].mean() - dk, 1e-3)
        out[nm] = dict(res, win=win, nwin=nwin)
        if verbose: print('   %s: %d axons, photons/pixel median %.2f, surround %.2f, contrast %.2f, baseline %.2f, noise %.3f photons' % (
            inf['label'], int(np.isfinite(res['F']).sum()), np.nanmedian(res['F']), np.nanmedian(res['Fneu']), np.nanmedian(res['contrast']), np.nanmedian(res['F0']), np.nanmedian(res['noise'])), flush=True)
    return out


def same_place(R, recs, IM):
    """reference ROIs measured at the same footprint on the mean image of every recording: core photons and (core - ring) / ring contrast; status = accepted ROI there or not"""
    shape, ref = IM['shape'], recs[R['ref']]
    cells = mt.rasterise(ref.S, np.eye(2), np.zeros(2), ref.acc)
    shared = {a['ref_roi']: a for a in R['axons']}
    keep = []; allm = np.zeros(shape, bool)
    for i, ci, cj, m in cells:
        a, b = np.nonzero(m); ok = (ci[a] >= 0) & (ci[a] < shape[0]) & (cj[b] >= 0) & (cj[b] < shape[1])
        if ok.sum() == 0: continue
        Y, X = ci[a][ok], cj[b][ok]
        # in view of all recordings: the footprint must lie in the common region
        if not IM['both'][Y, X].all(): continue
        keep.append((i, Y, X)); allm[Y, X] = True
    excl = ndi.binary_dilation(allm, iterations=int(round(0.75 / FG)))
    ring_ok = IM['both'] & ~ndi.binary_dilation(allm, iterations=int(round(0.75 / FG)))
    res = {nm: dict(core=[], ring=[]) for nm in R['names']}; ids = []
    for i, Y, X in keep:
        z = np.zeros(shape, bool); z[Y, X] = True
        ring = ndi.binary_dilation(z, iterations=int(round(3.0 / FG))) & ~ndi.binary_dilation(z, iterations=int(round(1.0 / FG))) & ring_ok
        if ring.sum() < 50: continue
        ids.append(i)
        for nm in R['names']:
            w = IM['rec'][nm]['whole']; res[nm]['core'].append(float(np.nanmean(w[z]))); res[nm]['ring'].append(float(np.nanmean(w[ring])))
    status = {nm: np.array([(i in shared) if nm != R['ref'] else True for i in ids]) for nm in R['names']}
    # accepted in that recording at all (not necessarily a member of the shared set): from the match to the reference
    acc = {}
    for nm in R['names']:
        if nm == R['ref']: acc[nm] = np.ones(len(ids), bool); continue
        mp = {a: b for a, b, v in R['align'][nm]['matches']}; refidx = {m[0]: k for k, m in enumerate(R['ref_masks'])}
        acc[nm] = np.array([refidx.get(i, -1) in mp for i in ids])
    for nm in res:
        for k in ('core', 'ring'): res[nm][k] = np.array(res[nm][k])
    return dict(ids=np.array(ids), rec=res, accepted=acc, shared=np.array([i in shared for i in ids]))


# ------------------------------------------------------------------------------------------------ one set
def run_set(key, verbose=True, axons_only=False):
    R = mt.load_set(key); recs = {n: mt.Rec(n) for n in R['names']}
    for n in R['names']: recs[n].M, recs[n].t = R['transforms'][n]
    R['recs'] = recs
    print('== %s' % R['title'], flush=True)
    cp = os.path.join(SS.CACHE, key + '_stage1.pkl')
    if axons_only and os.path.isfile(cp): IM = pickle.load(open(cp, 'rb'))['IM']          # image part from the cache, axon part again
    else: IM = image_measures(R, recs, verbose)
    AX = axon_measures(R, recs, verbose); SP = same_place(R, recs, IM)
    pickle.dump(dict(IM=IM, AX=AX, SP=SP), open(cp, 'wb'))
    write_tables(R, IM, AX, SP)
    return R, IM, AX, SP


def write_tables(R, IM, AX, SP):
    out = os.path.join(SS.OUT, R['key'])
    with open(os.path.join(out, 'image_measures.csv'), 'w', newline='') as f:
        cols = ['label', 'laser', 'zoom', 'gain', 'dark', 'field', 'field_db', 'background', 'blob', 'vessel', 'fine', 'tile_r', 'residual_um', 'img_r']
        w = csv.writer(f); w.writerow(cols)
        for n in R['names']:
            d = IM['rec'][n]; w.writerow([('%.4g' % d[c]) if isinstance(d[c], float) else d[c] for c in cols])
    with open(os.path.join(out, 'axon_brightness.csv'), 'w', newline='') as f:
        cols = ['axon', 'fibre']; heads = ['photons', 'surround', 'contrast', 'baseline', 'noise']
        w = csv.writer(f); w.writerow(cols + ['%s %s' % (h, SS.label(n)) for n in R['names'] for h in heads])
        for k, a in enumerate(R['axons']):
            row = [a['axon'], a['fibre']]
            for n in R['names']:
                x = AX[n]; row += ['%.4g' % v for v in (x['F'][k], x['Fneu'][k], x['contrast'][k], x['F0'][k], x['noise'][k])]
            w.writerow(row)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('sets', nargs='*'); ap.add_argument('--axons', action='store_true', help='keep the image measures of the cache, redo the axon measures'); args = ap.parse_args()
    for key in args.sets or list(SS.SETS): run_set(key, axons_only=args.axons)


if __name__ == '__main__':
    main()
