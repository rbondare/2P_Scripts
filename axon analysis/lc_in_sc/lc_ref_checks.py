"""Reference-channel substitutes (no activity-independent channel was recorded):  is the shared / stimulus-locked axon signal calcium rather than screen light, neuropil subtraction or motion?
usage: python lc_ref_checks.py [session ...] [--force]     -> cache/ref_<session>.pkl     figure: lc_fig_A.py

Per session
 1. LEAK TEST.  Light from the screen adds the same absolute counts to every pixel; calcium adds counts proportional to the local indicator.  Trial-averaged stimulus response in absolute counts of
    (a) accepted signal-like ROIs, (b) their neuropil annulus (Fneu), (c) the dimmest third of the REJECTED suite2p ROIs (tissue / vessel shadow with little indicator),
    at native frame rate (first frames after onset: a leak is a step in frame 1-2, GCaMP needs ~100+ ms) and on the 5 Hz grid per ROI against its baseline brightness
    (calcium: dF/F constant; leak: dF/F ~ 1/F0).
 2. NEUROPIL COEFFICIENT.  Coupling (band-passed 1-30 s) of every accepted ROI with face motion / whisking / pupil for c = 0, 0.25, 0.5, 0.75, 1.0 in Fc = F - c Fneu; also the neuropil trace itself.
    A segment that is anti-coupled only because the neuropil carries the shared signal flips sign when c is lowered.
 3. REJECTED ROIs.  Coupling of the rejected suite2p ROIs (non-axon pixels, same recipe): hemodynamic absorption / motion would couple them as well, calcium would not.
"""
import sys, os, time, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lc_common import *

COEFS = (0.0, 0.25, 0.5, 0.75, 1.0)
KEYS = ('flash', 'fff', 'loom_expand', 'loom_recede', 'bar', 'square')
PRE_S, POST_S = 1.0, 4.0


def native_triggered(tca, fs, Y, ons, pre=PRE_S, post=POST_S):
    """Y rows x native samples -> (t, trials x rows x t) baseline-subtracted (counts); trials with incomplete windows dropped"""
    npre, npost = int(round(pre * fs)), int(round(post * fs)); k = np.arange(-npre, npost + 1)
    i0 = np.searchsorted(tca, ons); ok = (i0 - npre >= 0) & (i0 + npost < Y.shape[1]); i0 = i0[ok]
    if len(i0) < 3: return None, None
    idx = i0[:, None] + k[None, :]; W = Y[:, idx].transpose(1, 0, 2).astype(np.float32)            # trials x rows x t
    base = W[:, :, :npre].mean(2, keepdims=True); return k / fs, W - base


def group_trace(t, W, rows):
    if rows is None or len(rows) == 0: return None
    m = W[:, rows, :].mean(1)                                                                    # trials x t (mean over the ROIs of the group)
    return dict(t=t, mean=m.mean(0), sem=m.std(0, ddof=1) / np.sqrt(len(m)), n_trials=int(len(m)), n_rows=int(len(rows)))


def run(name, force=False):
    outf = os.path.join(CACHE, 'ref_%s.pkl' % name)
    if os.path.exists(outf) and not force: return pickle.load(open(outf, 'rb'))
    t0 = time.time(); R = dict(name=name, error=None)
    try:
        S = Sess(name, with_rejected=True, verbose=False); X = S.X; nb = S.nb
        R.update(sig=S.sig.copy(), noise=S.noise.copy(), neuropil=S.neuropil.copy(), n_roi=S.nroi, fs=float(S.fs), n_rej=0 if S.rej is None else int(len(S.rej['idx'])))
        beh = {k: zs(S.beh[k]) for k in ('face', 'whisk', 'pupil') if k in S.beh}; R['beh_ok'] = list(beh)
        lags = dict(face=0.0, whisk=0.0, pupil=1.2)
        # ---------- 2. neuropil coefficient
        R['coefs'] = COEFS; R['r'] = {k: np.zeros((len(COEFS), S.nroi), np.float32) for k in beh}; R['frac_fc_le0'] = np.zeros((len(COEFS), S.nroi), np.float32)
        Fg, Fng = S.Fg, S.Fng
        for ci, c in enumerate(COEFS):
            Fc = Fg - c * Fng; R['frac_fc_le0'][ci] = np.nanmean(Fc <= 0, 1)
            Dbp = np.stack([xc.bandpass(r) for r in Fc])
            for k, b in beh.items(): R['r'][k][ci] = corr_rows(Dbp, shifted(b, lags[k]))
        Nbp = np.stack([xc.bandpass(r) for r in Fng]); R['r_neuropil'] = {k: corr_rows(Nbp, shifted(b, lags[k])).astype(np.float32) for k, b in beh.items()}
        R['F0'] = np.nanmedian(S.F0, 1).astype(np.float32); R['Fneu_med'] = np.nanmedian(Fng, 1).astype(np.float32)
        # ---------- 3. rejected ROIs
        if S.rej is not None:
            Rb = np.stack([xc.bandpass(r) for r in S.rej['dff']]); R['rej'] = dict(idx=S.rej['idx'], F0=S.rej['F0'].astype(np.float32), r={k: corr_rows(Rb, shifted(b, lags[k])).astype(np.float32) for k, b in beh.items()})
        # ---------- 1. leak test
        on_t, on_key, on_blk = stim_onsets(X); R['leak'] = {}
        if len(on_t):
            e0 = S.edges[0]
            Dacc = np.stack([sr.hp(r) for r in S.dff]); Dfn = np.stack([sr.hp(r) for r in Fng])
            Drej = np.stack([sr.hp(r) for r in S.rej['dff']]) if S.rej is not None else None
            F0a = np.maximum(R['F0'], xc.FLOOR); F0r = np.maximum(S.rej['F0'], xc.FLOOR) if S.rej is not None else None
            # native-rate material
            tca = S.tca; fs = S.fs; nat = None
            if fs > 20:
                Fn_ = np.atleast_2d(X['F']).astype(np.float32); Fneu_ = np.atleast_2d(X['Fneu']).astype(np.float32); Fc_nat = Fn_ - 0.5 * Fneu_
                dim_rows = None
                if S.rej is not None and len(S.rej['idx']) >= 9:
                    o = np.argsort(S.rej['F0']); n3 = max(3, len(o) // 3); dim_i = S.rej['idx'][o[:n3]]; bri_i = S.rej['idx'][o[-n3:]]
                    p = os.path.join(xc.DATA_DIR, name, 'suite2p', 'plane0'); Fm = np.load(os.path.join(p, 'F.npy'), mmap_mode='r'); Fnm = np.load(os.path.join(p, 'Fneu.npy'), mmap_mode='r')
                    a0 = int(X['_crop'][0]) if '_crop' in X else 0; sl = slice(a0, a0 + len(tca))
                    def nat_rej(ii):
                        ii = np.sort(ii); return (np.asarray(Fm[ii][:, sl], np.float32) - 0.5 * np.asarray(Fnm[ii][:, sl], np.float32))
                    Frej_dim, Frej_bri = nat_rej(dim_i), nat_rej(bri_i)
                else: Frej_dim = Frej_bri = None
            for key in KEYS:
                m = on_key == key
                if m.sum() < 5: continue
                ons = on_t[m]; d = dict(n=int(m.sum()))
                rel, A = None, []
                for D in (Dacc, Dfn) + ((Drej,) if Drej is not None else ()):
                    rel, C = None, None
                    idx = np.floor((ons[:, None] + np.arange(sr.WIN[key][0], sr.WIN[key][1] + DT / 2, DT)[None, :] - e0) / DT).astype(int); relv = np.arange(sr.WIN[key][0], sr.WIN[key][1] + DT / 2, DT)
                    ok = (idx >= 0) & (idx < nb); idxc = np.clip(idx, 0, nb - 1); C = D[:, idxc]; C[:, ~ok] = np.nan                  # roi x trial x time
                    b = np.nanmean(C[:, :, (relv >= sr.BWIN[key][0]) & (relv < sr.BWIN[key][1])], 2, keepdims=True); C = C - b
                    aw = (relv >= sr.AWIN[key][0]) & (relv < sr.AWIN[key][1]); A.append(np.nanmean(np.nanmean(C[:, :, aw], 2), 1))
                d['amp_acc'] = A[0].astype(np.float32); d['dFneu_counts'] = A[1].astype(np.float32); d['amp_rej'] = A[2].astype(np.float32) if Drej is not None else None
                d['F0_acc'] = R['F0']; d['F0_rej'] = S.rej['F0'].astype(np.float32) if Drej is not None else None
                if fs > 20 and key in ('flash', 'fff', 'loom_expand', 'loom_recede'):
                    t, Wc = native_triggered(tca, fs, Fc_nat, ons)
                    if t is not None:
                        _, Wn = native_triggered(tca, fs, Fneu_, ons)
                        sg = np.where(S.sig)[0]; ns = np.where(S.noise)[0]
                        d['native'] = dict(sig=group_trace(t, Wc, sg), noise=group_trace(t, Wc, ns), fneu_sig=group_trace(t, Wn, sg), F0_sig=float(np.nanmedian(R['F0'][sg])) if len(sg) else np.nan)
                        if Frej_dim is not None:
                            _, Wd = native_triggered(tca, fs, Frej_dim, ons); _, Wb = native_triggered(tca, fs, Frej_bri, ons)
                            if Wd is not None: d['native']['rej_dim'] = group_trace(t, Wd, np.arange(Wd.shape[1])); d['native']['rej_bright'] = group_trace(t, Wb, np.arange(Wb.shape[1]))
                            d['native']['F0_rej_dim'] = float(np.nanmedian(S.rej['F0'][np.argsort(S.rej['F0'])[:max(3, len(S.rej['F0']) // 3)]]))
                R['leak'][key] = d
    except Exception as e:
        R['error'] = '%s: %s' % (type(e).__name__, e); traceback.print_exc()
    finally:
        xc.NEUROPIL = 0.5
    R['seconds'] = time.time() - t0; pickle.dump(R, open(outf, 'wb'))
    print('%s done in %.0f s%s' % (name, R['seconds'], '' if R['error'] is None else '  ERROR ' + R['error']), flush=True); return R


if __name__ == '__main__':
    import concurrent.futures as cf
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; names = args or usable(); force = '--force' in sys.argv
    if len(names) == 1: run(names[0], force)
    else:
        with cf.ProcessPoolExecutor(max_workers=int(os.environ.get('NW', 4))) as ex:
            for f in [ex.submit(run, n, force) for n in names]:
                try: f.result()
                except Exception as e: print('FAILED', e)
    print('REF_DONE')
