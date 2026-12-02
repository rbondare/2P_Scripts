"""Quantify the decline of fluorescence with imaging time ("bleaching") in every recording  (axon analysis/same_field_days)

    miniforge3\\envs\\suite2p_venv\\python.exe -B bleaching.py            all single-plane recordings with suite2p traces
Raw counts above the dark level are used, so the result does not depend on the detector gain (only ratios in time within a recording matter).
Two traces per recording, 30 s bins, from suite2p F.npy / Fneu.npy of the accepted ROIs:
  neuropil  = mean over ROIs of Fneu (the tissue around the axons, the best proxy for the field), roi = median over ROIs of F
Fit  B(t) = floor + A exp(-t / tau)  (t from the start of the recording).  Reported: start level B(0), floor, floor fraction floor / B(0), tau (min), fraction lost
in the first 30 min, measured first-3-min and last-5-min means.  'flat' = the fitted decline is < 10 % of B(0) (no decline to quantify).
Day model: recordings of one day share one curve of CUMULATIVE imaging time T (gaps removed): B(T) = floor + A exp(-T / tau), fitted jointly, to test whether
a later recording simply continues the decline of the earlier one.  Recovery in the gaps: level at the start of recording k+1 / level at the end of k.
Output  axon analysis/plots/same_field_days/bleaching/  bleaching.csv, bleaching_day_model.csv, 1_bleaching_sets.png, 2_bleaching_all.png
"""
import os, sys, csv, math, glob
import numpy as np
from scipy.optimize import curve_fit
import sets as SS
import brightness_qc as bq
import qc_all as qc

OUTB = os.path.join(SS.OUT, 'bleaching'); os.makedirs(OUTB, exist_ok=True)
BIN_S = 30.0


def traces(s):
    """(time in min of 30 s bins, neuropil counts above dark, roi counts above dark) or None"""
    info = SS.info(s); pl = qc.planes(s)
    if len(pl) != 1: return None
    cp = os.path.join(SS.CACHE, 'bleach_' + s + '.npz')
    d = bq.s2p_dir(s, pl[0])
    key = '%.0f' % os.path.getmtime(os.path.join(d, 'F.npy'))
    if os.path.isfile(cp):
        z = np.load(cp)
        if str(z['key']) == key: return z['t'], z['neu'], z['roi']
    ic = np.load(os.path.join(d, 'iscell.npy'))[:, 0] > 0; acc = np.flatnonzero(ic)
    if len(acc) < 3: return None
    F = np.load(os.path.join(d, 'F.npy'), mmap_mode='r'); Fn = np.load(os.path.join(d, 'Fneu.npy'), mmap_mode='r')
    if F.shape[0] != len(ic): return None
    fs = info['fs']; k = int(round(BIN_S * fs)); n = F.shape[1] // k
    neu = np.zeros(n); roi = np.zeros(n)
    a = np.asarray(F[acc][:, :n * k], np.float32).reshape(len(acc), n, k).mean(2); b = np.asarray(Fn[acc][:, :n * k], np.float32).reshape(len(acc), n, k).mean(2)
    dk = info['dark'] * info['summed']
    neu = b.mean(0) - dk; roi = np.median(a, axis=0) - dk
    t = (np.arange(n) + 0.5) * BIN_S / 60.0
    np.savez(cp, key=key, t=t, neu=neu, roi=roi)
    return t, neu, roi


def model(t, c, A, tau): return c + A * np.exp(-t / tau)


def fit(t, y):
    """floor + A exp(-t / tau); returns dict (nan where not fitted)"""
    out = dict(start=np.nan, floor=np.nan, floor_frac=np.nan, tau=np.nan, lost30=np.nan, r2=np.nan, flat=False, first3=float(np.mean(y[:6])), last5=float(np.mean(y[-10:])))
    if len(t) < 8: return out
    p0 = [max(y[-6:].mean(), 1e-3), max(y[:4].mean() - y[-6:].mean(), 1e-3), 15.0]
    try:
        p, cov = curve_fit(model, t, y, p0=p0, bounds=([0, 0, 1.0], [np.inf, np.inf, 400.0]), maxfev=20000)
    except Exception:
        return out
    c, A, tau = p; res = y - model(t, *p)
    out.update(start=c + A, floor=c, floor_frac=c / (c + A), tau=tau, lost30=1 - model(30.0, *p) / (c + A) if t[-1] >= 20 else np.nan, r2=1 - res.var() / y.var())
    out['flat'] = bool(A / (c + A) < 0.10)
    if out['flat']: out['tau'] = np.nan
    return out


def clock(s):
    t = s.split('_')[-1]; return int(t[:2]) * 60 + int(t[2:])


def main():
    rows = []; data = {}
    for s in qc.all_sessions():
        if s not in SS.qc_table() or s not in SS.sessions_table(): continue
        try: tr = traces(s)
        except Exception as e: print('  skipped', s, e); continue
        if tr is None: continue
        t, neu, roi = tr; info = SS.info(s)
        if len(t) < 8 or not np.isfinite(info['gain']): continue
        data[s] = (t, neu, roi)
        fn, fr = fit(t, neu), fit(t, roi)
        r = dict(session=s, label=info['label'], animal=s.split('_')[0][6:], date=s.split('_')[-2], start_clock=clock(s), minutes=t[-1], zoom=info['zoom'], laser=info['laser'], nx=info['nx'], gain=info['gain'], task=info['task'])
        for pre, f in (('neu_', fn), ('roi_', fr)):
            for k, v in f.items(): r[pre + k] = v
        rows.append(r)
        print('%s %5.1f min  neuropil: start %.1f floor %.1f (%.0f %%) tau %.1f min lost30 %.0f %%%s | roi tau %.1f' % (info['label'], t[-1], fn['start'], fn['floor'], 100 * fn['floor_frac'], fn['tau'] if fn['tau'] == fn['tau'] else -1, 100 * (fn['lost30'] if fn['lost30'] == fn['lost30'] else 0), ' FLAT' if fn['flat'] else '', fr['tau'] if fr['tau'] == fr['tau'] else -1), flush=True)
    rows.sort(key=lambda r: (r['animal'], r['date'], r['start_clock']))
    # day model + gaps
    day_rows = []; by_day = {}
    for r in rows: by_day.setdefault((r['animal'], r['date']), []).append(r)
    for (an, d), rs in by_day.items():
        prev = None; T0 = 0.0
        Ts, Ys = [], []
        for r in rs:
            t, neu, roi = data[r['session']]
            r['T_offset_min'] = T0; r['order_in_day'] = rs.index(r) + 1
            if prev is not None:
                gap = r['start_clock'] - (prev['start_clock'] + prev['minutes'])
                r['gap_min'] = gap; r['start_vs_prev_end'] = r['neu_first3'] / prev['neu_last5'] if prev['neu_last5'] else np.nan
            else: r['gap_min'] = np.nan; r['start_vs_prev_end'] = np.nan
            Ts.append(t + T0); Ys.append(neu); T0 += r['minutes']; prev = r
        if len(rs) >= 1:
            T, Y = np.concatenate(Ts), np.concatenate(Ys); f = fit(T, Y)
            day_rows.append(dict(animal=an, date=d, n_recordings=len(rs), total_min=T0, start=f['start'], floor=f['floor'], floor_frac=f['floor_frac'], tau_cum_min=f['tau'], r2=f['r2'], flat=f['flat']))
    # extra fields: first recording of the day vs the previous day's
    for rs in by_day.values():
        pass
    cols = list(rows[0].keys())
    with open(os.path.join(OUTB, 'bleaching.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
        for r in rows: w.writerow({k: ('%.4g' % v if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})
    with open(os.path.join(OUTB, 'bleaching_day_model.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(day_rows[0].keys())); w.writeheader()
        for r in day_rows: w.writerow({k: ('%.4g' % v if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})
    print('written', OUTB)
    return rows, data, day_rows


if __name__ == '__main__':
    main()
