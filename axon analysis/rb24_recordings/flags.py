"""Automatic flags + per-recording metric table of the RB24 recordings.   usage: python flags.py   -> plots/rb24_recordings/rb24_flags.csv, rb24_metrics.csv, FLAGS.md

Severity:  EXCL = probably should not enter an average (the page says why)   WARN = caveat to keep in mind when averaging   INFO = fact worth knowing
Every rule is a fixed threshold written down here (nothing tuned on the results); the 'outlier within group' rule is the only data-relative one (robust z over the recordings of the same group).
"""
import sys, os, csv, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rb24_common import *

T = dict(short_min=8.0, few_sig=8, no_sig=3, tracking_r=0.5, pupil_missing=0.15, video_cov=0.80, whisk_on=0.95, run_frac=0.70, red_sync=0.5, neuropil_frac=0.20, dim_rel=0.5, stalls=0.001,
         outlier_z=2.5, outlier_min_n=4, face_range=1.0)
KNOWN = {'AnimalRB24_261111_1452': ('WARN', 'stopped_early', 'task stopped after 69 of 120 planned trials (lickData has 69 trial columns); lick / pump-locked panels not built (task script needs >= 3 complete subsessions)'),
         'AnimalRB24_261112_1408': ('INFO', 'water', 'user: water in the objective ran out around trial 50; only the first 23 min of the session are imaged')}
AGG_FIX_DATE = '2026-11-13'            # aggregator uses the camera ticks (match_camera_ticks_to_triggers) from here on


def bp(x): return xc.bandpass(np.asarray(x, float))


def r_between(a, b):
    a, b = bp(a), bp(b); ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 200 else np.nan


def metrics(R):
    m = dict(session=R['name'], group=R['meta']['group'], codec=R['meta']['codec'], spout=R['meta']['spout'], planes=R['planes'], dur_min=R['dur_min'], n_roi=R['n_roi'], n_sig=R['n_sig'],
             n_noise=R['n_noise'], n_neuropil=R['n_neuropil'], F0_med=R['F0_med'], population=R['population'], whisk_on_frac=R['whisk_on_frac'], loco_ok=int(R['loco_ok']), loco_run_frac=R['loco_run_frac'],
             face_cov=R['beh_cov'].get('face', np.nan), whisk_cov=R['beh_cov'].get('whisk', np.nan), pupil_cov=R['beh_cov'].get('pupil', np.nan))
    B = R['beh']
    if 'face' in B and np.isfinite(B['face']).sum() > 500: q = np.nanpercentile(B['face'], [5, 95]); m['face_range'] = float(q[1] - q[0])
    else: m['face_range'] = np.nan
    if 'pupil' in B and np.isfinite(B['pupil']).sum() > 500: q = np.nanpercentile(B['pupil'], [5, 95]); m['pupil_range_rel'] = float((q[1] - q[0]) / np.nanmedian(B['pupil']))
    else: m['pupil_range_rel'] = np.nan
    m['r_face_whisk'] = r_between(B['face'], B['whisk']) if 'face' in B and 'whisk' in B else np.nan
    m['r_face_pupil'] = r_between(B['face'], B['pupil']) if 'face' in B and 'pupil' in B else np.nan
    st = R['state']; X = st.get('xc') or {}
    for b in ('face', 'whisk', 'jaw', 'pupil', 'loco'):
        d = X.get(b); m['peak_r_' + b] = d['peak_r'] if d else np.nan; m['lag_' + b] = d['peak_lag_s'] if d else np.nan; m['p_' + b] = d['p'] if d else np.nan
    coh = (st.get('coh') or {}).get('sig'); m['pc1'] = coh['pc1'] if coh else np.nan; m['same_sign'] = coh['same_sign'] if coh else np.nan
    m['r_med_sig'] = R['corr']['r_med_sig']; m['r_med_all'] = R['corr']['r_med_all']
    rej = (st.get('coh') or {}).get('rej') or []; m['r_med_rejected_sets'] = float(np.median([c['r_med'] for c in rej if c])) if rej else np.nan
    ROI = st.get('roi') or {}
    for b in ('face', 'whisk'):
        g = (ROI.get(b) or {}).get('sig'); m['frac_pos_' + b] = g['pos'] / g['n'] if g else np.nan; m['frac_neg_' + b] = g['neg'] / g['n'] if g else np.nan
        g = (ROI.get(b) or {}).get('rej'); m['rej_frac_pos_' + b] = g['pos'] / g['n'] if g else np.nan
    rg = st.get('ridge'); m['ridge_r2'] = rg['sig']['full'] if rg and rg.get('sig') else np.nan
    Pbp = bp(R['P']); m['sd_P'] = float(np.nanstd(Pbp)); m['p99_P'] = float(np.nanpercentile(R['P'], 99))
    sk = (R.get('stim_resp') or {}).get('keys', {})
    for k in ('flash', 'fff', 'bar', 'loom_expand', 'loom_recede', 'square'):
        m['z_' + k] = sk[k]['z']['P'] if k in sk else np.nan; m['zmv_' + k] = sk[k]['z'].get('res_mv', np.nan) if k in sk else np.nan; m['n_' + k] = sk[k]['n'] if k in sk else 0
    tk = R.get('task') or {}
    for k in ('lick_bout', 'pump', 'collect'):
        m['z_' + k] = tk[k]['z']['P'] if k in tk else np.nan; m['n_' + k] = tk[k]['n'] if k in tk else 0
    fr = R.get('frames'); m['lost_frame_frac'] = fr['lost_frac'] if fr else np.nan
    return m


OUTLIER_METRICS = [('peak_r_face', 'peak r with face motion'), ('peak_r_whisk', 'peak r with whisking'), ('peak_r_pupil', 'peak r with pupil'), ('r_med_sig', 'median ROI-ROI r'),
                   ('pc1', 'PC1 variance share'), ('frac_pos_face', 'share of ROIs coupled to face (+)'), ('sd_P', 'SD of the axon mean')]


def compute_flags(Rs):
    db = load_db(); M = {n: metrics(R) for n, R in Rs.items()}; F = {n: [] for n in Rs}
    f0 = np.nanmedian([m['F0_med'] for m in M.values()])
    for n, R in Rs.items():
        m = M[n]; me = meta(n, db); add = lambda sev, code, text: F[n].append(dict(sev=sev, code=code, text=text))
        if me['db_flag']: add('WARN', 'prior_flag', 'flagged earlier (not pooled in the summary figures): %s' % me['db_flag'])
        if R.get('crop'):
            a, b, nn = R['crop']; add('EXCL' if (b - a) / R['fs'] / 60 < 20 else 'WARN', 'partial', 'partial recording: only %.1f of %.1f min usable (data end / water ran out); trials after the cut have no signal' % ((b - a) / R['fs'] / 60, nn / R['fs'] / 60))
        if me['n_blocks_interrupted'] > 0:
            add('EXCL' if me['n_blocks_interrupted'] >= 0.5 * max(int(me['n_blocks'] or 1), 1) else 'WARN', 'interrupted', '%d of %s stimulus blocks interrupted' % (me['n_blocks_interrupted'], me['n_blocks']))
        if R['dur_min'] < T['short_min']: add('EXCL', 'short', 'short recording (%.1f min): circular-shift null has few independent lags, few stimulus trials' % R['dur_min'])
        if not any(k in R['beh'] for k in ('face', 'pupil', 'whisk')): add('EXCL', 'no_behaviour', 'no camera behaviour (pupil / face / whisking) in the aggregated file: no coupling or behaviour analysis possible')
        if R['n_sig'] < T['no_sig']: add('EXCL', 'no_signal', 'fewer than 3 signal-like ROIs (%d of %d): shown = mean of all accepted ROIs, not comparable with the others' % (R['n_sig'], R['n_roi']))
        elif R['n_sig'] < T['few_sig']: add('WARN', 'few_signal', 'only %d signal-like ROIs' % R['n_sig'])
        if 'rois_unusable' in me['my_tags']: add('EXCL', 'roi_curation', 'ROIs marked unusable (suite2p defaults, not curated: %s)' % me['curation'])
        elif 'default' in me['curation']: add('WARN', 'roi_curation', 'a default-iscell backup exists (%s): confirm the aggregated ROIs are the curated set' % me['curation'])
        if R['n_roi'] and R['n_neuropil'] / R['n_roi'] > T['neuropil_frac']: add('WARN', 'neuropil', '%.0f%% of the accepted ROIs are neuropil-limited (Fc <= 0 in > 1%% of frames)' % (100 * R['n_neuropil'] / R['n_roi']))
        if np.isfinite(f0) and R['F0_med'] < T['dim_rel'] * f0: add('WARN', 'dim', 'dim recording: median baseline fluorescence %.0f counts vs %.0f (median of the 20)' % (R['F0_med'], f0))
        # video / behaviour
        if R['beh_cov'].get('face', 0) < T['video_cov']: add('WARN', 'video_cov', 'face video covers only %.0f%% of the recording' % (100 * R['beh_cov'].get('face', 0)))
        if 1 - R['beh_cov'].get('pupil', 0) - (1 - R['beh_cov'].get('face', 0)) > T['pupil_missing']: add('WARN', 'pupil', 'pupil missing in %.0f%% of the video' % (100 * (R['beh_cov'].get('face', 0) - R['beh_cov'].get('pupil', 0))))
        if np.isfinite(m['r_face_whisk']) and m['r_face_whisk'] < T['tracking_r']: add('WARN', 'tracking', 'face and whisking channels disagree (r %.2f): one of the video measures is unreliable' % m['r_face_whisk'])
        if np.isfinite(m['r_face_pupil']) and m['r_face_pupil'] < 0: add('WARN', 'tracking_pupil', 'face motion and pupil anti-correlated (r %.2f): atypical, check the video' % m['r_face_pupil'])
        if np.isfinite(m['face_range']) and m['face_range'] < T['face_range']:
            add('WARN', 'low_range', 'little behavioural range: 5-95%% span of log face motion %.2f (< %.1f; RB24 recordings up to 11-05: 1.2-2.2)' % (m['face_range'], T['face_range']))
        if me['spout_note']: add('INFO', 'spout_note', 'stimulus log: %s' % me['spout_note'])
        if n in KNOWN: add(*KNOWN[n])
        if np.isfinite(R['whisk_on_frac']) and R['whisk_on_frac'] > T['whisk_on']: add('INFO', 'whisk_sat', 'whisking ON %.0f%% of the time: use the continuous index, not ON/OFF' % (100 * R['whisk_on_frac']))
        if me['codec'] == 'h264': add('INFO', 'codec', 'H.264 video: whisking index recalibrated per codec (2026-11-10), ON/OFF threshold conservative; absolute whisking not comparable with MPEG-4')
        if not R['loco_ok']:
            add('INFO', 'ball', 'ball not used (%s)' % R['loco_note'])
        if np.isfinite(R['loco_run_frac']) and R['loco_run_frac'] > T['run_frac']: add('WARN', 'ball_run', 'ball reads running %.0f%% of the time (implausible; little behavioural range or sensor artefact)' % (100 * R['loco_run_frac']))
        # timing
        rs = me['red_sync']
        try:
            a_, b_ = [float(v) for v in rs.split(' ')[0].split('/')]
            if b_ > 0 and a_ / b_ < T['red_sync']: add('WARN', 'red_sync', 'projector red-frame sync missing in %d of %d blocks: stimulus times from the PC clock (possible offset of the event-locked averages)' % (b_ - a_, b_))
        except Exception: pass
        fr = R.get('frames')
        if fr and fr['lost_frac'] > T['stalls']:
            fixed = me['agg_mtime'] >= AGG_FIX_DATE
            add('WARN' if fixed else 'EXCL', 'frame_drops', 'camera dropped %.1f%% of the frames (%d); %s' % (100 * fr['lost_frac'], fr['lost_frames'], 'video timing re-matched from the camera ticks at aggregation (aggregated %s)' % me['agg_mtime'][:10]
                if fixed else 'aggregated BEFORE the camera-tick fix (%s): video-derived signals are mis-timed' % me['agg_mtime'][:10]))
        if fr is None: add('INFO', 'no_frames_csv', 'no frames.csv: dropped camera frames cannot be excluded (0 stalls in every session that has one, except 2026-11-12)')
    # outliers within group
    for an, g in sorted({(n.replace('Animal', '')[:4], Rs[n]['meta']['group']) for n in Rs}):       # outliers are judged within one animal and one group
        ns = [n for n in Rs if n.replace('Animal', '')[:4] == an and Rs[n]['meta']['group'] == g]
        if len(ns) < T['outlier_min_n']: continue
        for key, lab in OUTLIER_METRICS:
            v = np.array([M[n][key] for n in ns], float); ok = np.isfinite(v)
            if ok.sum() < T['outlier_min_n']: continue
            med = np.median(v[ok]); mad = 1.4826 * np.median(np.abs(v[ok] - med))
            if mad < 1e-9: continue
            for n, x in zip(ns, v):
                if np.isfinite(x) and abs(x - med) / mad > T['outlier_z']:
                    F[n].append(dict(sev='WARN', code='outlier_' + key, text='outlier within %s: %s %.2f vs group median %.2f (robust z %+.1f)' % (an + ' ' + GROUP_SHORT.get(g, g), lab, x, med, (x - med) / mad)))
    order = {'EXCL': 0, 'WARN': 1, 'INFO': 2}
    for n in F: F[n].sort(key=lambda f: order[f['sev']])
    compute_flags.metrics = M
    return F


def suggest(flags):
    return 'exclude?' if any(f['sev'] == 'EXCL' for f in flags) else 'caveats' if any(f['sev'] == 'WARN' for f in flags) else 'ok'


if __name__ == '__main__':
    import pickle
    Rs = {}
    for n in SESSIONS:
        f = os.path.join(CACHE, n + '.pkl')
        if os.path.exists(f):
            R = pickle.load(open(f, 'rb'))
            if R.get('error') is None: Rs[n] = R
            else: print('NOT ANALYSED', n, R['error'])
    F = compute_flags(Rs); M = compute_flags.metrics
    ordered = sorted(Rs, key=lambda n: (GROUPS.index(Rs[n]['meta']['group']), n))
    with open(os.path.join(OUT, 'rb24_metrics.csv'), 'w', newline='', encoding='utf-8') as fh:
        keys = list(M[ordered[0]].keys()); w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
        for n in ordered: w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in M[n].items()})
    with open(os.path.join(OUT, 'rb24_flags.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh); w.writerow(['session', 'group', 'codec', 'suggestion', 'severity', 'code', 'text'])
        for n in ordered:
            for f in F[n]: w.writerow([n, Rs[n]['meta']['group'], Rs[n]['meta']['codec'], suggest(F[n]), f['sev'], f['code'], f['text']])
            if not F[n]: w.writerow([n, Rs[n]['meta']['group'], Rs[n]['meta']['codec'], 'ok', '', '', 'no flags'])
    with open(os.path.join(OUT, 'FLAGS.md'), 'w', encoding='utf-8') as fh:
        fh.write('# RB24 recordings - automatic flags\n\nSEV: EXCL = probably should not enter an average, WARN = caveat, INFO = fact. Thresholds: `flags.py` (T).\n')
        for g in GROUPS:
            fh.write('\n## %s\n' % g)
            for n in ordered:
                if Rs[n]['meta']['group'] != g: continue
                fh.write('\n**%s** (%s, %.0f min, %d ROIs / %d signal-like) - suggestion: **%s**\n' % (short(n), Rs[n]['meta']['codec'], Rs[n]['dur_min'], Rs[n]['n_roi'], Rs[n]['n_sig'], suggest(F[n])))
                for f in F[n]: fh.write('- %s: %s\n' % (f['sev'], f['text']))
    for n in ordered: print('%-24s %-26s %-9s %s' % (n[6:], Rs[n]['meta']['group'], suggest(F[n]), ' | '.join('%s:%s' % (f['sev'][0], f['code']) for f in F[n])))
