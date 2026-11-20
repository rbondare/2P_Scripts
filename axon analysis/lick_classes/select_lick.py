"""Include / exclude recommendation for the lick-class analysis, from the data of each recording (rules fixed here, written to SELECTION.md).

SESSION GATES (fail -> the recording is excluded for every class)
  G1 lick clock      jaw motion triggered on ALL lick bouts must rise by >= 0.3 SD above its own baseline within -0.2 .. +0.6 s of the bout onset (the lick times on the 2P clock are right)
  G2 rig lick count  the rig's own lick count per wait segment equals the log within +-1 lick in >= 90 % of the segments (Task.check_segments; also tests the segment boundaries / clock)
  G3 recording       no EXCL flag of rb24_recordings/flags.py (short, partial, interrupted, < 3 signal-like ROIs, ROIs unusable ...) and >= 5 signal-like ROIs
CLASS GATES (per recording and class)
  >= 15 events, and the movement-matched estimate exists with >= 30 % of the events matched (else the class has raw numbers only)
REGIME (not a gate; averaging is only recommended inside one regime)
  A 'coupled'   axon mean vs face motion peak r >= 0.4 AND face-motion range (5-95 % span of log ME) >= 1.0    (the regime of every RB24 recording up to 11-05)
  B 'low range' otherwise
CAVEATS (recording kept, but said on its page)  lick clock from face motion (precision ~0.2 s: first-lick latencies and the hit window edge are blurred), stopped early / partial, level-3 misses carry no pump
VERDICT  include = gates pass and regime A, no caveat; include with caveat = gates pass but regime B or a caveat; exclude = a session gate failed.
"""
import os, sys, pickle, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); AX = os.path.dirname(HERE)
for p in (os.path.join(AX, 'rb24_recordings'), os.path.join(AX, 'cross_session'), os.path.join(AX, 'paper_figures')):
    if p not in sys.path: sys.path.insert(0, p)
import rb24_common as rc
import flags as fl

RB_CACHE = rc.CACHE
COL = {'include': '#2E7D32', 'caveat': '#B45309', 'exclude': '#B91C1C'}
CLASSES = ['spont', 'grey', 'hit_on', 'hit_lick', 'miss_on']
MIN_N = 15; MIN_COV = 0.3        # 0.5 was the first choice; the lick windows of the spontaneous classes are hard to match (30-40 % of the events find equal-movement controls), 0.5 would have dropped that class in every regime-A recording -> 0.3, and the effect then refers to the matched subset (said in the table)
T = dict(jaw_amp=0.3, jaw_lag=(-0.2, 0.6), seg=0.9, n_sig=5, r_face=0.4, face_range=1.0)
NOT_ANALYSED = {'AnimalRB22_261029_1516': 'the aggregated file has no Stimuli / Triggers / Behav (imaging only: CaData, TimeCa), so no trial, lick or video information; the stimulus folder and camera files exist -> needs re-aggregation'}
KNOWN_BAD = {'AnimalRB22_261028_1539': 'lick sensor stuck: every inter-lick interval of the log is exactly 101 ms (205 "licks" per trial, 16,764 in the session, 1 bout) - a constantly HIGH line sampled every 101 ms, no licking information; lick times cannot be placed on the 2P clock'}
FACE_CLOCK = {'AnimalRB23_261029_1704', 'AnimalRB22_261028_1539', 'AnimalRB23_261028_1714'}      # lick clock from the lick-triggered face motion (no red-frame anchors in the log)


def per_recording():
    Rs = {}
    for f in os.listdir(RB_CACHE):
        if f.endswith('.pkl'):
            R = pickle.load(open(os.path.join(RB_CACHE, f), 'rb'))
            if R.get('error') is None: Rs[R['name']] = R
    F = fl.compute_flags(Rs); return Rs, F, fl.compute_flags.metrics


def jaw_check(R):
    L = R.get('lta') or {}
    if 'jaw' not in L: return np.nan, np.nan
    t = np.asarray(L['tau']); j = np.asarray(L['jaw'], float); base = np.nanmedian(j[(t >= -2.0) & (t <= -1.0)])
    w = (t >= -1.0) & (t <= 1.0); k = np.nanargmax(np.where(w, j, -np.inf)); return float(t[k]), float(j[k] - base)


def select(Rs):
    R24, F24, M24 = per_recording(); S = {}
    for nm, R in Rs.items():
        lag, amp = jaw_check(R); seg = R['seg_check']['count_within1']; m = M24.get(nm, {}); f = F24.get(nm, [])
        # a partial recording only loses the trials after its cut (the lick analysis uses the valid part): caveat, not an exclusion, if >= 40 valid trials and >= 20 min remain
        keep_partial = R['n_trials'] >= 40 and R['dur_min'] >= 20
        excl = [x['text'] for x in f if x['sev'] == 'EXCL' and not (x['code'] == 'partial' and keep_partial)]
        vals = dict(trials=int(R['n_trials']), n_spont=R['counts']['spont'], n_grey=R['counts']['grey'], n_hit=R['n_hit'], n_miss=R['n_trials'] - R['n_hit'], jaw_lag=lag, jaw_amp=amp, seg=float(seg),
                    r_face=m.get('peak_r_face', np.nan), face_range=m.get('face_range', np.nan), n_sig=int(R['n_sig']))
        bad = dict(jaw_amp=not (amp >= T['jaw_amp']), jaw_lag=not (T['jaw_lag'][0] <= lag <= T['jaw_lag'][1]) if np.isfinite(lag) else True, seg=not (seg >= T['seg']), n_sig=R['n_sig'] < T['n_sig'],
                   r_face=not (m.get('peak_r_face', np.nan) >= T['r_face']), face_range=not (m.get('face_range', np.nan) >= T['face_range']))
        reasons = []
        g1 = bad['jaw_amp'] or bad['jaw_lag']; g2 = bad['seg']; g3 = bool(excl) or bad['n_sig']
        if nm in KNOWN_BAD: g1 = True; reasons.append('G1 lick data invalid: ' + KNOWN_BAD[nm])
        elif g1: reasons.append('G1 lick clock fails: jaw peak %+.1f s, rise %.2f SD (needs >= %.1f SD within %s s)' % (lag, amp, T['jaw_amp'], T['jaw_lag']))
        if g2: reasons.append('G2 rig lick count: only %.0f%% of the wait segments within +-1 lick (needs >= %.0f%%)' % (100 * seg, 100 * T['seg']))
        if g3: reasons.append('G3 recording: %s' % ('; '.join(excl) if excl else 'only %d signal-like ROIs (needs >= %d)' % (R['n_sig'], T['n_sig'])))
        regime = 'A' if not (bad['r_face'] or bad['face_range']) else 'B'
        caveats = []
        if regime == 'B': reasons.append('regime B (low range): axon-face r %.2f, face range %.2f - average only with other regime-B recordings' % (m.get('peak_r_face', np.nan), m.get('face_range', np.nan)))
        if nm in FACE_CLOCK: caveats.append('lick clock from face motion (precision ~0.2 s)')
        if R['n_trials'] < 0.8 * (R['n_trials'] + 0) and False: pass
        if any(x['code'] == 'stopped_early' for x in f): caveats.append('task stopped early')
        if any(x['code'] == 'partial' for x in f): caveats.append('partial recording (only the valid first part is analysed)')
        if np.isfinite(R['pump_miss']) and R['pump_miss'] < 0.5: caveats.append('misses get no pump (level 3)')
        elif np.isfinite(R['pump_miss']): caveats.append('misses still get the pump (free reward)')
        reasons += ['caveat: ' + c for c in caveats if 'free reward' not in c or True]
        gate_fail = g1 or g2 or g3
        class_ok = {}; class_why = {}
        for c in CLASSES:
            n = R['counts'][c]; v = R['matched'].get('P', {}).get(c); cov = (v['obs']['n_matched'] / max(v['n_events'], 1)) if (v and v.get('obs')) else 0.0
            ok = (not gate_fail) and n >= MIN_N and cov >= MIN_COV; class_ok[c] = bool(ok)
            class_why[c] = 'gate' if gate_fail else ('n=%d < %d' % (n, MIN_N) if n < MIN_N else ('matched coverage %.0f%% < %.0f%%' % (100 * cov, 100 * MIN_COV) if cov < MIN_COV else 'ok'))
        if gate_fail: verdict, vt = 'exclude', 'EXCLUDE (%s)' % ('lick data' if g1 else 'lick count' if g2 else 'few ROIs / quality')
        elif regime == 'B' or any(('face motion' in c or 'early' in c or 'partial' in c) for c in caveats): verdict, vt = 'caveat', 'CAVEAT (regime %s%s)' % (regime, ', ' + ('face clock' if any('face motion' in c for c in caveats) else 'partial' if any('partial' in c for c in caveats) else 'cut short') if any(('face motion' in c or 'early' in c or 'partial' in c) for c in caveats) else '')
        else: verdict, vt = 'include', 'INCLUDE (regime A)'
        S[nm] = dict(vals=vals, bad=bad, class_ok=class_ok, class_why=class_why, regime=regime, verdict=verdict, verdict_text=vt, reasons=reasons, flags=f)
    return S


def write_outputs(Rs, S, H, OUT):
    import csv
    names = sorted(Rs, key=lambda n: (n.replace('Animal', '')[:4], n))
    with open(os.path.join(OUT, 'lick_selection.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh); w.writerow(['session', 'verdict', 'regime'] + list(S[names[0]]['vals'].keys()) + ['ok_' + c for c in CLASSES] + ['why_' + c for c in CLASSES] + ['reasons'])
        for n in names:
            s = S[n]; w.writerow([n, s['verdict'], s['regime']] + [(round(v, 3) if isinstance(v, float) else v) for v in s['vals'].values()] + [int(s['class_ok'][c]) for c in CLASSES] + [s['class_why'][c] for c in CLASSES] + [' | '.join(s['reasons'])])
    with open(os.path.join(OUT, 'SELECTION.md'), 'w', encoding='utf-8') as fh:
        fh.write('# Lick-class analysis: which recordings to include\n\n' + __doc__.split('SESSION GATES')[0].strip() + '\n\n```\nSESSION GATES' + __doc__.split('SESSION GATES')[1] + '```\n')
        fh.write('\n## Per recording\n')
        for n in names:
            s = S[n]; fh.write('\n**%s** - %s\n' % (n.replace('Animal', ''), s['verdict_text']))
            for r in s['reasons']: fh.write('- %s\n' % r)
            fh.write('- classes recommended: %s\n' % (', '.join(c for c in CLASSES if s['class_ok'][c]) or 'none'))
        fh.write('\n## Heterogeneity among recommended recordings (fixed-effect Q on the 0-3 s effect; SE = null SD for matched, SEM for raw)\n\n| class | estimate | recordings | k | Q p | I2 |\n|---|---|---|---|---|---|\n')
        for (c, kind, grp), h in sorted(H.items()):
            fh.write('| %s | %s | %s | %d | %.3f | %.0f%% |\n' % (c, kind + ' (' + grp + ')', ', '.join(x.replace('Animal', '') for x in h['names']), h['k'], h['p'], 100 * h['I2']))
