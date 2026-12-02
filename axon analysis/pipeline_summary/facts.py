"""Collect every number the pipeline summary quotes, straight from the code and from the stored result / label files.

    python facts.py        -> plots/pipeline_summary/facts.json  and  whisker_session_table.csv

Constants are IMPORTED (face_motion.py) or PARSED from source text (quiet_cut.py, v4_defaults.m, pupil_events.py, the saccade
detector in paper_figures/event_triggered.py), so nothing is typed in by hand.  check_pipeline_doc.py compares PIPELINE.md with this file.
"""
import csv
import glob
import inspect
import json
import os
import re

import numpy as np

import ps_common as pc
import face_motion as fm
import quiet_cut as qc
import pupil_events as pe

AX = pc.AX


def auc(score, y):
    """probability that a random positive has a higher score than a random negative (ties count half)"""
    score, y = np.asarray(score, float), np.asarray(y, bool)
    pos, neg = score[y], score[~y]
    if len(pos) == 0 or len(neg) == 0:
        return float('nan')
    g = (pos[:, None] > neg[None, :]).sum() + 0.5 * (pos[:, None] == neg[None, :]).sum()
    return float(g / (len(pos) * len(neg)))


def read_answers(path):
    """h264 check answer files look like 'clip_01,;y' (the header has a stray ';')"""
    out = {}
    for line in open(path, encoding='utf-8-sig').read().splitlines()[1:]:
        m = re.match(r'\s*(clip_\d+)\s*,\s*;?\s*([yn?]?)', line)
        if m:
            out[m.group(1)] = m.group(2)
    return out


def code_constants():
    d = dict(
        face_motion=dict(
            FPS=fm.FPS, ANCHOR_WINDOW_S=fm.ANCHOR_WINDOW_S, NOSE_MIN_LIKELIHOOD=fm.NOSE_MIN_LIKELIHOOD, MIN_SAMPLE_FRAMES=fm.MIN_SAMPLE_FRAMES,
            BLUR_SIGMA_PX=fm.BLUR_SIGMA_PX, BOXES={k: list(v) for k, v in fm.BOXES.items()}, WHISKER_BOX=fm.WHISKER_BOX,
            REST=dict(fm.REST), SMOOTH_SIGMA_FRAMES=fm.SMOOTH_SIGMA_FRAMES,
            ON_OFF={k: [round(float(v[0]), 4), round(float(v[1]), 4)] for k, v in fm.ON_OFF.items()},
            MIN_GAP_S=fm.MIN_GAP_S, MIN_BOUT_S=fm.MIN_BOUT_S, ARTIFACT_X=fm.ARTIFACT_X, ARTIFACT_BOXES=dict(fm.ARTIFACT_BOXES),
            ARTIFACT_PAD_S=fm.ARTIFACT_PAD_S),
        quiet_cut=dict(SMOOTH_S=qc.SMOOTH_S, MIN_S=qc.MIN_S, GAP_S=qc.GAP_S, OLD_CUT_GRAY=round(float(np.exp(qc.OLD_CUT_LN)), 3),
                       CONTRAST_FACTOR=qc.CONTRAST_FACTOR),
        pupil_events=dict(DELTA=pe.DELTA, ONSET_FRAC=pe.ONSET_FRAC, MIN_DUR=pe.MIN_DUR, SLOW_DUR=pe.SLOW_DUR, MED_S=pe.MED_S, MAX_GAP_S=pe.MAX_GAP_S))
    # the saccade detector's constants sit inline in the function: read them from its source text
    src = open(os.path.join(AX, 'paper_figures', 'event_triggered.py'), encoding='utf-8').read()
    f = src[src.index('def detect_saccades'):src.index('def analyse')]
    d['saccade'] = dict(
        floor_deg=float(re.search(r'max\(([\d.]+),\s*np\.median\(d\)', f).group(1)),
        mad_mult=float(re.search(r'\+\s*(\d+)\s*\*\s*mad', f).group(1)),
        refractory_s=float(re.search(r'>=\s*([\d.]+):\s*keep', f.replace('\n', ' ')).group(1)),
        window_s=float(re.search(r'round\(([\d.]+)\s*\*\s*fs\)', f).group(1)),
        onset_frac=float(re.search(r'>=\s*([\d.]+)\s*\*\s*peak', f).group(1)),
        median_filter_samples=int(re.search(r'median_filter\(.*?\),\s*(\d+)\)', f).group(1)))
    keys = ['dff_source', 'neuropil_factor', 'base_prct', 'base_win_s', 'base_smooth_s', 'dff_floor', 'slow_ratio_thr', 'hp_s', 'dt', 'n_shift', 'shift_min_s',
            'pupil_med_s', 'pupil_delta', 'pupil_onset_frac', 'pupil_min_dur', 'pupil_win', 'pupil_base', 'pupil_resp', 'pupil_lag_s', 'sacc_deg', 'sacc_mad',
            'sacc_move_s', 'sacc_refrac_s', 'sacc_onset_frac', 'sacc_free', 'move_frac', 'still_before_s', 'bout_min_s', 'clean_after_s', 'chew_min_s',
            'ball_lo', 'ball_mid', 'ball_hi', 'ball_quiet_s', 'ball_rise_s', 'lick_gap_s', 'lick_min_n', 'lick_quiet_s', 'reward_rule', 'grey_win_s',
            'bleb_n_propose', 'bleb_contrast', 'pupil_grey_skip_s', 'n_boot', 'corr_max_lag_s', 'corr_smooth_s']
    d['v4_defaults'] = pc.parse_defaults(keys)
    return d


def session_table():
    """one row per stored whisker json (DLC work, then the archived copies on Z)"""
    seen, rows = {}, []
    pats = [os.path.join(pc.WORK, '*', 'whisker_results', '*_whisker.json'),
            os.path.join(pc.Z, 'preCamera', 'AnimalRB2[234]', '*', 'whisker_results', '*_whisker.json'),
            os.path.join(pc.Z, 'Camera', 'AnimalRB2[234]_*', 'whisker_results', '*_whisker.json')]
    for pat in pats:
        for p in sorted(glob.glob(pat)):
            s = os.path.basename(p).replace('_whisker.json', '')
            if not re.match(r'AnimalRB2[234]_', s) or s in seen:
                continue
            info = json.load(open(p))
            seen[s] = 1
            on = info.get('whisk_on_above_index')
            rows.append(dict(
                session=s, codec=info.get('codec'), rest=(info.get('rest_level') or {}).get('front_top'), off_below=info.get('whisk_off_below_index'), on_above=on,
                legacy_threshold_x_rest=info.get('threshold_x_rest'), minutes=round(info['frames'] / info['fps'] / 60, 1), fraction_whisking=info.get('fraction_whisking'),
                fraction_artifact=info.get('fraction_artifact'), n_bouts=info.get('n_bouts'), median_bout_s=info.get('median_bout_s'),
                index_p5=info.get('index_p5'), index_median=info.get('index_median'), index_p95=info.get('index_p95'), ctrl_me_median=info.get('ctrl_me_median'),
                whisker_box=info.get('whisker_box'), source=os.path.dirname(os.path.dirname(p))))
    return rows


def clip_check(key_csv, answers_csv, clip_s):
    """the user's blind y / n against the CURRENT stored whisk_on: a clip counts as whisking when whisk_on is 1 in more than half of its frames
    (artifact frames count as not whisking).  The answer keys also hold what the code said when the clips were made (an older rule)."""
    import pandas as pd
    key = list(csv.DictReader(open(key_csv)))
    ans = read_answers(answers_csv)
    cache, rows = {}, []
    for r in key:
        a = ans.get(r['clip'], '')
        if a not in ('y', 'n'):
            continue
        s = r['session']
        if s not in cache:
            path = pc.whisker_csv(s)
            cache[s] = pd.read_csv(path, usecols=['whisk_index', 'whisk_on']) if path else None
        T = cache[s]
        if T is None:
            continue
        i0 = int(round(float(r['start_s']) * fm.FPS))
        n = int(round(clip_s * fm.FPS))
        on = np.nan_to_num(T['whisk_on'].values[i0:i0 + n].astype(float))
        rows.append(dict(clip=r['clip'], session=s, user=a, on_frac=float(on.mean()), mean_index=float(T['whisk_index'].values[i0:i0 + n].mean()),
                         code_then=r['code_says']))
    y = np.array([x['user'] == 'y' for x in rows])
    code = np.array([x['on_frac'] > 0.5 for x in rows])
    res = dict(n_decided=len(rows), n_user_whisking=int(y.sum()), wrong=int((code != y).sum()), missed_whisking=int((~code & y).sum()),
               false_whisking=int((code & ~y).sum()), auc_window_mean_index=round(auc([x['mean_index'] for x in rows], y), 3),
               wrong_clips=[(x['clip'], x['session'].replace('Animal', ''), round(x['mean_index'], 2), round(x['on_frac'], 2))
                            for x, c, yy in zip(rows, code, y) if c != yy])
    return res, rows


def validation():
    R = os.path.join(AX, 'whisking_lick_check', 'fix2_rollout')
    h = os.path.join(R, 'h264_blind_check')
    m4 = r'C:\Users\rbondarenko\DLC\whisking_check\clips'
    sets = dict(mpeg4_24=(os.path.join(m4, 'answer_key.csv'), os.path.join(m4, 'your_answers.csv'), 5.0),
                h264_set1=(os.path.join(h, 'answer_key_set1.csv'), os.path.join(h, 'your_answers_set1.csv'), 5.0),
                h264_strat=(os.path.join(h, 'answer_key_strat.csv'), os.path.join(h, 'your_answers_strat.csv'), 3.0))
    v, allrows = {}, {}
    for k, (kc, ac, cs) in sets.items():
        v[k], allrows[k] = clip_check(kc, ac, cs)
    both = allrows['h264_set1'] + allrows['h264_strat']
    y = np.array([x['user'] == 'y' for x in both])
    code = np.array([x['on_frac'] > 0.5 for x in both])
    v['h264_total'] = dict(n_decided=len(both), n_user_whisking=int(y.sum()), wrong=int((code != y).sum()), missed_whisking=int((~code & y).sum()),
                           false_whisking=int((code & ~y).sum()), auc_window_mean_index=round(auc([x['mean_index'] for x in both], y), 3),
                           wrong_under_rule_when_made=int(sum(1 for x in both if (x['code_then'] == 'whisking') != (x['user'] == 'y'))))
    return v


def text_stats():
    """a few numbers quoted from score files: parsed so that a changed score file shows up in check_pipeline_doc.py"""
    out = {}
    t = open(os.path.join(AX, 'plots', 'face_whisk_check', 'classes', 'check_score.txt'), encoding='utf-8').read()
    m = re.search(r'== both recordings.*?\n(.*?)\n\n', t, re.S)
    both = m.group(1) if m else ''
    out['class_check'] = {k: re.search(r'^%s\s.*?(\d+) of (\d+)\s+(PASS|FAIL)' % k, both, re.M).groups() for k in ('quiet', 'twitch', 'whisking', 'other')}
    t = open(os.path.join(AX, 'plots', 'face_whisk_check', 'starts', 'check_score.txt'), encoding='utf-8').read()
    out['start_check'] = dict(starts=re.search(r'all together.*?\|\s*(\d+) of (\d+)\s+(PASS|FAIL)', t).groups(),
                              quiet=re.search(r'QUIET clips \(right = still\): (\d+) of (\d+)\s+(PASS|FAIL)', t).groups(),
                              chewing=re.search(r'CHEWING clips.*?: (\d+) of (\d+)\s+(PASS|FAIL)', t).groups())
    t = open(r'C:\Users\rbondarenko\DLC\saccade_check\AnimalRB24_261105_1423\results.txt', encoding='utf-8').read()
    out['saccade_check'] = dict(precision_clips=re.search(r'real saccades among those you could judge:\s+(\d+) of (\d+)', t).groups(),
                                recall_video=re.search(r'your saccades the detector found:\s+(\d+) of (\d+)', t).groups(),
                                precision_video=re.search(r'detector events you had marked too:\s+(\d+) of (\d+)', t).groups(),
                                detected_events=re.search(r'(\d+) detected events', t).group(1))
    t = open(os.path.join(AX, 'plots', 'state_trends', 'quiet_check', 'rules_score.txt'), encoding='utf-8').read()
    rows = {}
    for line in t.splitlines():
        m = re.match(r'(until 12-01 \(Gaussian SD 1 s, log\)|60 ms, bouts / pauses >= 0\.3 s)\s+(\d+) of (\d+)\s+(\d+) of (\d+)\s+(\d+) of (\d+)\s+(\d+) of (\d+)', line)
        if m and m.group(1) not in rows:
            rows[m.group(1)] = [int(g) for g in m.groups()[1:]]
    out['quiet_rule_vs_labels'] = rows
    m = re.search(r'(\d+) of (\d+) labelled windows', t)
    out['quiet_rule_windows'] = [int(m.group(1)), int(m.group(2))] if m else None
    return out


def quiet_cuts():
    rows = list(csv.DictReader(open(qc.SURVEY)))
    out = {}
    for r in rows:
        cut = min(float(np.exp(qc.OLD_CUT_LN)), qc.CONTRAST_FACTOR * float(r['pad_edge']))
        out[r['session']] = dict(pad_edge=float(r['pad_edge']), cut_gray=round(cut, 3), usable=r['usable'], codec=r['codec'])
    return out


def main():
    os.makedirs(pc.OUT, exist_ok=True)
    F = dict(code=code_constants(), validation=validation(), score_files=text_stats())
    cuts = quiet_cuts()
    F['quiet_cuts_lowered'] = {k: v['cut_gray'] for k, v in cuts.items() if v['cut_gray'] < F['code']['quiet_cut']['OLD_CUT_GRAY'] - 0.01 and v['usable'] == '1'}
    F['quiet_cuts_all'] = cuts
    rows = session_table()
    F['n_sessions_whisker'] = len(rows)
    F['codecs'] = {c: sum(1 for r in rows if r['codec'] == c) for c in ('mpeg4', 'h264')}
    json.dump(F, open(os.path.join(pc.OUT, 'facts.json'), 'w'), indent=1, default=str)
    with open(os.path.join(pc.OUT, 'whisker_session_table.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(dict(validation=F['validation'], score_files=F['score_files'], lowered=F['quiet_cuts_lowered'], codecs=F['codecs'], saccade=F['code']['saccade'],
                          v4=F['code']['v4_defaults']), indent=1, default=str)[:6000])


if __name__ == '__main__':
    main()
