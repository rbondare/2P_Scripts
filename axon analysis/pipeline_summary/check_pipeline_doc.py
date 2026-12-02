"""Compare PIPELINE.md and index.html with the code and the stored results.   dlc-tf python:   python check_pipeline_doc.py

Every number of section 3 (and the validation counts of section 6) that the markdown states is searched for in the text and compared with
plots/pipeline_summary/facts.json (re-made by facts.py from the code first).  Also: every link / image / video resolves, every mp4 has the expected
size, duration and frame count, the clips decoded to the stored csv (sync >= 0.99), and the paths of the clean-up manifest exist.
Exit code 1 when anything fails.
"""
import json
import os
import re
import subprocess
import sys

import ps_common as pc
import facts as fx

MD = open(os.path.join(pc.AX, 'PIPELINE.md'), encoding='utf-8').read()
CLEAN = open(os.path.join(pc.AX, 'CLEANUP_MANIFEST.md'), encoding='utf-8').read()
res = []


def check(name, ok, detail=''):
    res.append((name, bool(ok), detail))


def has(pattern, text=MD, flags=re.S):
    return re.search(pattern, text, flags) is not None


def g(x):
    return ('%g' % x)


# ---------------------------------------------------------------- code constants vs the text
F = dict(code=fx.code_constants(), validation=fx.validation(), score_files=fx.text_stats(), cuts=fx.quiet_cuts())
fmc, qcc, pec, sac = F['code']['face_motion'], F['code']['quiet_cut'], F['code']['pupil_events'], F['code']['saccade']
v4 = F['code']['v4_defaults']

check('REST per codec in 3.2', has(r'MPEG-4 %s, H\.264 %s' % (g(fmc['REST']['mpeg4']), g(fmc['REST']['h264']))), fmc['REST'])
mp, h2 = fmc['ON_OFF']['mpeg4'], fmc['ON_OFF']['h264']
check('MPEG-4 on / off levels', has(r'\| MPEG-4 \| %.2f \| %.2f \|' % (mp[1], mp[0])), mp)
check('H.264 on / off levels', has(r'\| H\.264 \| %.2f \| %.2f \|' % (h2[1], h2[0])), h2)
check('ME gray levels of the levels', has(r'%.2f / %.2f' % (mp[1] * fmc['REST']['mpeg4'], mp[0] * fmc['REST']['mpeg4'])) and
      has(r'%.2f / %.2f' % (h2[1] * fmc['REST']['h264'], h2[0] * fmc['REST']['h264'])))
check('smoothing SD 3 frames = 60 ms', fmc['SMOOTH_SIGMA_FRAMES'] == 3 and has(r'SD 3 frames = 60 ms'))
check('gap / bout 0.3 s', fmc['MIN_GAP_S'] == 0.3 and fmc['MIN_BOUT_S'] == 0.3 and has(r'shorter than 0\.3 s inside a bout are closed, on-periods shorter than 0\.3 s'))
check('artifact 2.0 x p95, 0.447 / 0.450, 0.5 s', fmc['ARTIFACT_X'] == 2.0 and has(r'> 2\.0 x its own 95th') and has(r'/%s' % g(fmc['ARTIFACT_BOXES']['fan_front'])) and
      has(r'/%s' % g(fmc['ARTIFACT_BOXES']['fan_down']).replace('0.45', '0.450')) and fmc['ARTIFACT_PAD_S'] == 0.5 and has(r'widened by 0\.5 s'))
check('anchor likelihood 0.9, 10 s median, 25 frames', fmc['NOSE_MIN_LIKELIHOOD'] == 0.9 and fmc['ANCHOR_WINDOW_S'] == 10 and fmc['MIN_SAMPLE_FRAMES'] == 25 and
      has(r'likelihood >= 0\.9') and has(r'10 s rolling median') and has(r'>= 25 confident'))
check('blur 1 px, 50 fps, 20 px', fmc['BLUR_SIGMA_PX'] == 1.0 and fmc['FPS'] == 50 and has(r'1 px Gaussian blur') and has(r'narrower or lower than 20 px'))
for k, v in fmc['BOXES'].items():
    check('box %s' % k, has(r'\| `%s` \| \(%d, %d, %d, %d\)' % (k, *v)), v)
check('whisker box is front_top', fmc['WHISKER_BOX'] == 'front_top')
# quiet rule
check('quiet cut min(1.65, 1.10 x contrast)', round(qcc['OLD_CUT_GRAY'], 2) == 1.65 and qcc['CONTRAST_FACTOR'] == 1.10 and has(r'min\(1\.65, 1\.10 x pad contrast\)'))
check('quiet smoothing 60 ms, 0.3 s, 0.25 s', qcc['SMOOTH_S'] == 0.06 and qcc['MIN_S'] == 0.3 and qcc['GAP_S'] == 0.25 and has(r'SD 60 ms') and has(r'longer than 0\.25 s'))
low = {k.replace('Animal', ''): v for k, v in fx.quiet_cuts().items() if v['cut_gray'] < 1.64 and v['usable'] == '1'}
check('lowered cut-offs', all(has(r'%s \*\*%.2f\*\*' % (re.escape(k), v['cut_gray'])) for k, v in low.items()) and len(low) == 4, {k: v['cut_gray'] for k, v in low.items()})
sc = F['score_files']['quiet_rule_vs_labels']
new = sc['60 ms, bouts / pauses >= 0.3 s']
old = sc['until 12-01 (Gaussian SD 1 s, log)']
check('quiet rule scores', has(r'moving called still %d of %d, still called moving %d of %d \(the rule until 12-01: %d of %d and %d of %d\)' % (new[0], new[1], new[2], new[3], old[0], old[1], old[2], old[3])),
      (new, old))
check('213 of 221 windows', F['score_files']['quiet_rule_windows'] == [213, 221] and has(r'213 of 221'))
# pupil / saccade / V4
check('pupil event constants', pec['DELTA'] == 5 and pec['ONSET_FRAC'] == 0.10 and pec['MIN_DUR'] == 0.5 and pec['SLOW_DUR'] == 10 and pec['MED_S'] == 0.2 and
      has(r'rise >= 5 %') and has(r'low \+ 10 % of the rise') and has(r'>= 0\.5 s, > 10 s flagged slow') and has(r'0\.2 s median filter'))
check('saccade constants', sac['floor_deg'] == 4 and sac['mad_mult'] == 8 and sac['window_s'] == 0.1 and sac['refractory_s'] == 0.5 and sac['onset_frac'] == 0.25 and sac['median_filter_samples'] == 5 and
      has(r'max\(4 deg, median \+ 8 x 1\.4826 MAD') and has(r'over 100 ms') and has(r'at least 0\.5 s apart') and has(r'>= 25 % of it') and has(r'5-sample median'))
check('saccade stimulus exclusion -12..+3', v4['sacc_free'] == '[-12 3]' and has(r'12 s before to 3 s after'))
check('pupil V4 windows', v4['pupil_base'] == '[-3 -2]' and v4['pupil_resp'] == '[0 2]' and v4['pupil_lag_s'] == '1.2' and has(r'baseline -3\.\.-2 s, response 0\.\.2 s') and has(r'lag 1\.2 s'))
check('V4 movement defaults', v4['move_frac'] == '0.20' and v4['still_before_s'] == '1' and v4['bout_min_s'] == '1' and v4['clean_after_s'] == '3' and v4['chew_min_s'] == '1.5' and
      has(r'20 % of its 1st-99th') and has(r'longer than 1 s after 1 s without') and has(r'first 3 s') and has(r'>= 1\.5 s'))
check('ball defaults', (v4['ball_lo'], v4['ball_mid'], v4['ball_hi'], v4['ball_quiet_s'], v4['ball_rise_s']) == ('10', '30', '50', '5', '3') and has(r'>= 5 s below 10 mm/s median, crosses 30, reaches 50 within 3 s'))
check('lick defaults', (v4['lick_gap_s'], v4['lick_min_n'], v4['lick_quiet_s']) == ('0.5', '3', '1.5') and has(r'<= 0\.5 s apart, >= 3 licks') and has(r'>= 1\.5 s without a lick'))
check('V4 dF/F defaults', (v4['neuropil_factor'], v4['base_prct'], v4['base_win_s'], v4['base_smooth_s'], v4['dff_floor'], v4['slow_ratio_thr']) == ('0.5', '10', '60', '10', '5', '4') and
      has(r'F0 = running 10th percentile over \+-60 s, Gaussian-smoothed 10 s') and has(r'max\(F0, 5\)') and has(r'>= 4 x the white-noise'))
check('null shifts', v4['n_shift'] == '1000' and v4['shift_min_s'] == '120' and has(r'1000 circular shifts of the behaviour \(>= 120 s\)'))
# aggregation dF/F settings parsed from the source text
sp = open(os.path.join(pc.REPO, 'newAggregation', 'save_preprocessed.m'), encoding='utf-8').read()
blk = sp[sp.index('function dFFsettings = create_default_dff_settings'):]
w = re.search(r'dFFsettings\.window = ([\d.]+);', blk).group(1)
nf = re.search(r'dFFsettings\.neuropil_factor = ([\d.]+);', blk).group(1)
pl = re.search(r'dFFsettings\.prclevel = (\d+);', blk).group(1)
check('aggregation dF/F settings', (w, nf, pl) == ('15', '0.5', '8') and has(r'Fc = F - 0\.5 Fneu; baseline = 8th percentile in a \+-15 s window') and has(r'movmedian\(Fc - baseline, \+-15 s\)'), (w, nf, pl))
# validation counts from the label files
mv, h1, h2s, ht = F['validation']['mpeg4_24'], F['validation']['h264_set1'], F['validation']['h264_strat'], F['validation']['h264_total']
check('MPEG-4 blind check', has(r'your %d decided blind clips' % mv['n_decided']) and has(r'\| %d agree; %d whisking clips called still; \*\*%d still clips called whisking' % (
    mv['n_decided'] - mv['wrong'], mv['missed_whisking'], mv['false_whisking'])) and has(r'AUC %s' % g(mv['auc_window_mean_index'])), mv)
check('H.264 blind check', has(r'your %d blind clips' % ht['n_decided']) and has(r'\| %d agree; %d gentle whisking clips called rest' % (ht['n_decided'] - ht['wrong'], ht['missed_whisking'])) and
      has(r'%d still clip called whisking' % ht['false_whisking']) and has(r'AUC %s' % g(ht['auc_window_mean_index'])) and has(r'was wrong on %d' % ht['wrong_under_rule_when_made']), ht)
check('74 blind clips', mv['n_decided'] + ht['n_decided'] == 74 and has(r'74 blind clips'))
cc, st, sa = F['score_files']['class_check'], F['score_files']['start_check'], F['score_files']['saccade_check']
check('class check numbers', has(r'quiet %s/%s PASS; twitch %s/%s, whisking %s/%s, chewing %s/%s FAIL' % (cc['quiet'][0], cc['quiet'][1], cc['twitch'][0], cc['twitch'][1], cc['whisking'][0],
                                                                                                           cc['whisking'][1], cc['other'][0], cc['other'][1])), cc)
check('start check numbers', has(r'%s of %s right; quiet clips only %s of %s' % (st['starts'][0], st['starts'][1], st['quiet'][0], st['quiet'][1])), st)
check('saccade check numbers', has(r'precision %s of %s clips; continuous video recall %s of %s' % (sa['precision_clips'][0], sa['precision_clips'][1], sa['recall_video'][0], sa['recall_video'][1])) and
      has(r'%s events reproduced' % sa['detected_events']), sa)
nums = json.load(open(os.path.join(pc.FIG, 'numbers.json')))
lk = nums['lick_triggered']
check('lick-triggered numbers', has(r'all %s sensor licks' % format(lk['n_licks'], ',')) and has(r'wave of %.0f %% of its typical level, the pad box %.0f %%, the whisker box %.0f %%' % (
    lk['me_fan_down']['wave_pct'], lk['me_pad']['wave_pct'], lk['me_front_top']['wave_pct'])), lk)
bm = nums['brain_motion']
check('brain-motion numbers', has(r'limit is %.2f px and %.0f %% of the recording is classed "image moved", %.0f %% "face moving, image steady", %.0f %% still' % (
    bm['limit_px'], 100 * bm['frac_image_moved'], 100 * bm['frac_moving_steady'], 100 * bm['frac_still'])), bm)
fr = nums['four_rules']
check('four-rules numbers', has(r'whisking rule is on %.0f %% of the time, face moving %.0f %%, V4 moving %.0f %%, image moved %.0f %%; the first two agree on %.0f %%' % (
    *(100 * x for x in fr['fraction_on']), 100 * fr['agree_whisk_vs_face'])), fr)

# ---------------------------------------------------------------- links and media
html_path = os.path.join(pc.OUT, 'index.html')
HTML = open(html_path, encoding='utf-8').read()
bad = []
for kind, text, base in (('md', MD, pc.AX), ('html', HTML, pc.OUT)):
    for m in re.finditer(r'(?:src|href)="([^"#]+)"|\]\(([^)#\s]+)\)', text):
        p = m.group(1) or m.group(2)
        if p.startswith(('http', 'mailto')) or p.endswith('.md') and kind == 'md' and False:
            continue
        if not os.path.exists(os.path.normpath(os.path.join(base, p))):
            bad.append((kind, p))
check('all md / html links resolve', not bad, bad[:10])
clips = json.load(open(os.path.join(pc.MEDIA, 'clips.json')))['clips']
for c in clips:
    p = os.path.join(pc.MEDIA, c['name'] + '.mp4')
    j = None
    for _try in range(3):          # one run of ffprobe once returned a cut-off answer for a freshly written file (not reproducible): ask again
        out = subprocess.run([pc.ffprobe(), '-v', 'error', '-count_frames', '-select_streams', 'v:0', '-show_entries', 'stream=nb_read_frames,width,height,r_frame_rate:format=duration', '-of',
                              'json', p], capture_output=True, text=True).stdout
        try:
            j = json.loads(out)
            break
        except ValueError:
            continue
    s = j['streams'][0]
    ok = int(s['nb_read_frames']) == 750 and (s['width'], s['height']) == (1120, 750) and abs(float(j['format']['duration']) - 30) < 0.1
    sync = c.get('sync_corr', c.get('sync_pupil_area_r'))
    check('clip %s: 750 frames, 1120x750, 30 s, sync %.4f' % (c['name'], sync), ok and sync >= 0.99, (s['nb_read_frames'], s['width'], s['height'], j['format']['duration']))
    check('clip %s is linked in PIPELINE.md' % c['name'], c['name'] + '.mp4' in MD)
# manifest paths
paths = [r'c:\Users\rbondarenko\projects\2P_Scripts\scratch_old', r'c:\Users\rbondarenko\projects\2P_Scripts\local_diag_cache', r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\plots\old',
         r'C:\Users\rbondarenko\2P_cache\tmp_checks', r'C:\Users\rbondarenko\2P_cache\AnimalRB24_261104_1640', r'C:\Users\rbondarenko\2P_cache\AnimalRB24_261104_1651',
         r'C:\Users\rbondarenko\2P_cache\AnimalRB24_261104_1651_s2p_input', r'C:\Users\rbondarenko\2P_cache\test_agg', r'C:\Users\rbondarenko\2P_cache\rec1604_merge',
         r'C:\Users\rbondarenko\2P_cache\s2p_RB24_261106_1604', r'C:\Users\rbondarenko\2P_cache\xs', r'C:\Users\rbondarenko\DLC\work\camera' if False else r'C:\Users\rbondarenko\DLC\work',
         r'C:\Users\rbondarenko\DLC\class_check', r'C:\Users\rbondarenko\DLC\start_check', r'C:\Users\rbondarenko\DLC\whisker_final_stage', r'C:\Users\rbondarenko\DLC\scripts',
         r'C:\Users\rbondarenko\DLC\Training_Data', r'C:\Users\rbondarenko\2P_cache\backup_reagg_20261119', r'C:\Users\rbondarenko\2P_cache\backup_whisk_v1']
check('clean-up manifest paths exist', all(os.path.exists(p) for p in paths), [p for p in paths if not os.path.exists(p)])
check('manifest says list only', has(r'LIST ONLY', CLEAN, 0) or 'LIST ONLY' in CLEAN)

width = max(len(n) for n, _, _ in res)
fails = 0
for n, ok, d in res:
    print(('PASS  ' if ok else 'FAIL  ') + n.ljust(width) + ('' if ok else '   <- ' + str(d)))
    fails += not ok
print('\n%d checks, %d failed' % (len(res), fails))
sys.exit(1 if fails else 0)
