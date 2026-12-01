"""Stimulus onsets of a recording that was never aggregated  (axon analysis/brightness_qc)

    on_t, on_key = stim_sync.onsets('AnimalRB24_261017_1620')      # seconds on the ScanImage clock; flash | fff | bar | loom_expand | loom_recede

The projector pulses (auxTrigger0), the start / stop of every TIFF and the clock start are read from the TIFF headers; the red-frame sync is done in
MATLAB with the aggregation's own functions, copied at run time from newAggregation\\save_preprocessed.m, and the trials are listed as in
cross_session\\export_xs.m.  Blocks whose sync failed (PC clock only) are left out.  Nothing is written to Z:; results are cached in 2P_cache\\brightness.
Checked 2026-12-01: on the aggregated recording RB24_261027_1534 the onsets equal the aggregation's to 0.0000 s (106 of 106 trials).
"""
import glob
import json
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import scipy.io as sio
import tifffile

import brightness_qc as bq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
WRAPPER = r"""function stim_onsets_run(session, trig_file, stim_dir, out_file)
T = load(trig_file);
SI_Info.Clockstart = datetime(reshape(T.epoch, 1, []));
d = dir(fullfile(stim_dir, 'stim*.mat'));
for F = 1:numel(d)
    S = load(fullfile(d(F).folder, d(F).name));
    o = S.options;  f = fieldnames(rmfield(S, {'BallCamData', 'options'}));
    for i = 1:numel(f); o.(f{i}) = S.(f{i}); end
    if F == 1; Opt = o; else; fn = fieldnames(o); for i = 1:numel(fn); Opt(F).(fn{i}) = o.(fn{i}); end; end
end
acqn = match_stim_to_acq(Opt, T.acq, SI_Info);
for k = 1:numel(Opt)
    s = synchronize_red_frames(Opt(k), T.PT, T.acq, acqn(k), SI_Info);
    Opt(k).TimeStimulusFrame = s.TimeStimulusFrame;  Opt(k).RedFrameSynchronized = s.RedFrameSynchronized;
    Opt(k).TimeStimulusFrameVBL = s.TimeStimulusFrameVBL;  Opt(k).RedSyncInfo = s.RedSyncInfo;
end
Opt = check_red_sync_consistency(Opt, T.PT, T.acq, acqn, SI_Info);
on_t = [];  on_key = {};  on_synced = [];
for k = 1:numel(Opt)
    s = Opt(k);  o = [];  key = s.type;
    switch s.type
        case 'sparse_local_global_flashes'; key = 'flash';  o = get_flash_onsets(s);
        case 'full_field_flash';            key = 'fff';    o = first_frames_(s);
        case 'moving_bar';                  key = 'bar';    o = first_frames_(s);
        case 'looming'
            key = 'loom_expand';  o = first_frames_(s);
            if isfield(s.specParams, 'loom_maxexpand') && ~isempty(s.specParams.loom_maxexpand) && sign(s.specParams.loom_maxexpand(1)) < 0; key = 'loom_recede'; end
    end
    o = double(o(isfinite(o)));  o = o(:);
    on_t = [on_t; o];  on_key = [on_key; repmat({key}, numel(o), 1)];  on_synced = [on_synced; repmat(s.RedFrameSynchronized, numel(o), 1)]; %#ok<AGROW>
end
save(out_file, 'on_t', 'on_key', 'on_synced', '-v7');
end

function o = first_frames_(s)
sfc = s.Frameinfo.subtrial_frame_count(~isnan(s.Frameinfo.frame_count));
o = s.TimeStimulusFrame(find(sfc == 1));
o = o(:);
end
"""


def _read(path):
    t, aux, epoch = [], [], None
    with tifffile.TiffFile(path) as tf:
        for pg in tf.pages:
            for line in pg.tags['ImageDescription'].value.split('\n'):
                k, _, v = line.partition('=')
                k, v = k.strip(), v.strip()
                if k == 'frameTimestamps_sec':
                    t.append(float(v))
                elif k == 'auxTrigger0' and v.startswith('['):
                    aux += [float(q) for q in v[1:-1].replace(',', ' ').split()]
                elif k == 'epoch' and epoch is None:
                    epoch = [float(q) for q in v.strip('[]').replace(',', ' ').split()]
    return t, aux, epoch


def _matlab():
    found = shutil.which('matlab') or next(iter(sorted(glob.glob(r'C:\Program Files\MATLAB\*\bin\matlab.exe'), reverse=True)), None)
    if not found: raise FileNotFoundError('MATLAB not found')
    return found


def onsets(session):
    stim_dir = os.path.join(bq.ZROOT, 'Stimulus_Axons', session.split('_')[0], session)
    stims = sorted(glob.glob(os.path.join(stim_dir, 'stim*.mat')))
    if not stims: raise FileNotFoundError('no stimulus files for %s' % session)
    os.makedirs(bq.CACHE, exist_ok=True)
    out = os.path.join(bq.CACHE, session + '_onsets.mat')
    key = json.dumps([[os.path.basename(f), os.path.getsize(f)] for f in stims])
    if not (os.path.isfile(out) and os.path.isfile(out + '.key') and open(out + '.key').read() == key):
        print('  %s: syncing %d stimulus files (TIFF headers + MATLAB, a few minutes) ...' % (session, len(stims)), flush=True)
        with ThreadPoolExecutor(12) as ex:
            res = list(ex.map(_read, bq.tif_files(session)))
        t = np.concatenate([r[0] for r in res])
        if np.any(np.diff(t) <= 0): raise ValueError('frame times not increasing (several acquisitions): not handled here')
        pt = np.concatenate([r[1] for r in res])
        pt = pt[np.r_[np.inf, np.diff(pt)] >= 1 / 60]                    # as process_triggers does
        trig = os.path.join(bq.CACHE, session + '_trig.mat')
        sio.savemat(trig, dict(PT=pt, acq=np.array([[r[0][0], r[0][-1]] for r in res]), epoch=np.array(res[0][2])))
        src = open(os.path.join(REPO, 'newAggregation', 'save_preprocessed.m'), encoding='utf-8', errors='surrogateescape').read()
        start = src.index('\nfunction Stimopts = synchronize_red_frames(')
        mdir = os.path.join(bq.CACHE, 'matlab')
        os.makedirs(mdir, exist_ok=True)
        with open(os.path.join(mdir, 'stim_onsets_run.m'), 'w', encoding='utf-8', errors='surrogateescape') as f:
            f.write(WRAPPER + src[start:])
        cmd = "addpath('%s'); addpath('%s'); addpath('%s'); stim_onsets_run('%s', '%s', '%s', '%s')" % (
            mdir, REPO, os.path.join(REPO, 'analysis_functions'), session, trig, stim_dir, out)
        p = subprocess.run([_matlab(), '-batch', cmd], capture_output=True, text=True)
        if p.returncode: raise RuntimeError('MATLAB sync failed:\n' + p.stdout[-2000:] + p.stderr[-2000:])
        open(out + '.key', 'w').write(key)
    m = sio.loadmat(out, squeeze_me=True)
    keys = np.array([str(q).strip() for q in np.atleast_1d(m['on_key'])])
    ok = np.atleast_1d(m['on_synced']).astype(bool)
    if (~ok).any(): print('  %s: %d trials of blocks without red-frame sync left out (%s)' % (session, (~ok).sum(), ', '.join(sorted(set(keys[~ok])))))
    return np.atleast_1d(m['on_t']).astype(float)[ok], keys[ok]
