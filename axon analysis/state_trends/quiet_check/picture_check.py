"""Do the camera pictures differ between recordings? (user's question, 2026-11-30).   Read-only on the data; no axon data is read.
    dlc-tf python:  python picture_check.py
Every RB22-24 recording with a Basler video: the video's format, the camera's saved settings (settings.pfs, newer recordings only), and from 15 frames
spread over the video the pixel-wise median picture (the mouse's brief movements drop out).
Output: picture_check.csv in ../../plots/state_trends/quiet_check/, the median pictures in CACHE/pictures.npz.
"""
import csv
import glob
import json
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import video_survey as vs

FFPROBE = vs.FFMPEG.replace('ffmpeg.exe', 'ffprobe.exe')
N = 15
KEYS = ('ExposureTime', 'Gain', 'Gamma', 'BlackLevel', 'SharpnessEnhancement', 'NoiseReduction', 'ExposureAuto', 'GainAuto', 'Width', 'Height', 'OffsetX', 'OffsetY')


def videos():
    """{recording: (video path, session folder on the server)}; a local copy is preferred for reading (same file)"""
    server, local = {}, {}
    for root, store in ((vs.PRE, server), (vs.CAMERA, server), (vs.WORK, local)):
        for p in glob.glob(os.path.join(root, '**', 'Basler*.mp4'), recursive=True) if root == vs.WORK else \
                 glob.glob(os.path.join(root, 'Animal*', 'Basler*.mp4')) + glob.glob(os.path.join(root, 'Animal*', 'Animal*', 'Basler*.mp4')):
            m = re.search(r'(RB2[234]_\d{6}_\d{4})', p)
            if m:
                store.setdefault(m.group(1), p)
    out = {}
    for k, p in server.items():
        lp = local.get(k)
        same = lp and os.path.getsize(lp) == os.path.getsize(p)
        out[k] = (lp if same else p, os.path.dirname(p))
    return out


def one(item):
    name, (video, folder) = item
    j = json.loads(subprocess.run([FFPROBE, '-v', 'error', '-select_streams', 'v:0', '-show_entries', 'stream=codec_name,width,height,nb_frames,bit_rate,pix_fmt,color_range:format=duration',
                                   '-of', 'json', video], capture_output=True, text=True, check=True).stdout)
    s = j['streams'][0]
    W, H, dur = int(s['width']), int(s['height']), float(j['format']['duration'])
    frames = []
    for t in np.linspace(0.05 * dur, 0.95 * dur, N):
        raw = subprocess.run([vs.FFMPEG, '-v', 'error', '-ss', '%.3f' % t, '-i', video, '-frames:v', '1', '-vf', 'format=gray', '-f', 'rawvideo', 'pipe:1'], capture_output=True, check=True).stdout
        if len(raw) == W * H:
            frames.append(np.frombuffer(raw, np.uint8).reshape(H, W))
    med = np.median(np.stack(frames), 0).astype(np.uint8)
    row = dict(recording=name, date='20%s-%s-%s' % (name[5:7], name[7:9], name[9:11]), codec=s['codec_name'], pix_fmt=s.get('pix_fmt', ''), color_range=s.get('color_range', ''),
               width=W, height=H, minutes=round(dur / 60, 1), frames_read=len(frames))
    pfs = glob.glob(os.path.join(folder, '*_settings.pfs'))
    if pfs:
        got = {}
        for line in open(pfs[0], encoding='utf-8', errors='replace'):
            part = line.rstrip('\n').split('\t')
            if part[0] in KEYS:
                got.setdefault(part[0], part[-1])
        row.update({k: got.get(k, '') for k in KEYS if k not in ('Width', 'Height')})
    print(name, W, H, s['codec_name'], len(frames), 'settings' if pfs else '', flush=True)
    return name, row, med


def main():
    os.makedirs(vs.CACHE, exist_ok=True)
    with ThreadPoolExecutor(6) as ex:
        res = sorted(ex.map(one, sorted(videos().items())))
    cols = []
    for _, row, _ in res:
        cols += [k for k in row if k not in cols]
    with open(os.path.join(vs.OUT, 'picture_check.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, restval='')
        w.writeheader()
        w.writerows(row for _, row, _ in res)
    np.savez_compressed(os.path.join(vs.CACHE, 'pictures.npz'), **{name: med for name, _, med in res})
    print(len(res), 'recordings')


if __name__ == '__main__':
    main()
