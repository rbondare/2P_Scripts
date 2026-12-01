"""Part 1 of the quiet-state check (2026-11-30): what the whisker-pad box looks like and reads in every usable recording.   Read-only on the data.
    dlc-tf python:  python video_survey.py                      every usable recording (rows added by name before are kept)
                    python video_survey.py RB24_261123_1410 ... only these, added to survey.csv (needed before quiet_cut.py can be used on a new recording)
Per recording: pad / background motion energy from the whisker csv, and brightness and edge strength (mean gradient of the 1 px blurred picture, as the motion
energy pipeline sees it) of the two boxes on 40 single frames spread over the video (median over frames, so a paw in front of the face does not count).
Output: survey.csv in ../../plots/state_trends/quiet_check/, survey.npz (traces and numbers) in CACHE.   No axon data is read here.
"""
import csv
import glob
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import cv2
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AX = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(AX, 'plots', 'state_trends', 'quiet_check')
INDEX = os.path.join(AX, 'plots', 'recording_pages', 'INDEX.md')
CACHE = r'C:/Users/rbondarenko/2P_cache/quiet_check'   # survey.npz (all motion traces, too large for the repository)
FFMPEG = r'C:\Users\rbondarenko\miniforge3\envs\dlc-tf\Library\bin\ffmpeg.exe'
WORK = r'C:\Users\rbondarenko\DLC\work'
CAMERA = r'Z:\Group Members\Rima\Camera'
PRE = r'Z:\Group Members\Rima\preCamera'
BOX = dict(pad=(60, -100, 260, 60), ctrl=(-320, -300, -200, -180))
N_FRAMES = 40
SIZES = {}                                   # video -> (width, height); not all cameras recorded the same size
# recordings that only appear in the label sets (still needed to score the labels)
LABEL_FILES = [r'C:\Users\rbondarenko\DLC\%s\clips\answer_key.csv' % d for d in ('whisking_check', 'whisking_check_h264', 'whisking_check_h264_strat')] + \
              [r'C:\Users\rbondarenko\DLC\%s\KEY_do_not_open\answer_key.csv' % d for d in ('start_check', 'class_check')]


def sessions():
    txt = open(INDEX, encoding='utf-8').read().split('## No page')[0]
    usable = ['Animal' + m for m in re.findall(r'\[(RB2[234]_\d{6}_\d{4})\]', txt)]
    extra = set()
    for f in LABEL_FILES:
        extra.update(r['session'] for r in csv.DictReader(open(f)))
    return usable, sorted(extra - set(usable))


def find(name):
    animal = name.split('_')[0]
    csv_dirs = [os.path.join(WORK, name, 'whisker_results'), os.path.join(CAMERA, name, 'whisker_results'), os.path.join(PRE, animal, name, 'whisker_results')]
    wcsv = next((os.path.join(d, name + '_whisker.csv') for d in csv_dirs if os.path.exists(os.path.join(d, name + '_whisker.csv'))), None)
    video = None
    for d in (os.path.join(WORK, name, 'camera'), os.path.join(PRE, animal, name), os.path.join(CAMERA, name)):
        v = [p for p in sorted(glob.glob(os.path.join(d, '*.mp4'))) if os.path.basename(p).startswith('Basler')]
        if v:
            video = v[0]
            break
    return wcsv, video


def read_trace(wcsv):
    with open(wcsv) as f:
        rows = list(csv.DictReader(f))
    col = lambda k: np.array([float(r[k]) for r in rows], np.float32)
    info = json.load(open(wcsv.replace('_whisker.csv', '_whisker.json')))
    if 'anchor_x' in rows[0]:
        anchor = np.stack([col('anchor_x'), col('anchor_y')], 1).astype(int)
    else:
        anchor = np.tile(info['anchor_median_xy_px'], (len(rows), 1))
    return col('me_pad'), col('me_ctrl'), anchor, info


def size_of(video):
    if video not in SIZES:
        cap = cv2.VideoCapture(video)
        SIZES[video] = (int(cap.get(3)), int(cap.get(4)))
        cap.release()
    return SIZES[video]


def frame(video, i):
    SIZE = size_of(video)
    out = subprocess.run([FFMPEG, '-v', 'error', '-ss', '%.4f' % ((i - 0.5) / 50.0), '-i', video, '-frames:v', '1', '-vf', 'format=gray', '-f', 'rawvideo', 'pipe:1'],
                         capture_output=True, check=True).stdout
    if len(out) != SIZE[0] * SIZE[1]:
        raise RuntimeError('frame %d of %s: %d bytes' % (i, video, len(out)))
    return np.frombuffer(out, np.uint8).reshape(SIZE[1], SIZE[0])


def box_numbers(img, anchor):
    SIZE = (img.shape[1], img.shape[0])
    g = cv2.GaussianBlur(img, (0, 0), 1.0).astype(np.float32)
    gy, gx = np.gradient(g)
    grad = np.hypot(gx, gy)
    out = {}
    for k, (x0, y0, x1, y1) in BOX.items():
        c0, c1 = max(anchor[0] + x0, 0), min(anchor[0] + x1, SIZE[0])
        r0, r1 = max(anchor[1] + y0, 0), min(anchor[1] + y1, SIZE[1])
        out[k + '_bright'] = float(img[r0:r1, c0:c1].mean())
        out[k + '_edge'] = float(grad[r0:r1, c0:c1].mean())
    return out


def one(name):
    wcsv, video = find(name)
    if wcsv is None or video is None:
        return name, None
    pad, ctrl, anchor, info = read_trace(wcsv)
    n = len(pad)
    size_of(video)
    where = np.linspace(0.02 * n, 0.98 * n, N_FRAMES).astype(int)
    with ThreadPoolExecutor(4) as ex:
        imgs = list(ex.map(lambda i: frame(video, i), where))
    nums = [box_numbers(im, anchor[i]) for im, i in zip(imgs, where)]
    res = {k: float(np.median([m[k] for m in nums])) for k in nums[0]}
    mid = N_FRAMES // 2
    ax, ay = anchor[where[mid]]
    crop = imgs[mid][max(ay - 310, 0):ay + 320, max(ax - 340, 0):ax + 330]
    res.update(codec=info['codec'], frames=n, floor=float(np.percentile(pad, 1)), ctrl_me=float(np.median(ctrl)),
               pad_me=pad, crop=crop.copy(), crop_anchor=(min(ax, 340), min(ay, 310)))
    return name, res


def row_of(name, r, usable):
    print('%-24s %-5s bright %5.1f edge %.3f (bg %.3f) | pad ME p1 %.2f, bg ME %.2f' % (name, r['codec'], r['pad_bright'], r['pad_edge'], r['ctrl_edge'], r['floor'], r['ctrl_me']), flush=True)
    return dict(session=name, usable=int(name in usable), codec=r['codec'], minutes=round(r['frames'] / 3000, 1),
                pad_bright=round(r['pad_bright'], 1), pad_edge=round(r['pad_edge'], 3), ctrl_bright=round(r['ctrl_bright'], 1),
                ctrl_edge=round(r['ctrl_edge'], 3), pad_me_floor_p1=round(r['floor'], 3), ctrl_me_median=round(r['ctrl_me'], 3))


def read_csv():
    path = os.path.join(OUT, 'survey.csv')
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(f))


def write_csv(rows):
    with open(os.path.join(OUT, 'survey.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def add(names):
    """measure single recordings and add (or replace) their rows in survey.csv, e.g. a new recording; the other rows and survey.npz stay as they are"""
    usable = sessions()[0]
    rows = read_csv()
    for name in names:
        name, r = one(name if name.startswith('Animal') else 'Animal' + name)
        if r is None:
            print(name, 'NO csv or video', flush=True)
            continue
        rows = [x for x in rows if x['session'] != name] + [row_of(name, r, usable)]
    write_csv(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    usable, extra = sessions()
    store, rows = {}, []
    for name in usable + extra:
        name, r = one(name)
        if r is None:
            print(name, 'NO csv or video', flush=True)
            continue
        store[name] = r
        rows.append(row_of(name, r, usable))
    done = {x['session'] for x in rows}
    write_csv(rows + [x for x in read_csv() if x['session'] not in done])          # keep the rows added by name
    os.makedirs(CACHE, exist_ok=True)
    np.savez_compressed(os.path.join(CACHE, 'survey.npz'), store=np.array(store, dtype=object), usable=np.array(usable))
    print('%d recordings written to %s' % (len(rows), OUT))


if __name__ == '__main__':
    add(sys.argv[1:]) if len(sys.argv) > 1 else main()
