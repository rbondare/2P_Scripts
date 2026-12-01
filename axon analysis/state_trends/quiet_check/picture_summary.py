"""Brightness and sharpness of every recording's picture, rig and face separately.  Run after picture_check.py and video_survey.py (dlc-tf python).
Rig (nothing here depends on the mouse): background = plain patch above and in front of the head; focus = steepness of the sharpest edges of the headplate
clamp relative to its own light-dark range (so illumination cancels; unreliable if the clamp is out of frame).   Face: whisker-pad box brightness and edge
strength from 40 single frames.   "Darker" recording = background patch more than 10 % below the median (there is a gap there: 47-60 against 65-72).
Adds the columns to picture_check.csv, writes picture_summary.txt, pictures_all.png, faces_compare.png, and counts the label errors per group."""
import csv
import os

import cv2
import numpy as np

import label_check as lc
import video_survey as vs

BG = (slice(40, 200), slice(320, 640))          # rows, columns of the 1856 x 1020 picture
CLAMP = (slice(100, 340), slice(1050, 1750))
FACES = ['RB24_261105_1549', 'RB24_261030_1744', 'RB22_261027_1138', 'RB24_261021_1630', 'RB24_261023_1538', 'RB24_261112_1408']


def tag(img, text, color):
    cv2.rectangle(img, (0, 0), (img.shape[1], 24), (0, 0, 0), -1)
    cv2.putText(img, text, (4, 17), cv2.FONT_HERSHEY_SIMPLEX, 0.46, color, 1, cv2.LINE_AA)
    return img


def sheet(Z, rows, dark):
    tiles = []
    for r in rows:
        n = r['recording']
        red = n in dark
        t = cv2.cvtColor(cv2.resize(Z[n], (464, 255), interpolation=cv2.INTER_AREA), cv2.COLOR_GRAY2BGR)
        tag(t, '%s   background %.0f   face contrast %.1f' % (n, r['background_bright'], r['face_edge']), (80, 160, 255) if red else (255, 255, 255))
        tiles.append(cv2.copyMakeBorder(t, 5, 5, 5, 5, cv2.BORDER_CONSTANT, value=(0, 90, 255) if red else (255, 255, 255)))
    tiles += [np.full_like(tiles[0], 255)] * (-len(tiles) % 6)
    cv2.imwrite(os.path.join(vs.OUT, 'pictures_all.png'), np.vstack([np.hstack(tiles[i:i + 6]) for i in range(0, len(tiles), 6)]))


def faces(dark):
    """one single frame each around the whisker pad, same gray scale for all"""
    tiles = []
    for n in FACES:
        wcsv, video = vs.find('Animal' + n)
        pad, _, anchor, _ = vs.read_trace(wcsv)
        i = len(pad) // 2
        ax, ay = anchor[i]
        c = vs.frame(video, i)[max(ay - 170, 0):ay + 90, max(ax + 20, 0):ax + 340]
        t = cv2.cvtColor(cv2.resize(c, (640, 520), interpolation=cv2.INTER_CUBIC), cv2.COLOR_GRAY2BGR)
        tag(t, n + ('   darker group' if n in dark else '   normal'), (80, 160, 255) if n in dark else (255, 255, 255))
        tiles.append(cv2.copyMakeBorder(t, 3, 3, 3, 3, cv2.BORDER_CONSTANT, value=(255, 255, 255)))
    cv2.imwrite(os.path.join(vs.OUT, 'faces_compare.png'), np.vstack([np.hstack(tiles[i:i + 3]) for i in range(0, len(tiles), 3)]))


def errors_by_group(S, dark):
    """labelled clips judged wrongly in normal / darker recordings.  Fitted rules use thresholds learned on the other recordings (as label_check.py)."""
    L = [x for x in lc.labels() if x[2] in S]
    level = lambda x: float(np.mean(np.log(np.maximum(S[x[2]]['pad_me'][x[3]:x[4]], 1e-6))))
    rules = (('current cut 1.65', None), ('one cut, refitted', lambda x: 0.0), ('contrast rule', lambda x: np.log(S[x[2]]['pad_edge'])))
    lines = ['Labelled clips judged wrongly: moving called quiet, still called active']
    for name, norm in rules:
        tot = {g: np.zeros(4, int) for g in ('normal', 'darker')}
        for fam in 'AB':
            g = [x for x in L if x[0] == fam]
            v = np.array([level(x) - (norm(x) if norm else 0.0) for x in g]); y = np.array([x[5] == 'moving' for x in g]); who = np.array([x[2] for x in g])
            for s in np.unique(who):
                te = who == s
                p = v[te] > (lc.best_threshold(v[~te], y[~te]) if norm else 0.5)
                tot['darker' if str(s)[6:] in dark else 'normal'] += [(~p & y[te]).sum(), y[te].sum(), (p & ~y[te]).sum(), (~y[te]).sum()]
        lines.append('%-20s' % name + '   '.join('%s: %2d wrong (%2d of %2d, %2d of %2d)' % (k, c[0] + c[2], c[0], c[1], c[2], c[3]) for k, c in tot.items()))
    return lines


def rig(img):
    c = img[CLAMP].astype(np.float32)
    gy, gx = np.gradient(c)
    lo, hi = np.percentile(c, [1, 99])
    return dict(frame_bright=float(img.mean()), background_bright=float(img[BG].mean()), clamp_focus=float(np.percentile(np.hypot(gx, gy), 99) / (hi - lo)))


def main():
    Z = np.load(os.path.join(vs.CACHE, 'pictures.npz'))
    S = np.load(os.path.join(vs.CACHE, 'survey.npz'), allow_pickle=True)['store'].item()
    path = os.path.join(vs.OUT, 'picture_check.csv')
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        name = 'Animal' + r['recording']
        s = S.get(name) or vs.one(name)[1]
        r.update({k: round(v, 3) for k, v in rig(Z[r['recording']]).items()})
        r.update(face_bright=round(s['pad_bright'], 1), face_edge=round(s['pad_edge'], 2), face_edge_per_bright=round(100 * s['pad_edge'] / s['pad_bright'], 2))
        print(r['recording'], r['face_edge'], flush=True)
    cols = list(rows[0])
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    keys = ('frame_bright', 'background_bright', 'clamp_focus', 'face_bright', 'face_edge', 'face_edge_per_bright')
    V = {k: np.array([float(r[k]) for r in rows]) for k in keys}
    lines = ['%-18s ' % 'recording' + ' '.join('%14s' % k[:14] for k in keys)]
    for i, r in enumerate(rows):
        lines.append('%-18s ' % r['recording'] + ' '.join('%7.3f (%+4.0f%%)' % (V[k][i], 100 * (V[k][i] / np.median(V[k]) - 1)) for k in keys))
    lines += ['', 'Across %d recordings: median, range, how many differ from the median by more than 10 / 20 %%' % len(rows)]
    for k in keys:
        d = np.abs(V[k] / np.median(V[k]) - 1)
        lines.append('%-22s median %7.3f  range %7.3f .. %7.3f   >10 %%: %2d   >20 %%: %2d' % (k, np.median(V[k]), V[k].min(), V[k].max(), (d > 0.1).sum(), (d > 0.2).sum()))
    med = np.median(V['background_bright'])
    dark = [r['recording'] for i, r in enumerate(rows) if V['background_bright'][i] < 0.9 * med]
    usable = [str(u)[6:] for u in np.load(os.path.join(vs.CACHE, 'survey.npz'), allow_pickle=True)['usable']]
    lines += ['', 'Darker recordings (%d of %d): %s' % (len(dark), len(rows), ', '.join(dark)),
              'of the %d usable recordings: %s' % (len(usable), ', '.join(d for d in dark if d in usable)), ''] + errors_by_group(S, dark)
    for r in rows:
        r['background_bright'], r['face_edge'] = float(r['background_bright']), float(r['face_edge'])
    sheet(Z, rows, dark)
    faces(dark)
    open(os.path.join(vs.OUT, 'picture_summary.txt'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
