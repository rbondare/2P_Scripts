"""Behaviour video with the face-motion trace underneath, to see by eye that the two agree (2026-11-30).  NOTE 2026-12-01: this script draws the 1 s Gaussian rule that the 60 ms bout rule (quiet_cut.moving_frames) replaced; the current overlay is pipeline_summary/make_media.py.   Read-only on the data, no axon data.
    dlc-tf python:  python trace_videos.py
One 20 s example per recording, real time.  Top left: camera picture with the whisker-pad box.  Top right: what the number is computed from (change of the pad
box since the previous frame, brightened by the same factor in every recording).  Bottom: pad motion per frame (grey) and smoothed 1 s (black, this decides
quiet / active), the cut-off, a moving cursor.
The 20 s are picked automatically from stretches that have at least 5 s quiet and 5 s active under the new rule:
    cut-off unchanged (1549): the stretch with the most switches between quiet and active
    cut-off lowered (1538, 1630): the stretch where the old and the new rule disagree most (the hardest test of the change)
Output: plots/state_trends/quiet_check/videos/<session>.mp4 and <session>_stills.png
"""
import os
import subprocess
import sys

import cv2
import matplotlib
import numpy as np
from scipy.ndimage import gaussian_filter1d

matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import quiet_cut as qc
import video_survey as vs

OUT = os.path.join(vs.OUT, 'videos')
RECORDINGS = ['AnimalRB24_261105_1549', 'AnimalRB24_261023_1538', 'AnimalRB24_261021_1630']
FPS, N = 50, 20 * 50
FACE = (-300, -300, 420, 240)          # camera crop around the nose anchor: x0, y0, x1, y1
GAIN = 25                              # brightening of the change picture
W, H_TOP, H_TRACE = 1280, 600, 330
FFPROBE = vs.FFMPEG.replace('ffmpeg.exe', 'ffprobe.exe')


def pick_window(smooth, new, old):
    """first frame of the 20 s example (see the header)"""
    q = smooth < new
    qo = smooth < old
    starts = np.arange(5 * FPS, len(smooth) - N - 5 * FPS, FPS)
    n_quiet = np.array([q[s:s + N].sum() for s in starts])
    ok = (n_quiet >= 5 * FPS) & (n_quiet <= N - 5 * FPS)
    if old > new:
        score = np.array([(q[s:s + N] != qo[s:s + N]).sum() for s in starts])
    else:
        score = np.array([np.count_nonzero(np.diff(q[s:s + N].astype(int))) for s in starts])
    return int(starts[np.argmax(np.where(ok, score, -1))])


def frames(video, first, n):
    """whole gray frames first .. first + n - 1, one at a time"""
    w, h = vs.size_of(video)
    p = subprocess.Popen([vs.FFMPEG, '-v', 'error', '-ss', '%.4f' % ((first - 0.5) / FPS), '-i', video, '-frames:v', str(n), '-vf', 'format=gray',
                          '-f', 'rawvideo', 'pipe:1'], stdout=subprocess.PIPE)
    for _ in range(n):
        raw = p.stdout.read(w * h)
        if len(raw) != w * h:
            break
        yield np.frombuffer(raw, np.uint8).reshape(h, w)
    p.stdout.close()
    p.wait()


def key_frames(video, first, n):
    out = subprocess.run([FFPROBE, '-v', 'error', '-select_streams', 'v:0', '-read_intervals', '%.2f%%+%.1f' % (max(first / FPS - 1, 0), n / FPS + 3),
                          '-show_entries', 'packet=pts_time,flags', '-of', 'csv=p=0', video], capture_output=True, text=True, check=True).stdout.split()
    return {int(round(float(l.split(',')[0]) * FPS)) for l in out if 'K' in l.split(',')[1]}


def trace_image(name, per_frame, smooth, new, old):
    """the static trace panel, plus the pixel column of a time"""
    t = np.arange(N) / FPS
    changed = old > new
    fig = plt.figure(figsize=(W / 100, H_TRACE / 100), dpi=100)
    ax = fig.add_axes([0.065, 0.16, 0.92, 0.70])
    ax.fill_between(t, 0, 1, where=smooth < new, color='#D1D5DB', lw=0, transform=ax.get_xaxis_transform(), label='quiet')
    ax.plot(t, np.exp(per_frame), color='#9CA3AF', lw=0.6, label='every frame')
    ax.plot(t, np.exp(smooth), color='black', lw=2.0, label='smoothed 1 s (decides)')
    ax.axhline(np.exp(new), color='#B91C1C', lw=1.4, ls='--', label='cut-off %.2f' % np.exp(new))
    if changed:
        ax.axhline(np.exp(old), color='#D97706', lw=1.4, ls=':', label='old cut-off %.2f' % np.exp(old))
        only_old = (smooth < old) & ~(smooth < new)
        ax.fill_between(t, 0.0, 0.05, where=only_old, color='#D97706', lw=0, transform=ax.get_xaxis_transform(), label='quiet only by old rule')
    ax.set_yscale('log')
    lo, hi = np.percentile(np.exp(per_frame), [0.5, 99.5])
    ax.set_ylim(min(lo * 0.8, np.exp(new) * 0.5), max(hi * 1.15, np.exp(old) * 1.6))
    ticks = [v for v in (0.25, 0.5, 1, 2, 4, 8, 16) if ax.get_ylim()[0] <= v <= ax.get_ylim()[1]]
    ax.set_yticks(ticks)
    ax.set_yticklabels(['%g' % v for v in ticks])
    ax.minorticks_off()
    ax.set_xlim(0, N / FPS)
    ax.set_xlabel('time in this 20 s example (s)')
    ax.set_ylabel('pad motion\n(gray levels)')
    ax.legend(loc='lower left', bbox_to_anchor=(0, 1.0), ncol=6, frameon=False, fontsize=9, borderaxespad=0.2)
    fig.canvas.draw()
    img = cv2.cvtColor(np.asarray(fig.canvas.buffer_rgba()), cv2.COLOR_RGBA2BGR)
    box = ax.get_window_extent()
    y0, y1 = int(H_TRACE - box.y1), int(H_TRACE - box.y0)
    col = lambda i: int(round(box.x0 + (i / (N - 1)) * (box.x1 - box.x0)))
    plt.close(fig)
    return img, col, (y0, y1)


def text(img, s, xy, scale=0.6, color=(255, 255, 255), thick=1):
    cv2.putText(img, s, xy, cv2.FONT_HERSHEY_SIMPLEX, scale, color, thick, cv2.LINE_AA)


def one(name, S):
    short = name.replace('Animal', '')
    new, old = qc.cut_ln(name), qc.OLD_CUT_LN
    wcsv, video = vs.find(name)
    pad, _, anchor, _ = vs.read_trace(wcsv)
    assert np.allclose(pad, S[name]['pad_me']), '%s: trace in the csv differs from the surveyed one' % name
    ln = np.log(np.maximum(pad.astype(float), 1e-6))
    smooth = gaussian_filter1d(ln, FPS)                      # SD 1 s
    first = pick_window(smooth, new, old)
    e_ln, e_sm = ln[first:first + N], smooth[first:first + N]
    print('%s: cut %.2f, example from %.1f s (frame %d), quiet %.1f of 20 s (old rule %.1f)' % (
        short, np.exp(new), first / FPS, first, (e_sm < new).sum() / FPS, (e_sm < old).sum() / FPS), flush=True)
    plot, col, (py0, py1) = trace_image(short, e_ln, e_sm, new, old)
    keys = key_frames(video, first - 1, N + 1)
    ax_, ay_ = np.median(anchor[first:first + N], 0).astype(int)
    fw, fh = vs.size_of(video)
    cx0, cy0 = max(ax_ + FACE[0], 0), max(ay_ + FACE[1], 0)
    cx1, cy1 = min(ax_ + FACE[2], fw), min(ay_ + FACE[3], fh)
    scale = min(800 / (cx1 - cx0), H_TOP / (cy1 - cy0))
    b = vs.BOX['pad']
    out = os.path.join(OUT, short + '.mp4')
    enc = subprocess.Popen([vs.FFMPEG, '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgr24', '-s', '%dx%d' % (W, H_TOP + H_TRACE), '-r', str(FPS), '-i', 'pipe:0',
                            '-c:v', 'libx264', '-preset', 'medium', '-crf', '21', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', out], stdin=subprocess.PIPE)
    prev, change = None, None
    stills, want = [], None
    # still pictures: the quietest and the busiest moments of the example, 3 each, at least 2 s apart
    picks = []
    for order in (np.argsort(e_sm), np.argsort(-e_sm)):
        got = []
        for i in order:
            if 25 <= i < N - 25 and all(abs(i - j) >= 2 * FPS for j in got):
                got.append(int(i))
            if len(got) == 3:
                break
        picks += got
    want = set(picks)
    for k, g in enumerate(frames(video, first - 1, N + 1)):
        blur = cv2.GaussianBlur(g, (0, 0), 1.0).astype(np.float32)
        ax_i, ay_i = anchor[first + max(k - 1, 0)]
        roi = blur[ay_i + b[1]:ay_i + b[3], ax_i + b[0]:ax_i + b[2]]
        if k == 0:
            prev = roi
            continue
        i = k - 1                                            # frame of the example; its value compares it with the frame before / after
        if (first + i) not in keys and (first + i - 1) not in keys:      # compression key frames change the whole picture: hold the last picture
            change = np.clip(np.abs(roi - prev) * GAIN, 0, 255).astype(np.uint8)
        prev = roi
        canvas = np.zeros((H_TOP + H_TRACE, W, 3), np.uint8)
        view = cv2.cvtColor(g[cy0:cy1, cx0:cx1], cv2.COLOR_GRAY2BGR)
        cv2.rectangle(view, (ax_i + b[0] - cx0, ay_i + b[1] - cy0), (ax_i + b[2] - cx0, ay_i + b[3] - cy0), (0, 220, 255), 2)
        view = cv2.resize(view, (int((cx1 - cx0) * scale), int((cy1 - cy0) * scale)), interpolation=cv2.INTER_AREA)
        canvas[:view.shape[0], :view.shape[1]] = view
        text(canvas, short, (12, 28), 0.8, (255, 255, 255), 2)
        text(canvas, 'yellow = whisker-pad box', (12, 54), 0.55, (0, 220, 255))
        x = 830
        text(canvas, 'change in the box since the last frame', (x, 40))
        text(canvas, '(brightened x%d)' % GAIN, (x, 64))
        if change is not None:
            canvas[80:80 + 220, x:x + 440] = cv2.cvtColor(cv2.resize(change, (440, 220), interpolation=cv2.INTER_AREA), cv2.COLOR_GRAY2BGR)
        quiet = e_sm[i] < new
        text(canvas, 'QUIET' if quiet else 'ACTIVE', (x, 380), 1.8, (200, 200, 200) if quiet else (80, 220, 80), 3)
        if old > new:
            text(canvas, 'old rule: %s' % ('quiet' if e_sm[i] < old else 'active'), (x, 425), 0.8, (0, 150, 230), 2)
        text(canvas, 'smoothed 1 s: %.2f   cut-off: %.2f' % (np.exp(e_sm[i]), np.exp(new)), (x, 470))
        text(canvas, 'this frame:    %.2f' % np.exp(e_ln[i]), (x, 500))
        text(canvas, 'time %5.2f s  (video %d:%04.1f)' % (i / FPS, int((first + i) / FPS // 60), ((first + i) / FPS) % 60), (x, 560))
        panel = plot.copy()
        cv2.line(panel, (col(i), py0), (col(i), py1), (0, 0, 220), 2)
        canvas[H_TOP:] = panel
        enc.stdin.write(canvas.tobytes())
        if i in want:
            stills.append((i, view.copy(), change.copy() if change is not None else np.zeros((160, 320), np.uint8)))
    enc.stdin.close()
    if enc.wait():
        raise RuntimeError('ffmpeg failed for ' + out)
    # stills sheet: top row the 3 quietest moments, bottom row the 3 busiest, trace underneath with their times
    by = {i: (v, c) for i, v, c in stills}
    tiles = []
    for n, i in enumerate(picks):
        v, c = by[i]
        t = cv2.resize(v, (W // 3, int(v.shape[0] * (W // 3) / v.shape[1])), interpolation=cv2.INTER_AREA)
        c3 = cv2.cvtColor(cv2.resize(c, (W // 3, W // 6), interpolation=cv2.INTER_AREA), cv2.COLOR_GRAY2BGR)
        t = np.vstack([t, c3])
        text(t, '%d  t = %.1f s  %s' % (n + 1, i / FPS, 'quiet' if e_sm[i] < new else 'active'), (10, 26), 0.8, (0, 220, 255), 2)
        tiles.append(cv2.copyMakeBorder(t[:, 3:-3], 3, 3, 3, 3, cv2.BORDER_CONSTANT, value=(255, 255, 255)))
    panel = plot.copy()
    for n, i in enumerate(picks):
        cv2.line(panel, (col(i), py0), (col(i), py1), (0, 0, 220), 1)
        text(panel, str(n + 1), (col(i) + 3, py0 + 16), 0.55, (0, 0, 220), 2)
    rows = [cv2.resize(np.hstack(tiles[a:a + 3]), (W, tiles[0].shape[0]), interpolation=cv2.INTER_AREA) for a in (0, 3)]
    cv2.imwrite(os.path.join(OUT, short + '_stills.png'), np.vstack(rows + [panel]))


def strip():
    """1630, raw frames 60 ms apart: a moment the old cut-off called quiet (t = 7 s of the example) and one both rules call quiet (t = 19 s)"""
    name, first = 'AnimalRB24_261021_1630', 69450
    wcsv, video = vs.find(name)
    anchor = vs.read_trace(wcsv)[2]
    rows = []
    for label, t in (('t = 7.0 s: old cut-off quiet, new active', 7.0), ('t = 19.0 s: both quiet', 19.0)):
        a = first + int(t * FPS)
        ax_, ay_ = np.median(anchor[a:a + 22], 0).astype(int)
        tiles = []
        for k, g in enumerate(frames(video, a, 22)):
            if k % 3:
                continue
            c = np.clip((g[ay_ - 80:ay_ + 180, ax_ - 40:ax_ + 160].astype(float) - 25) * 3.0, 0, 255).astype(np.uint8)     # brightened, same for both
            c = cv2.resize(c, (300, 390), interpolation=cv2.INTER_CUBIC)
            text(c, '+%d ms' % (20 * k), (6, 20), 0.55, 255)
            tiles.append(cv2.copyMakeBorder(c, 3, 3, 3, 3, cv2.BORDER_CONSTANT, value=255))
        row = np.vstack([np.hstack(tiles[:4]), np.hstack(tiles[4:8])])
        head = np.full((34, row.shape[1]), 255, np.uint8)
        text(head, 'RB24 10-21 1630   ' + label, (6, 24), 0.7, 0, 2)
        rows += [head, row]
    cv2.imwrite(os.path.join(OUT, 'RB24_261021_1630_frame_by_frame.png'), np.vstack(rows))


def main():
    os.makedirs(OUT, exist_ok=True)
    S = np.load(os.path.join(vs.CACHE, 'survey.npz'), allow_pickle=True)['store'].item()
    for name in sys.argv[1:] or RECORDINGS:
        one(name, S)
    strip()


if __name__ == '__main__':
    main()
