"""Blind check of the saccade detector (axon analysis/paper_figures/event_triggered.detect_saccades) against the eye video.

  make         build the check set        python check_saccades.py make --session AnimalRB24_261105_1423 --dir <folder>
  label-clips  judge short looping clips  python check_saccades.py label-clips --dir <folder>
  label-video  mark every saccade         python check_saccades.py label-video --dir <folder>
  score        compare with the detector  python check_saccades.py score --dir <folder>

make writes, into <folder>:
  clips\\clip_NNN.npz     shuffled eye clips (0.6 s before to 0.8 s after a marked moment): detected events (spread over the size range),
                         near-misses (peak 100 ms displacement from 2 deg to the threshold) and random other moments
  segments\\segment_N.npz continuous stretches (one per third of the recording) in which every saccade is to be marked
  your_answers.csv, your_marks.csv   what you answer (filled by the viewers; your_answers.csv can also be typed by hand)
  key\\                   what the detector said.  Do not open it before you have finished.
  label_clips.bat, label_video.bat, score.bat, README.txt
No tracking points are drawn, and the viewers never read key\\.  Clips never include blink / bad-pupil moments (the detector ignores those too).
Inputs: the xs export of the session (the eye trace the analyses use) and the cropped eye videos in DLC\\work\\<session>\\eye_results.
"""
import argparse
import csv
import glob
import json
import os
import re
import sys
import time

import cv2
import numpy as np

SCRIPT = os.path.abspath(__file__)
REPO = os.path.dirname(os.path.dirname(os.path.dirname(SCRIPT)))
XS_DIR = r'C:\Users\rbondarenko\2P_cache\xs'
WORK_DIR = r'C:\Users\rbondarenko\DLC\work'

PRE, POST = 30, 40          # frames of a clip before / after the marked frame
HALF = 5                    # the marker is on for +- HALF frames (+-100 ms at 50 fps)
NEAR_MIN_DEG = 2.0
MATCH_S = 0.1               # a mark and a detector onset closer than this are the same saccade
SPEEDS = (0.125, 0.25, 0.5, 1.0)


# ---------------------------------------------------------------- make
def read_eye_csv(path):
    with open(path, newline='') as f:
        r = csv.reader(f)
        general = dict(zip(next(r), next(r)))
        col = next(r).index('pupil_az')
        az = np.array([float(row[col]) for row in r])
    return general, az


def find_offset(csv_az, xs_az):
    """row of the eye csv (= video frame) that holds sample 0 of the stored trace; the trace must be one contiguous stretch of it"""
    n = len(xs_az)
    probe = xs_az[:500]
    for o in range(len(csv_az) - n + 1):
        if np.allclose(csv_az[o:o + len(probe)], probe, atol=1e-3, equal_nan=True) and np.allclose(csv_az[o:o + n], xs_az, atol=1e-3, equal_nan=True):
            return o
    sys.exit('the stored eye trace is not one contiguous stretch of the eye csv: the clips cannot be placed reliably')


def movement_onset(v, i, k):
    """same rule as detect_saccades: fastest frame-to-frame step within (i, i+k], walked back while >= 25 % of it"""
    j = i + 1 + int(np.argmax(v[i + 1:i + k + 1]))
    peak = v[j]
    while j - 1 > i and v[j - 1] >= 0.25 * peak:
        j -= 1
    return j


def pick(cands, n, chosen, rng, min_gap=75):
    """up to n of cands in random order, at least min_gap frames from everything already chosen"""
    out = []
    for c in rng.permutation(np.asarray(cands, int)):
        if len(out) == n:
            break
        if all(abs(int(c) - o) >= min_gap for o in chosen + out):
            out.append(int(c))
    chosen += out
    return out


def read_frames(videos, need, box):
    """grayscale crops of the video rows in `need` (rows counted across the part files); every file is decoded front to back"""
    x0, y0, x1, y1 = box
    out, row = {}, 0
    for path in videos:
        cap = cv2.VideoCapture(path)
        while cap.grab():
            if row in need:
                ok, f = cap.retrieve()
                if not ok:
                    sys.exit('could not decode frame %d of %s' % (row, path))
                out[row] = cv2.cvtColor(f[y0:y1, x0:x1], cv2.COLOR_BGR2GRAY)
            row += 1
        cap.release()
        print('  read', os.path.basename(path), '(%d frames so far)' % row, flush=True)
    return out, row


def write_csv(path, header, rows):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def make(args):
    import scipy.io as sio
    from scipy.ndimage import median_filter
    sys.path.insert(0, os.path.join(REPO, 'axon analysis', 'paper_figures'))
    from event_triggered import detect_saccades

    out = os.path.abspath(args.dir)
    if read_answers(out) and any(a for a, _ in read_answers(out).values()) or read_marks(out):
        sys.exit('%s already holds answers: choose another folder (nothing was changed)' % out)
    for sub in ('clips', 'segments', 'key'):
        os.makedirs(os.path.join(out, sub), exist_ok=True)
    rng = np.random.default_rng(args.seed)

    m = sio.loadmat(args.xs or os.path.join(XS_DIR, args.session + '_xs.mat'), squeeze_me=True)
    tc = np.asarray(m['tcam'], float)
    ae = np.asarray(m['PupilAzElRaw'], float)
    bad = np.asarray(m['PupilBad'], float) > 0
    n = len(tc)
    dt = float(np.median(np.diff(tc)))
    if not np.all(np.diff(tc) > 0) or abs(dt - 0.02) > 0.002:
        sys.exit('expected a monotonic 50 Hz camera clock')

    eye_dir = os.path.join(WORK_DIR, args.session, 'eye_results')
    general, csv_az = read_eye_csv(os.path.join(eye_dir, args.session + '_eye.csv'))
    off = find_offset(csv_az, ae[0])
    videos = sorted(glob.glob(os.path.join(eye_dir, args.session + '_eye_[0-9]*[0-9].mp4')))

    ts, thr, t0 = detect_saccades(tc, ae[0], ae[1], bad, return_window=True)
    onset = np.searchsorted(tc, ts)
    win0 = np.searchsorted(tc, t0)

    # the detector's displacement trace, for the sizes and the near-misses
    a = median_filter(np.where(np.isfinite(ae[0]), ae[0], np.nanmedian(ae[0])), 5)
    e = median_filter(np.where(np.isfinite(ae[1]), ae[1], np.nanmedian(ae[1])), 5)
    k = max(1, int(round(0.1 / dt)))
    d = np.concatenate([np.hypot(a[k:] - a[:-k], e[k:] - e[:-k]), np.zeros(k)])
    v = np.concatenate([[0.0], np.hypot(np.diff(a), np.diff(e))])
    badm = np.convolve(bad.astype(float), np.ones(int(0.5 / dt) | 1), 'same') > 0
    size = np.array([d[i:i + k].max() for i in win0])

    gap = np.concatenate([[False], np.diff(tc) > 1.5 * dt])
    ngap = np.concatenate([[0], np.cumsum(gap)])

    def valid(i):
        return i - PRE >= 1 and i + POST < n and not badm[i] and ngap[i + POST] == ngap[i - PRE + 1]

    # near-misses: peaks of the displacement between NEAR_MIN_DEG and the threshold, away from anything above it
    blocked = badm.copy()
    for i in np.where(d >= thr)[0]:
        blocked[max(0, i - 25):i + 26] = True
    cand = np.where((d >= NEAR_MIN_DEG) & (d < thr) & ~blocked)[0]
    taken = np.zeros(n, bool)
    near_mark, near_size = [], []
    for i in cand[np.argsort(-d[cand])]:
        if not taken[i] and i + k + 1 < n:
            near_mark.append(movement_onset(v, i, k))
            near_size.append(d[i])
            taken[max(0, i - 25):i + 26] = True

    chosen = []
    det_ok = [j for j in range(len(onset)) if valid(onset[j])]
    by_size = np.array_split(np.array(det_ok)[np.argsort(size[det_ok])], 5)
    det_pick = []
    for q, group in enumerate(by_size):
        want = args.n_detected // 5 + (q < args.n_detected % 5)
        det_pick += pick(onset[group], want, chosen, rng)
    near_pick = pick([i for i in near_mark if valid(i)], args.n_near, chosen, rng)
    busy = np.zeros(n, bool)
    for i in list(onset) + near_mark:
        busy[max(0, i - 15):i + 16] = True
    rand_pool = [i for i in range(PRE + 1, n - POST - 1) if not busy[i] and valid(i)]
    rand_pick = pick(rand_pool, args.n_random, chosen, rng)

    size_of = {int(onset[j]): float(size[j]) for j in range(len(onset))}
    size_of.update({int(i): float(s) for i, s in zip(near_mark, near_size) if int(i) not in size_of})
    items = [('detected', i) for i in det_pick] + [('near_miss', i) for i in near_pick] + [('random', i) for i in rand_pick]
    items = [items[j] for j in rng.permutation(len(items))]

    seg_n = int(round(args.segment_s / dt))
    first = int(round(60 / dt))
    edges = np.linspace(first, n - 1, args.segments + 1).astype(int)
    seg_start = [int(rng.integers(edges[s], edges[s + 1] - seg_n)) for s in range(args.segments)]

    # eye crop around the median eye outline
    cx, cy = float(general['eye_center_x']), float(general['eye_center_y'])
    w, h = float(general['eye_width']), float(general['eye_height'])
    side = int(general['crop_size'])
    box = (max(0, int(cx - 0.65 * w)), max(0, int(cy - 0.75 * h)), min(side, int(cx + 0.65 * w)), min(side, int(cy + 0.75 * h)))

    need = set()
    for _, i in items:
        need.update(range(i - PRE + off, i + POST + off))
    for s in seg_start:
        need.update(range(s + off, s + seg_n + off))
    print('reading %d video frames ...' % len(need), flush=True)
    frames, total = read_frames(videos, need, box)
    if total != len(csv_az) or len(frames) != len(need):
        sys.exit('video frames (%d) and eye csv rows (%d) differ: the clips cannot be placed reliably' % (total, len(csv_az)))

    key = []
    for rank, (stratum, i) in enumerate(items, 1):
        name = 'clip_%03d' % rank
        np.savez_compressed(os.path.join(out, 'clips', name + '.npz'), frames=np.stack([frames[r + off] for r in range(i - PRE, i + POST)]))
        key.append([name, stratum, i, '%.3f' % tc[i], '%.2f' % size_of[i] if i in size_of and stratum != 'random' else ''])
    for s, start in enumerate(seg_start, 1):
        np.savez_compressed(os.path.join(out, 'segments', 'segment_%d.npz' % s), frames=np.stack([frames[r + off] for r in range(start, start + seg_n)]))

    sample = np.stack([frames[r] for r in sorted(frames)[::97]])
    lo, hi = np.percentile(sample, [0.5, 99.0])

    write_csv(os.path.join(out, 'key', 'clips.csv'), ['clip', 'stratum', 'sample', 'time_s', 'size_deg'], key)
    write_csv(os.path.join(out, 'key', 'detector_onsets.csv'), ['sample', 'time_s', 'size_deg'], [[int(i), '%.3f' % tc[i], '%.2f' % s] for i, s in zip(onset, size)])
    write_csv(os.path.join(out, 'key', 'segments.csv'), ['segment', 'start_sample', 'n_frames'], [[s, start, seg_n] for s, start in enumerate(seg_start, 1)])
    np.save(os.path.join(out, 'key', 'bad_mask.npy'), badm)
    json.dump(dict(session=args.session, video_row_of_sample0=off, fps=1 / dt, threshold_deg=float(thr), n_detected_total=len(onset), n_near_total=len(near_mark),
                   pass_precision=args.pass_precision, seed=args.seed, made=time.strftime('%Y-%m-%d %H:%M')),
              open(os.path.join(out, 'key', 'config.json'), 'w'), indent=1)
    json.dump(dict(lo=float(lo), hi=float(max(hi, lo + 20)), pre=PRE, half=HALF, fps=1 / dt), open(os.path.join(out, 'display.json'), 'w'))
    write_answers(out, {r[0]: ('', '') for r in key})
    write_csv(os.path.join(out, 'your_marks.csv'), ['segment', 'frame'], [])
    write_launchers(out, args.session, len(key), args.segments, args.segment_s, args.pass_precision)
    print('wrote %d clips and %d x %g s of continuous video to %s' % (len(key), args.segments, args.segment_s, out))


def write_launchers(out, session, n_clips, n_seg, seg_s, pass_precision):
    py = sys.executable
    for bat, cmd in (('label_clips.bat', 'label-clips'), ('label_video.bat', 'label-video'), ('score.bat', 'score')):
        with open(os.path.join(out, bat), 'w') as f:
            f.write('@echo off\n"%s" "%s" %s --dir "%%~dp0."\n%s' % (py, SCRIPT, cmd, 'pause\n'))
    with open(os.path.join(out, 'README.txt'), 'w') as f:
        f.write("""Saccade detector check, %s

Pass mark (fixed before anything was looked at): at least %d %% of the detected events you can judge are real saccades.
Do not open the key folder until you have finished.

1) label_clips.bat   %d clips, each loops. Question for every clip:
      "Did the eye make a saccade (a quick jump of the pupil against the bright reflection) WHILE THE FRAME WAS YELLOW?"
   y = yes   n = no   u = unsure          (answers are saved at once; you can stop and continue later)
   space = pause   , and . = one frame back / forward   s = speed   + - = brightness   b / f = previous / next clip   q = quit

2) label_video.bat   %d stretches of %g s. Mark EVERY saccade.
   space = play / pause. When you see one: pause, step with , . to the FIRST frame in which the eye has moved, press m.
   m = mark / remove the mark on this frame (while playing, m only pauses)
   , . = 1 frame   [ ] = 10 frames   s = speed   + - = brightness   d = this stretch is finished   n / p = next / previous stretch   q = quit
   Only stretches marked finished (d) are scored.

3) score.bat   prints the result and writes results.txt.
""" % (session, round(100 * pass_precision), n_clips, n_seg, seg_s))


# ---------------------------------------------------------------- answers
def rows_of(path):
    """lines of a small csv split on ',' and ';' (Excel with a ';' list separator mixes them)"""
    if not os.path.exists(path):
        return []
    with open(path, newline='', encoding='utf-8-sig', errors='replace') as f:
        return [[c.strip().strip('"').strip() for c in re.split('[,;]', line.rstrip('\r\n'))] for line in f][1:]


def read_answers(out):
    words = {'y': 'y', 'yes': 'y', 'n': 'n', 'no': 'n', 'u': 'u', '?': 'u', 'unsure': 'u'}
    res = {}
    for r in rows_of(os.path.join(out, 'your_answers.csv')):
        if not r or not r[0].startswith('clip_'):
            continue
        rest = [c for c in r[1:] if c]
        if rest and rest[0].lower() in words:
            res[r[0]] = (words[rest[0].lower()], ' '.join(rest[1:]))
        else:
            res[r[0]] = ('', ' '.join(rest))
    return res


def save_safely(path, header, rows):
    try:
        write_csv(path + '.tmp', header, rows)
        os.replace(path + '.tmp', path)
        return True
    except PermissionError:
        print('NOT SAVED: close %s in Excel, then press a key again' % os.path.basename(path), flush=True)
        return False


def write_answers(out, ans):
    return save_safely(os.path.join(out, 'your_answers.csv'), ['clip', 'saccade (y/n/u)', 'note'], [[c, a, note] for c, (a, note) in sorted(ans.items())])


def read_marks(out):
    marks = {}
    for r in rows_of(os.path.join(out, 'your_marks.csv')):
        if len(r) >= 2 and r[0].isdigit() and r[1].isdigit():
            marks.setdefault(int(r[0]), set()).add(int(r[1]))
    return marks


# ---------------------------------------------------------------- viewers
def draw(img, disp, gain, yellow, lines, cursor, n, spans=(), ticks=(), dim=False):
    x = np.clip((img.astype(np.float32) - disp['lo']) * (255.0 / (disp['hi'] - disp['lo'])) * gain, 0, 255).astype(np.uint8)
    scale = 620.0 / x.shape[0]
    big = cv2.resize(x, None, fx=scale, fy=scale, interpolation=cv2.INTER_CUBIC)
    if dim:
        big = (big * 0.15).astype(np.uint8)
    big = cv2.cvtColor(big, cv2.COLOR_GRAY2BGR)
    colour = (0, 220, 255) if yellow else (50, 50, 50)
    big = cv2.copyMakeBorder(big, 12, 12, 12, 12, cv2.BORDER_CONSTANT, value=colour)
    w = big.shape[1]
    panel = np.zeros((40 + 24 * len(lines), w, 3), np.uint8)
    px = lambda i: int(12 + (w - 24) * i / max(1, n - 1))
    cv2.rectangle(panel, (12, 12), (w - 12, 22), (70, 70, 70), -1)
    for a, b in spans:
        cv2.rectangle(panel, (px(a), 12), (px(b), 22), (0, 220, 255), -1)
    for i in ticks:
        cv2.line(panel, (px(i), 4), (px(i), 30), (0, 255, 0), 2)
    cv2.line(panel, (px(cursor), 6), (px(cursor), 28), (255, 255, 255), 2)
    for j, text in enumerate(lines):
        cv2.putText(panel, text, (12, 52 + 24 * j), cv2.FONT_HERSHEY_SIMPLEX, 0.5, (220, 220, 220), 1, cv2.LINE_AA)
    return np.vstack([big, panel])


def get_key(window, delay_ms):
    """pressed key as a lower-case character ('' if none), or None when the window was closed"""
    k = cv2.waitKeyEx(max(1, int(delay_ms)))
    if cv2.getWindowProperty(window, cv2.WND_PROP_VISIBLE) < 1:
        return None
    if k == -1:
        return ''
    return 'esc' if k == 27 else chr(k & 0xFF).lower()


def label_clips(args):
    out = os.path.abspath(args.dir)
    disp = json.load(open(os.path.join(out, 'display.json')))
    ans = read_answers(out)
    names = sorted(ans)
    todo = [j for j, c in enumerate(names) if not ans[c][0]]
    i = todo[0] if todo else 0
    speed, gain, window = 1, 1.0, 'saccade clips'
    cv2.namedWindow(window, cv2.WINDOW_AUTOSIZE)
    while True:
        frames = np.load(os.path.join(out, 'clips', names[i] + '.npz'))['frames']
        n, m = len(frames), disp['pre']
        t, paused, hold, moved = 0, False, 0, False
        while not moved:
            delay = 1000.0 / (disp['fps'] * SPEEDS[speed])
            done = sum(1 for c in names if ans[c][0])
            said = {'y': 'YES', 'n': 'no', 'u': 'unsure', '': '-'}[ans[names[i]][0]]
            lines = ['%s of %d    answered %d    your answer: %s' % (names[i], len(names), done, said),
                     'saccade while the frame is YELLOW?   y / n / u',
                     'space pause   , . step   s speed (%gx)   + - brightness   b f clip   q quit' % SPEEDS[speed]]
            yellow = hold == 0 and abs(t - m) <= disp['half']
            cv2.imshow(window, draw(frames[t], disp, gain, yellow, lines, t, n, spans=[(m - disp['half'], m + disp['half'])], dim=hold > 0))
            key = get_key(window, delay)
            if key is None or key in ('q', 'esc'):
                cv2.destroyAllWindows()
                print('%d of %d clips answered' % (done, len(names)))
                return
            if key in ('y', 'n', 'u'):
                ans[names[i]] = (key, ans[names[i]][1])
                write_answers(out, ans)
                later = [j for j in range(len(names)) if not ans[names[j]][0]]
                if not later:
                    cv2.destroyAllWindows()
                    print('all %d clips answered' % len(names))
                    return
                i = next((j for j in later if j > i), later[0])
                moved = True
            elif key == 'b':
                i, moved = max(0, i - 1), True
            elif key == 'f':
                i, moved = min(len(names) - 1, i + 1), True
            elif key == ' ':
                paused, hold = not paused, 0
            elif key in (',', '.'):
                paused, hold = True, 0
                t = int(np.clip(t + (1 if key == '.' else -1), 0, n - 1))
            elif key == 's':
                speed = (speed + 1) % len(SPEEDS)
            elif key in ('+', '='):
                gain *= 1.15
            elif key == '-':
                gain /= 1.15
            elif key == '' and not paused:
                # a dimmed gap between repeats, so that the jump from the last to the first frame is not taken for an eye movement
                if hold > 0:
                    hold -= 1
                    t = 0 if hold == 0 else t
                elif t == n - 1:
                    hold = max(1, int(round(500 / delay)))
                else:
                    t += 1


def label_video(args):
    out = os.path.abspath(args.dir)
    disp = json.load(open(os.path.join(out, 'display.json')))
    segs = sorted(int(re.findall(r'segment_(\d+)', p)[-1]) for p in glob.glob(os.path.join(out, 'segments', 'segment_*.npz')))
    marks = read_marks(out)
    state_path = os.path.join(out, 'your_progress.json')
    state = json.load(open(state_path)) if os.path.exists(state_path) else {}
    for s in segs:
        marks.setdefault(s, set())
        state.setdefault(str(s), dict(done=False, frame=0))
    cur = next((j for j, s in enumerate(segs) if not state[str(s)]['done']), 0)
    speed, gain, window = 1, 1.0, 'saccade marking'
    cv2.namedWindow(window, cv2.WINDOW_AUTOSIZE)

    def save():
        save_safely(os.path.join(out, 'your_marks.csv'), ['segment', 'frame'], [[s, f] for s in segs for f in sorted(marks[s])])
        json.dump(state, open(state_path, 'w'))

    while True:
        s = segs[cur]
        frames = np.load(os.path.join(out, 'segments', 'segment_%d.npz' % s))['frames']
        n = len(frames)
        t, paused, moved = min(state[str(s)]['frame'], n - 1), True, False
        while not moved:
            delay = 1000.0 / (disp['fps'] * SPEEDS[speed])
            here = t in marks[s]
            lines = ['stretch %d of %d %s   %.2f / %.0f s   marks: %d %s' % (cur + 1, len(segs), '(FINISHED)' if state[str(s)]['done'] else '', t / disp['fps'], n / disp['fps'], len(marks[s]),
                                                                          '   << THIS FRAME IS MARKED' if here else ''),
                     'space play/pause   , . 1 frame   [ ] 10 frames   m mark   d finished',
                     's speed (%gx)   + - brightness   n p stretch   q quit' % SPEEDS[speed]]
            cv2.imshow(window, draw(frames[t], disp, gain, here, lines, t, n, ticks=marks[s]))
            start = time.perf_counter()
            key = get_key(window, 30 if paused else delay)
            state[str(s)]['frame'] = t
            if key is None or key in ('q', 'esc'):
                save()
                cv2.destroyAllWindows()
                print('stretches finished: %d of %d' % (sum(state[str(x)]['done'] for x in segs), len(segs)))
                return
            if key == ' ':
                paused = not paused
            elif key in (',', '.', '[', ']'):
                paused = True
                t = int(np.clip(t + {',': -1, '.': 1, '[': -10, ']': 10}[key], 0, n - 1))
            elif key == 'm':
                if paused:
                    marks[s] ^= {t}
                    save()
                else:
                    paused = True
            elif key == 'd':
                state[str(s)]['done'] = not state[str(s)]['done']
                save()
            elif key in ('n', 'p'):
                save()
                cur = int(np.clip(cur + (1 if key == 'n' else -1), 0, len(segs) - 1))
                moved = True
            elif key == 's':
                speed = (speed + 1) % len(SPEEDS)
            elif key in ('+', '='):
                gain *= 1.15
            elif key == '-':
                gain /= 1.15
            elif key == '' and not paused:
                if t < n - 1:
                    t += 1
                else:
                    paused = True
                time.sleep(max(0.0, delay / 1000.0 - (time.perf_counter() - start)))


# ---------------------------------------------------------------- score
def wilson(k, n, z=1.96):
    if n == 0:
        return float('nan'), float('nan')
    p, den = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / den, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return mid - half, mid + half


def frac(k, n):
    if n == 0:
        return 'nothing judged'
    lo, hi = wilson(k, n)
    return '%d of %d = %.0f%%  (95%% interval %.0f-%.0f%%)' % (k, n, 100 * k / n, 100 * lo, 100 * hi)


def match(marks, dets, tol):
    """one-to-one pairs (mark, detection), closest first"""
    pairs = sorted((abs(a - b), i, j) for i, a in enumerate(marks) for j, b in enumerate(dets) if abs(a - b) <= tol)
    um, ud, res = set(), set(), []
    for _, i, j in pairs:
        if i not in um and j not in ud:
            um.add(i)
            ud.add(j)
            res.append((marks[i], dets[j]))
    return res


def score(args):
    out = os.path.abspath(args.dir)
    kd = os.path.join(out, 'key')
    cfg = json.load(open(os.path.join(kd, 'config.json')))
    key = list(csv.DictReader(open(os.path.join(kd, 'clips.csv'), newline='')))
    ans = read_answers(out)
    text = []
    say = text.append
    say('Saccade detector check, %s   (threshold %.1f deg, %d detected events in the recording)' % (cfg['session'], cfg['threshold_deg'], cfg['n_detected_total']))

    def tally(rows):
        a = [ans.get(r['clip'], ('', ''))[0] for r in rows]
        return a.count('y'), a.count('n'), a.count('u'), a.count('')

    say('\nCLIPS')
    det = [r for r in key if r['stratum'] == 'detected']
    y, no, u, miss = tally(det)
    say('detected events:  yes %d   no %d   unsure %d   not answered %d' % (y, no, u, miss))
    say('  real saccades among those you could judge:  %s' % frac(y, y + no))
    say('  counting "unsure" as not real:              %s' % frac(y, y + no + u))
    if y + no:
        ok = y / (y + no) >= cfg['pass_precision']
        say('  pass mark %.0f%% fixed in advance:  %s%s' % (100 * cfg['pass_precision'], 'PASS' if ok else 'FAIL', '   (clips still unanswered: not final)' if miss else ''))
        order = sorted(det, key=lambda r: float(r['size_deg']))
        say('  by size:')
        for group in np.array_split(np.arange(len(order)), 3):
            rows = [order[j] for j in group]
            gy, gn, _, _ = tally(rows)
            say('    %.1f-%.1f deg:  %s' % (float(rows[0]['size_deg']), float(rows[-1]['size_deg']), frac(gy, gy + gn)))
    near = [r for r in key if r['stratum'] == 'near_miss']
    y, no, u, miss = tally(near)
    say('near-misses (%.0f deg to the threshold):  yes %d   no %d   unsure %d   not answered %d' % (NEAR_MIN_DEG, y, no, u, miss))
    if y + no:
        say('  real saccades the threshold drops:  %s  ->  about %.0f of the %d near-misses in the recording' % (frac(y, y + no), cfg['n_near_total'] * y / (y + no), cfg['n_near_total']))
    rnd = [r for r in key if r['stratum'] == 'random']
    y, no, u, miss = tally(rnd)
    say('random other moments:  yes %d   no %d   unsure %d   not answered %d' % (y, no, u, miss))
    say('  (a control for your own "yes" rate; far too few to measure how many saccades are missed - the continuous video does that)')

    say('\nCONTINUOUS VIDEO (finished stretches only)')
    fps = cfg['fps']
    state_path = os.path.join(out, 'your_progress.json')
    state = json.load(open(state_path)) if os.path.exists(state_path) else {}
    segs = [r for r in csv.DictReader(open(os.path.join(kd, 'segments.csv'), newline='')) if state.get(r['segment'], {}).get('done')]
    if not segs:
        say('none finished yet')
    else:
        dets_all = np.array([int(r['sample']) for r in csv.DictReader(open(os.path.join(kd, 'detector_onsets.csv'), newline=''))])
        badm = np.load(os.path.join(kd, 'bad_mask.npy'))
        marks = read_marks(out)
        tol = int(round(MATCH_S * fps))
        n_mark = n_det = n_blink = n_close = 0
        pairs = []
        for r in segs:
            a, ln = int(r['start_sample']), int(r['n_frames'])
            mk_all = sorted(a + f for f in marks.get(int(r['segment']), ()))
            mk = [x for x in mk_all if not badm[x]]
            n_blink += len(mk_all) - len(mk)
            dets = [int(x) for x in dets_all if a <= x < a + ln]
            p = match(mk, dets, tol)
            matched = {x for x, _ in p}
            n_close += sum(1 for j, x in enumerate(mk) if x not in matched and j and x - mk[j - 1] <= 0.5 * fps)
            pairs += p
            n_mark += len(mk)
            n_det += len(dets)
        say('stretches scored: %d' % len(segs))
        say('your saccades the detector found:      %s' % frac(len(pairs), n_mark))
        say('detector events you had marked too:    %s' % frac(len(pairs), n_det))
        if pairs:
            lag = np.array([1000 * (b - x) / fps for x, b in pairs])
            say('onset, detector minus yours:  median %+.0f ms, middle 90%% from %+.0f to %+.0f ms' % (np.median(lag), np.percentile(lag, 5), np.percentile(lag, 95)))
        say('of your saccades it missed, %d came within 0.5 s of your previous one (the detector skips these by design)' % n_close)
        if n_blink:
            say('%d of your marks fell in blink / bad-pupil stretches, which the detector excludes; they are not counted above' % n_blink)
    res = '\n'.join(text)
    print(res)
    with open(os.path.join(out, 'results.txt'), 'w') as f:
        f.write(res + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    m = sub.add_parser('make')
    m.add_argument('--session', required=True)
    m.add_argument('--dir', required=True)
    m.add_argument('--xs', help='xs export with tcam / PupilAzElRaw / PupilBad (default: %s\\<session>_xs.mat)' % XS_DIR)
    m.add_argument('--seed', type=int, default=0)
    m.add_argument('--n-detected', type=int, default=50)
    m.add_argument('--n-near', type=int, default=25)
    m.add_argument('--n-random', type=int, default=25)
    m.add_argument('--segments', type=int, default=3)
    m.add_argument('--segment-s', type=float, default=60.0)
    m.add_argument('--pass-precision', type=float, default=0.9)
    m.set_defaults(func=make)
    for name, func in (('label-clips', label_clips), ('label-video', label_video), ('score', score)):
        p = sub.add_parser(name)
        p.add_argument('--dir', required=True)
        p.set_defaults(func=func)
    args = ap.parse_args()
    args.func(args)


if __name__ == '__main__':
    main()
