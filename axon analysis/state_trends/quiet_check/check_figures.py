"""Part 3 of the quiet-state check (2026-11-30): two pages over every usable recording.   No axon data is read.
    dlc-tf python, after video_survey.py and label_check.py:  python check_figures.py
all_distributions.png   the face-motion trace of each recording with the current cut-off and the one relative to its strong movement
stillest_10s.png        pad box on the average picture, and what moves during the recording's stillest 10 s (is the box on the pad, can the mouse be still at all?)
"""
import os
import subprocess

import cv2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d, uniform_filter1d

import video_survey as vs

N = 500                                         # 10 s
CROP = (-340, -310, 330, 320)


def stillest(name, r):
    wcsv, video = vs.find(name)
    pad, _, anchor, _ = vs.read_trace(wcsv)
    sm = gaussian_filter1d(np.log(np.maximum(pad.astype(float), 1e-6)), 50)
    mean = uniform_filter1d(sm, N, mode='nearest')
    margin = 3000                                # not the first / last minute (set-up, take-down)
    first = int(margin + np.argmin(mean[margin:-margin])) - N // 2
    ax, ay = np.median(anchor[first:first + N], 0).astype(int)
    W, H = vs.size_of(video)
    x0, y0 = max(ax + CROP[0], 0), max(ay + CROP[1], 0)
    w, h = min(ax + CROP[2], W) - x0, min(ay + CROP[3], H) - y0
    raw = subprocess.run([vs.FFMPEG, '-v', 'error', '-ss', '%.4f' % ((first - 0.5) / 50.0), '-i', video, '-frames:v', str(N), '-vf',
                          'crop=%d:%d:%d:%d:exact=1,format=gray' % (w, h, x0, y0), '-f', 'rawvideo', 'pipe:1'], capture_output=True, check=True).stdout
    F = np.frombuffer(raw, np.uint8).reshape(-1, h, w)
    G = np.stack([cv2.GaussianBlur(f, (0, 0), 1.0).astype(np.float32) for f in F])
    d = np.abs(np.diff(G, axis=0))
    bx = vs.BOX['pad']
    r0, r1, c0, c1 = ay + bx[1] - y0, ay + bx[3] - y0, ax + bx[0] - x0, ax + bx[2] - x0
    per = d[:, r0:r1, c0:c1].mean((1, 2))
    # leave out each keyframe and the frame after it (codec noise, as the pipeline does); their positions are read from the file, they are irregular in H.264
    probe = subprocess.run([vs.FFMPEG.replace('ffmpeg.exe', 'ffprobe.exe'), '-v', 'error', '-select_streams', 'v:0', '-read_intervals', '%.2f%%+14' % max(first / 50.0 - 1, 0),
                            '-show_entries', 'packet=pts_time,flags', '-of', 'csv=p=0', video], capture_output=True, text=True, check=True).stdout.split()
    keys = {int(round(float(l.split(',')[0]) * 50)) for l in probe if 'K' in l.split(',')[1]}
    keep = np.array([(first + 1 + i) not in keys and (first + i) not in keys for i in range(len(per))])
    return dict(map=d[keep].mean(0), img=F.mean(0), box=(c0, r0, c1 - c0, r1 - r0), level=float(np.exp(sm[first:first + N].mean())), at=first / 50.0,
                check=float(np.corrcoef(per[keep], pad[first + 1:first + len(F)][keep])[0, 1]), diff=float(np.abs(per[keep] - pad[first + 1:first + len(F)][keep]).mean() / per[keep].mean()), dropped=int((~keep).sum()))


def main():
    Z = np.load(os.path.join(vs.CACHE, 'survey.npz'), allow_pickle=True)
    S, usable = Z['store'].item(), sorted(str(u) for u in Z['usable'])
    thr = float(np.exp(np.load(os.path.join(vs.OUT, 'thresholds.npz'))['vigorous']))
    lab = lambda n: '%s %s-%s %s' % (n[6:10], n[13:15], n[15:17], n[-4:])

    # distributions
    fig, axs = plt.subplots(8, 4, figsize=(16, 17))
    for ax, name in zip(axs.flat, usable):
        pad = S[name]['pad_me'].astype(float)
        sm = gaussian_filter1d(np.log(np.maximum(pad, 1e-6)), 50)
        cut = np.log(thr) + np.percentile(sm, 95)
        ax.hist(sm, bins=np.linspace(-1.3, 2, 140), color='#4B6A94')
        ax.axvline(0.5, color='k', ls='--', lw=1.1)
        ax.axvline(cut, color='#D9480F', lw=1.6)
        ax.set_xticks(np.log([0.5, 1, 2, 4])); ax.set_xticklabels(['0.5', '1', '2', '4']); ax.set_yticks([])
        ax.set_title('%s  (edge %.1f)\nquiet %.0f %% -> %.0f %%' % (lab(name), S[name]['pad_edge'], 100 * np.mean(sm < 0.5), 100 * np.mean(sm <= cut)), fontsize=9.5)
        for s in ('top', 'right', 'left'):
            ax.spines[s].set_visible(False)
    for ax in axs.flat[len(usable):]:
        ax.axis('off')
    fig.suptitle('Face motion in every usable recording (gray levels, log scale)\nblack dashed = current cut-off, 1.65 for all;  orange = %.2f x the recording\'s own strong-movement level (95th percentile)\n'
                 '"quiet a %% -> b %%" = share of the recording below the black, then the orange line' % thr, fontsize=12.5, fontweight='bold')
    fig.tight_layout(rect=(0, 0, 1, 0.945))
    fig.savefig(os.path.join(vs.OUT, 'all_distributions.png'), dpi=90)
    plt.close(fig)

    # stillest 10 s
    fig, axs = plt.subplots(8, 8, figsize=(26, 25))
    for ax in axs.flat:
        ax.axis('off')
    lines = []
    for k, name in enumerate(usable):
        m = stillest(name, S[name])
        p95 = float(np.exp(np.percentile(gaussian_filter1d(np.log(np.maximum(S[name]['pad_me'].astype(float), 1e-6)), 50), 95)))
        a, b = axs.flat[2 * k], axs.flat[2 * k + 1]
        a.imshow(m['img'], cmap='gray', vmin=0, vmax=180)
        im = b.imshow(m['map'], cmap='inferno', vmin=0, vmax=4)
        for ax in (a, b):
            ax.add_patch(plt.Rectangle(m['box'][:2], m['box'][2], m['box'][3], fill=False, ec='#22d3ee', lw=1.8))
        a.set_title(lab(name), fontsize=12, fontweight='bold')
        b.set_title('stillest 10 s: %.2f  (%.0f %% of strong)' % (m['level'], 100 * m['level'] / p95), fontsize=11)
        lines.append('%-24s stillest 10 s from %6.0f s: %.2f gray levels, %3.0f %% of strong movement (video check r %.3f, mean difference %.1f %%, %d keyframe pairs frames left out)' % (name.replace('Animal', ''), m['at'], m['level'], 100 * m['level'] / p95, m['check'], 100 * m['diff'], m['dropped']))
        print(lines[-1], flush=True)
    fig.suptitle('Left: average picture with the pad box.  Right: how much each pixel changes during the stillest 10 s of that recording (same colour scale everywhere, 0-4 gray levels)', fontsize=18, fontweight='bold')
    fig.tight_layout(rect=(0, 0, 0.975, 0.975))
    fig.colorbar(im, cax=fig.add_axes([0.98, 0.4, 0.007, 0.2]))
    fig.savefig(os.path.join(vs.OUT, 'stillest_10s.png'), dpi=60)
    open(os.path.join(vs.OUT, 'stillest_10s.txt'), 'w').write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
