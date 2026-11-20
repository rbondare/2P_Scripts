"""Shared helpers of the 'LC axons in SC: what can be explored further' analyses (axon analysis/lc_in_sc, 2026-11-20).
Reuses the infrastructure of recording_figures / rb24_recordings / cross_session / paper_figures (same dF/F recipe, same grid, same event definitions).
Outputs: plots/lc_in_sc/ (figures), plots/lc_in_sc/cache (per-session pickles).
Regime split (user is checking 11-06 himself/herself): clean = recordings up to 2026-11-05 (pooled), late = 2026-11-06 and later (drawn hollow, never pooled).
"""
import os, sys, re, glob, pickle, zlib, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
AX = os.path.dirname(HERE)
for p in (os.path.join(AX, 'recording_figures'), os.path.join(AX, 'rb24_recordings'), os.path.join(AX, 'cross_session'), os.path.join(AX, 'paper_figures'), HERE):
    if p not in sys.path: sys.path.insert(0, p)
import xs_common_path  # noqa
from rb24_common import *                 # Sess, xc, meta, DT, ...  (xc.XS_DIR -> fresh xs files)
import fig_common as fc                   # style, colours, hboot, sign_flip_p
from fig_common import (plt, MM, W1, W2, INK, MUTED, FAINT, C_SIG, C_NOISE, C_REJ, C_BEH, plabel, hboot, sign_flip_p, animal, short, fmt_p, MARK)
import stim_response as sr
import event_triggered as et

OUT = os.path.join(AX, 'plots', 'lc_in_sc'); CACHE = os.path.join(OUT, 'cache')
for d in (OUT, CACHE): os.makedirs(d, exist_ok=True)
C_ACC = '#1F5FBF'; C_EXP = '#B3261E'; C_REC = '#2E7D6B'
LATE_FROM = '261106'


def usable():
    txt = open(os.path.join(AX, 'plots', 'recording_pages', 'INDEX.md'), encoding='utf-8').read().split('## No page')[0]
    return ['Animal' + m for m in re.findall(r'\| \[(RB\d+_\d+_\d+)\]', txt)]


def date_of(nm): return nm.replace('Animal', '').split('_')[1]
def is_late(nm): return date_of(nm) >= LATE_FROM
def clean_sessions(): return [n for n in usable() if not is_late(n)]


def savefig(fig, name, dpi=200):
    for ext in ('png', 'pdf'): fig.savefig(os.path.join(OUT, name + '.' + ext), facecolor='white', dpi=dpi)
    plt.close(fig); print('saved', name, flush=True)


def stim_onsets(X):
    """(on_t, on_key, on_blk) of the finished blocks of a session"""
    on_t = np.atleast_1d(np.asarray(X['on_t'], float)); on_key = np.atleast_1d(np.asarray(X['on_key'])).astype(str); on_blk = np.atleast_1d(np.asarray(X['on_blk'], int))
    if len(on_t) == 0: return on_t, on_key, on_blk
    binter = np.atleast_1d(np.asarray(X['blk_interrupted'], float)).astype(bool); keep = np.isfinite(on_t) & ~binter[on_blk - 1]
    return on_t[keep], on_key[keep], on_blk[keep]


def corr_rows(Rm, y, minn=300):
    ok = np.isfinite(y); out = np.full(len(Rm), np.nan)
    for i, r in enumerate(Rm):
        m = ok & np.isfinite(r)
        if m.sum() > minn and np.nanstd(r[m]) > 0: out[i] = np.corrcoef(r[m], y[m])[0, 1]
    return out


def shifted(y, lag_s):
    k = int(round(lag_s / DT)); b = np.full_like(y, np.nan)
    if k >= 0: b[:len(y) - k] = y[k:]
    else: b[-k:] = y[:len(y) + k]
    return b


def zs(v): v = np.asarray(v, float); return (v - np.nanmean(v)) / np.nanstd(v)
def lc_save(obj, name): pickle.dump(obj, open(os.path.join(CACHE, name + '.pkl'), 'wb'))
def lc_load(name): return pickle.load(open(os.path.join(CACHE, name + '.pkl'), 'rb'))
def rng_for(*parts): return np.random.default_rng(zlib.crc32('_'.join(str(p) for p in parts).encode()))
