"""Shared loading for the saccade analyses restricted to the recordings the experimenter marked pool = yes in the recordings database (notes.csv).

Everything is on the common 5 Hz grid (0.2 s bins).  Bin k relative to a saccade = k * 0.2 s from onset.
"""
import os, sys, csv, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'lc_in_sc'))
from lc_common import *                       # xc, DT, fc style, hboot, animal, short ...
import lc_saccade
import matched_behaviour as mb
import xs_common as xc

DB_DIR = r'Z:\Group Members\Rima\Recordings_DB'
BODY = r'C:\Users\rbondarenko\2P_cache\body_motion'
OUTDIR = os.path.join(AX, 'plots', 'saccade_valid'); CDIR = os.path.join(OUTDIR, 'cache')
for d_ in (OUTDIR, CDIR): os.makedirs(d_, exist_ok=True)
ANIMALS = ('RB22', 'RB23', 'RB24')
TAU_K = np.arange(-15, 21)                    # -3 .. +4 s
GUARD_BEFORE_S, GUARD_AFTER_S = 12.0, 3.0     # saccade used only if no stimulus onset from 12 s before to 3 s after it (project standard)


def k_of(a, b): return np.arange(int(round(a / DT)), int(round(b / DT)) + 1)     # bins a..b s, both ends included


def valid_recordings():
    """recordings with pool = yes in the hand-edited notes table"""
    rows = list(csv.DictReader(open(os.path.join(DB_DIR, 'notes.csv'), encoding='utf-8-sig')))
    return sorted(r['session'] for r in rows if r['pool'].strip().lower() == 'yes')


def animal_of(nm): return nm.replace('Animal', '').split('_')[0]


def grid_mean(t, v, e0, nb):
    """mean of the finite samples (t, v) in every grid bin, NaN where a bin has none"""
    i = np.floor((np.asarray(t, float) - e0) / DT).astype(int); v = np.asarray(v, float)
    ok = (i >= 0) & (i < nb) & np.isfinite(v)
    s = np.bincount(i[ok], v[ok], minlength=nb); c = np.bincount(i[ok], minlength=nb)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(c > 0, s / c, np.nan)


def window_mean(x, anchors, ks, mincov=0.7):
    """mean of x over bins anchor + ks for every anchor; NaN when fewer than mincov of the bins are finite"""
    ii = np.asarray(anchors, int)[:, None] + ks[None, :]
    v = np.full(ii.shape, np.nan); m = (ii >= 0) & (ii < len(x)); v[m] = x[ii[m]]
    n = np.isfinite(v).sum(1)
    out = np.nansum(v, 1) / np.maximum(n, 1); out[n < mincov * len(ks)] = np.nan
    return out


def traces(x, anchors, ks=TAU_K):
    ii = np.asarray(anchors, int)[:, None] + ks[None, :]
    v = np.full(ii.shape, np.nan); m = (ii >= 0) & (ii < len(x)); v[m] = x[ii[m]]
    return v


class V:
    """one recording: axon mean (SD units), behaviour on the grid, saccade bins, state of every bin"""

    def __init__(self, name):
        self.name = name; R = lc_saccade.RecS(name, par=dict(n_sur=0)); mb.get_contrasts(R); X = R.S.X
        self.R, self.nb, self.e0 = R, R.nb, R.e0
        self.sd_P = float(np.nanstd(R.P)); self.P = R.P / self.sd_P                       # 30 s high-passed mean of the signal-like ROIs, in SD of the recording
        self.n_sig = R.n_sig
        self.stim = np.asarray(R.allon, int)
        # stimulus-free bins
        bad = np.zeros(self.nb + 1, int); g_after, g_before = int(round(GUARD_BEFORE_S / DT)), int(round(GUARD_AFTER_S / DT))
        for s in self.stim:                                   # bin x is excluded when s > x - 12 s and s < x + 3 s
            lo, hi = max(0, s - g_before + 1), min(self.nb, s + g_after)
            if hi > lo: bad[lo] += 1; bad[hi] -= 1
        self.free = np.cumsum(bad)[:self.nb] == 0
        # saccades
        ts, amp, dirn, thr = lc_saccade.saccade_table(X)
        b = np.floor((ts - self.e0) / DT).astype(int); keep = (b >= 0) & (b < self.nb)
        self.sacc_all = b[keep]; self.sacc = self.sacc_all[self.free[self.sacc_all]]
        # behaviour for plotting / states
        tc = np.asarray(X['tcam'], float); pbad = np.asarray(X['PupilBad'], float) > 0
        diam = np.sqrt(np.maximum(np.asarray(X['PupilArea'], float), 0)); diam[pbad] = np.nan
        self.diam = grid_mean(tc, diam, self.e0, self.nb)
        self.whisk_on = grid_mean(tc, np.asarray(X['WhiskOn'], float), self.e0, self.nb)   # fraction of the bin classed as whisking (artefact frames are NaN)
        Z = np.load(os.path.join(BODY, name + '.npz')); reg = Z['region'].astype(float)
        if len(reg) != len(tc): raise ValueError('body motion does not fit the recording')
        if abs(int(Z['check_lag'])) > 2 or float(Z['check_r']) < 0.3: raise ValueError('body video alignment check failed')
        hpf = lambda v: v - xc.nsmooth(v, 30.0 / DT)
        zs_ = lambda v: (v - np.nanmean(v)) / np.nanstd(v)
        self.beh = {k: v for k, v in R.beh.items() if v is not None and k != 'arousal'}    # z, 30 s high-passed: pupil, face, whisk, (loco), shift
        for c, rn in enumerate(str(s) for s in Z['names']):
            self.beh['body_' + rn] = hpf(zs_(grid_mean(tc, reg[:, c], self.e0, self.nb)))

    # ---- states, defined for ANY bin (the same rule for saccades and for saccade-free chance moments)
    def whisk_state(self, anchors):
        """1 = whisking (>= 80 % of -1..+1 s), 0 = not whisking (<= 20 %), -1 = mixed or unknown"""
        f = window_mean(self.whisk_on, anchors, k_of(-1.0, 1.0), mincov=0.8)
        return np.where(f >= 0.8, 1, np.where(f <= 0.2, 0, -1))

    def pupil_change(self, anchors):
        """pupil diameter at +1..+2 s minus diameter at -1..-0.2 s, in SD of that same difference over all stimulus-free moments of the recording"""
        if not hasattr(self, '_psd'):
            idx = np.flatnonzero(self.free)
            d = window_mean(self.diam, idx, k_of(1.0, 2.0)) - window_mean(self.diam, idx, k_of(-1.0, -0.2))
            self._psd = float(np.nanstd(d))
        return (window_mean(self.diam, anchors, k_of(1.0, 2.0)) - window_mean(self.diam, anchors, k_of(-1.0, -0.2))) / self._psd

    def pupil_state(self, anchors):
        """1 = dilating (change > +0.5 SD), 0 = about the same (within +-0.5 SD), 2 = constricting (< -0.5 SD), -1 = pupil not measured"""
        c = self.pupil_change(anchors)
        return np.where(~np.isfinite(c), -1, np.where(c > 0.5, 1, np.where(c < -0.5, 2, 0)))
