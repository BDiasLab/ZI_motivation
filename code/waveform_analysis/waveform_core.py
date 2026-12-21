"""
Peri-event waveform analysis for ZI GABAergic fiber photometry (Figure 3).

Preprocessing reproduces the pipeline in NPM_analysis_optimized.ipynb, which is
what the manuscript Methods describe:
  - drop 1 s at start / 1/3 s at end, trim to equal frames per channel
  - deinterleave LedState 2 (470 nm) and LedState 1 (415 nm isosbestic)
  - biexponential fit to the isosbestic (4th-degree polynomial fallback)
  - robust (Tukey biweight, IRLS) linear alignment of the fitted isosbestic to 470
  - dF/F = 100 * (F470 - fit) / fit, then z-scored across the whole session
  - peri-event segments baseline-normalised by the pre-event mean

Everything below that is new: per-trial waveform parameters and statistics.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.optimize import curve_fit

# ----------------------------------------------------------------------------
# Preprocessing (ported verbatim in behaviour from NPM_analysis_optimized.ipynb)
# ----------------------------------------------------------------------------

def biexponential(x, a, b, c, d):
    return a * np.exp(b * x) + c * np.exp(d * x)


def robust_fit_fast(x, y, n_iter=10):
    """Tukey biweight IRLS linear fit; returns [intercept, slope]."""
    weights = np.ones(len(x))
    slope, intercept = 0.0, float(np.mean(y))
    for _ in range(n_iter):
        sw = np.sum(weights)
        swx = np.sum(weights * x)
        swy = np.sum(weights * y)
        swxx = np.sum(weights * x * x)
        swxy = np.sum(weights * x * y)
        denom = sw * swxx - swx * swx
        if abs(denom) < 1e-10:
            break
        slope = (sw * swxy - swx * swy) / denom
        intercept = (swy - slope * swx) / sw
        residuals = y - (intercept + slope * x)
        mad = np.median(np.abs(residuals - np.median(residuals)))
        if mad < 1e-10:
            break
        u = residuals / (6 * mad)
        weights = np.where(np.abs(u) < 1, (1 - u ** 2) ** 2, 0)
    return np.array([intercept, slope])


def preprocess_session(filepath):
    """Return dict with z-scored dF/F on the 470 timebase plus raw TTL columns."""
    df = pd.read_csv(filepath,
                     usecols=['Timestamp', 'LedState', 'Input0', 'Input1', 'Region0G'])
    arr_ts = df['Timestamp'].values.astype(float)
    framerate = int(round(1 / np.mean(np.diff(arr_ts))))

    raw = df.iloc[framerate:-(framerate // 3)].reset_index(drop=True)
    n_channels = raw['LedState'].nunique()
    trim = len(raw) % n_channels
    if trim:
        raw = raw.iloc[:-trim].reset_index(drop=True)

    m470 = raw['LedState'].values == 2
    m415 = raw['LedState'].values == 1
    data_470 = raw['Region0G'].values[m470].astype(float)
    data_415 = raw['Region0G'].values[m415].astype(float)
    ts_470 = raw['Timestamp'].values[m470].astype(float)

    n = min(len(data_470), len(data_415), len(ts_470))
    data_470, data_415, ts_470 = data_470[:n], data_415[:n], ts_470[:n]

    x_norm = ts_470 - ts_470[0]
    fit_mode = 'biexponential'
    try:
        p0 = [data_415[0] * 0.5, -1e-6, data_415[0] * 0.5, -1e-7]
        popt, _ = curve_fit(biexponential, x_norm, data_415, p0=p0, maxfev=5000)
        fit_values = biexponential(x_norm, *popt)
        if not np.all(np.isfinite(fit_values)):
            raise RuntimeError
    except Exception:
        fit_values = np.polyval(np.polyfit(x_norm, data_415, 4), x_norm)
        fit_mode = 'poly4'

    coeffs = robust_fit_fast(fit_values, data_470)
    lin_fit = fit_values * coeffs[1] + coeffs[0]
    dff = 100 * (data_470 - lin_fit) / lin_fit
    z = (dff - np.mean(dff)) / np.std(dff)

    fs = 1 / np.mean(np.diff(ts_470))  # effective per-channel sampling rate
    return dict(z=z, ts=ts_470, fs=fs, framerate=framerate, fit_mode=fit_mode,
                ttl_ts=raw['Timestamp'].values.astype(float),
                ttl={'Input0': raw['Input0'].values.astype(int),
                     'Input1': raw['Input1'].values.astype(int)})


def event_times(sess, input_col, edge='rising'):
    """Timestamps of TTL transitions on the full (interleaved) timebase."""
    v = sess['ttl'][input_col]
    d = np.diff(v)
    idx = np.flatnonzero(d == 1) + 1 if edge == 'rising' else np.flatnonzero(d == -1) + 1
    return sess['ttl_ts'][idx]


def extract_segments(sess, ev_ts, pre_s, post_s, min_isi=None, target_fs=None,
                     exclude_ts=None):
    """Baseline-normalised peri-event segments, shape (n_trials, n_samples)."""
    z, ts, fs = sess['z'], sess['ts'], sess['fs']
    pre_n, post_n = int(round(pre_s * fs)), int(round(post_s * fs))
    total = pre_n + post_n + 1

    if min_isi is not None and len(ev_ts) > 1:
        keep = np.ones(len(ev_ts), bool)
        gaps = np.diff(ev_ts)
        keep[1:] &= gaps >= min_isi          # nothing too close before
        keep[:-1] &= gaps >= min_isi         # nothing too close after
        ev_ts = ev_ts[keep]

    if exclude_ts is not None and len(exclude_ts):
        ex = np.asarray(exclude_ts, float)
        keep = np.array([not np.any((ex >= t - pre_s) & (ex <= t + post_s))
                         for t in ev_ts], bool)
        ev_ts = ev_ts[keep]

    segs, kept = [], []
    for t in ev_ts:
        i = int(np.searchsorted(ts, t))
        a, b = i - pre_n, i + post_n + 1
        if a < 0 or b > len(z):
            continue
        seg = z[a:b].astype(float).copy()
        if len(seg) != total:
            continue
        seg -= np.mean(seg[:pre_n])
        segs.append(seg)
        kept.append(t)
    t_native = np.linspace(-pre_s, post_s, total)
    if target_fs is not None:
        n_out = int(round((pre_s + post_s) * target_fs)) + 1
        t_out = np.linspace(-pre_s, post_s, n_out)
    else:
        t_out = t_native

    if not segs:
        return np.empty((0, len(t_out))), t_out, np.array([])

    S = np.vstack(segs)
    if target_fs is not None and len(t_out) != len(t_native):
        # linear interpolation onto the common grid; sessions were acquired at
        # 12.5-40 Hz per channel, so a shared timebase is needed to pool them.
        S = np.vstack([np.interp(t_out, t_native, row) for row in S])
    return S, t_out, np.array(kept)
