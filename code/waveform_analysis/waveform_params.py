"""Per-trial waveform parameters and statistics for peri-event photometry traces."""
import numpy as np
from scipy.optimize import curve_fit
from scipy import stats


def _first_run(mask, min_run):
    """Index of the start of the first run of >= min_run True values."""
    if mask.size == 0:
        return None
    padded = np.concatenate(([0], mask.view(np.int8), [0]))
    d = np.diff(padded)
    starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    for s, e in zip(starts, ends):
        if e - s >= min_run:
            return int(s)
    return None


def waveform_parameters(seg, t, baseline_sd, min_run=3, sd_thresh=2.0):
    """
    Parameters of one baseline-normalised peri-event trace.

    seg           : 1-D trace, already baseline-subtracted
    t             : matching time vector (s), event at t = 0
    baseline_sd   : SD of this trial's pre-event window (in z units)
    min_run       : consecutive samples required for a threshold crossing
    sd_thresh     : crossing threshold in baseline SDs
    """
    post = t >= 0
    tp, yp = t[post], seg[post]
    dt = float(np.mean(np.diff(t)))
    out = {k: np.nan for k in (
        'peak_amp', 'peak_latency', 'onset_latency', 'rise_10_90',
        'half_decay', 'decay_tau', 'fwhm', 'auc', 'auc_per_s',
        'return_to_baseline', 'mean_post', 'responder')}

    if yp.size < 3:
        return out

    out['auc'] = float(np.trapezoid(yp, tp))
    out['auc_per_s'] = out['auc'] / (tp[-1] - tp[0])
    out['mean_post'] = float(np.mean(yp))

    k = int(np.argmax(yp))
    out['peak_amp'] = float(yp[k])
    out['peak_latency'] = float(tp[k])

    thr = sd_thresh * baseline_sd if np.isfinite(baseline_sd) and baseline_sd > 0 else np.nan
    if np.isfinite(thr):
        i = _first_run(yp >= thr, min_run)
        out['responder'] = int(i is not None)
        if i is not None:
            out['onset_latency'] = float(tp[i])

    peak = yp[k]
    if peak > 0:
        # rise: 10% -> 90% of peak, searching backwards from the peak
        pre_peak = yp[:k + 1]
        try:
            i10 = int(np.flatnonzero(pre_peak <= 0.10 * peak)[-1])
            i90 = int(np.flatnonzero(pre_peak >= 0.90 * peak)[0])
            if i90 > i10:
                out['rise_10_90'] = float(tp[i90] - tp[i10])
        except IndexError:
            pass

        # half-decay: first post-peak sample at or below 50% of peak
        after = yp[k:]
        below = np.flatnonzero(after <= 0.5 * peak)
        if below.size:
            out['half_decay'] = float(tp[k + below[0]] - tp[k])
            # FWHM: needs the half-max crossing on the rising side too
            up = np.flatnonzero(yp[:k + 1] <= 0.5 * peak)
            if up.size:
                out['fwhm'] = float(tp[k + below[0]] - tp[up[-1]])

        # single-exponential decay constant, peak -> end of window
        if after.size >= 5:
            td = tp[k:] - tp[k]
            try:
                p, _ = curve_fit(lambda x, A, tau, C: A * np.exp(-x / tau) + C,
                                 td, after, p0=[peak, 0.2, 0.0],
                                 bounds=([0, 1e-3, -np.inf], [np.inf, 10.0, np.inf]),
                                 maxfev=5000)
                tau = float(p[1])
                if 1e-3 < tau < 9.9:
                    out['decay_tau'] = tau
            except Exception:
                pass

        # return to baseline: first post-peak run back inside the threshold band
        if np.isfinite(thr):
            j = _first_run(after <= thr, min_run)
            if j is not None:
                out['return_to_baseline'] = float(tp[k + j])

    return out


def trial_table(segs, t, pre_s):
    """Waveform parameters for every trial in a (n_trials, n_samples) array."""
    pre_mask = t < 0
    rows = []
    for i, seg in enumerate(segs):
        bsd = float(np.std(seg[pre_mask])) if pre_mask.sum() > 1 else np.nan
        row = waveform_parameters(seg, t, bsd)
        row['trial'] = i
        row['baseline_sd'] = bsd
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------

def circular_shift_null(z, fs, ev_idx, pre_n, post_n, n_perm=1000, rng=None,
                        stat='auc'):
    """
    Null distribution for the event-triggered response, built by circularly
    shifting the whole session trace relative to the real event times.
    Preserves the autocorrelation of the photometry signal; only the timing
    relationship to events is destroyed.
    """
    rng = rng or np.random.default_rng(0)
    total = pre_n + post_n + 1
    n = len(z)
    valid = ev_idx[(ev_idx - pre_n >= 0) & (ev_idx + post_n + 1 <= n)]
    if valid.size == 0:
        return np.array([]), np.nan

    def _stat(zz):
        segs = np.vstack([zz[i - pre_n:i + post_n + 1] for i in valid])
        segs = segs - segs[:, :pre_n].mean(axis=1, keepdims=True)
        m = segs[:, pre_n:].mean(axis=0)
        return float(np.trapezoid(m, dx=1 / fs)) if stat == 'auc' else float(np.max(m))

    observed = _stat(z)
    null = np.empty(n_perm)
    min_shift = int(5 * fs)
    for k in range(n_perm):
        s = rng.integers(min_shift, n - min_shift)
        null[k] = _stat(np.roll(z, s))
    return null, observed


def perm_pvalue(null, observed, tail='greater'):
    if null.size == 0 or not np.isfinite(observed):
        return np.nan
    if tail == 'greater':
        hits = np.sum(null >= observed)
    elif tail == 'less':
        hits = np.sum(null <= observed)
    else:
        hits = np.sum(np.abs(null) >= abs(observed))
    return float((hits + 1) / (null.size + 1))


def fisher_combine(pvals):
    p = np.asarray([x for x in pvals if np.isfinite(x)], float)
    if p.size == 0:
        return np.nan, np.nan
    p = np.clip(p, 1e-12, 1.0)
    chi2 = -2 * np.sum(np.log(p))
    return float(chi2), float(stats.chi2.sf(chi2, 2 * p.size))


def hierarchical_bootstrap(animal_segs, n_boot=2000, rng=None):
    """
    Resample animals with replacement, then trials within each resampled animal.
    Returns (n_boot, n_samples) array of bootstrap mean traces.
    animal_segs: list of (n_trials, n_samples) arrays, one per animal.
    """
    rng = rng or np.random.default_rng(1)
    animal_segs = [a for a in animal_segs if len(a)]
    if not animal_segs:
        return np.empty((0, 0))
    n_a = len(animal_segs)
    n_s = animal_segs[0].shape[1]
    boot = np.empty((n_boot, n_s))
    for b in range(n_boot):
        picks = rng.integers(0, n_a, n_a)
        means = []
        for p in picks:
            segs = animal_segs[p]
            idx = rng.integers(0, segs.shape[0], segs.shape[0])
            means.append(segs[idx].mean(axis=0))
        boot[b] = np.mean(means, axis=0)
    return boot


def sig_samples(boot, alpha=0.05):
    """Samples where the bootstrap CI excludes zero (two-tailed)."""
    if boot.size == 0:
        return np.array([], bool), None, None
    lo = np.percentile(boot, 100 * alpha / 2, axis=0)
    hi = np.percentile(boot, 100 * (1 - alpha / 2), axis=0)
    return (lo > 0) | (hi < 0), lo, hi


def cohens_dz(x):
    """Paired / one-sample Cohen's dz."""
    x = np.asarray([v for v in x if np.isfinite(v)], float)
    if x.size < 2 or np.std(x, ddof=1) == 0:
        return np.nan
    return float(np.mean(x) / np.std(x, ddof=1))
