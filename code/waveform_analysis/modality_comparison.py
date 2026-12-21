"""
Modality comparison: lever press vs auditory (lever retraction) vs visual (light).

All three modalities are analysed on an IDENTICAL peri-event window
(-0.5 s to +1.0 s) so that latency measures are directly comparable. The Fig 3B
analysis in run_analysis.py uses a longer window (-1/+2 s) appropriate to the
press->reward sequence; that longer window inflates peak latency relative to the
sensory panels, so it must not be used for this contrast.

Waveform parameters are computed on each SESSION's mean trace (what you would
read off a figure), not averaged across per-trial parameters.

Output: modality_waveforms_long.csv  -- long format, one row per
(animal, modality), using each animal's best session for that modality
(highest peak z-score), plus modality_waveforms_all_sessions.csv with every
session, and modality_stats.csv with the paired contrasts.
"""
import sys, re, glob
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from waveform_core import preprocess_session, event_times, extract_segments
import waveform_params as wp

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = HERE / 'output'
OUT.mkdir(exist_ok=True)
RNG = np.random.default_rng(20260919)

MSEN = Path('/Users/laura/Desktop/fiber/multi_sensory')
FR1 = Path('/Users/laura/Desktop/fiber/comparing_paradigms_fiber/fr1_no_retr_delay')
FR1_COHORTS = ['h166', 'h170', 'h22h24', 'h54h60']

# post-event window; override from the command line, e.g.  python3 modality_comparison.py 2.0
POST_S = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
PRE_S = 0.5                   # identical for every modality
WIN_SUFFIX = '' if POST_S == 1.0 else f'_{POST_S:g}s'.replace('.', 'p')
FIXED_DECAY_S = 0.4           # fixed-duration decay fit: peak -> peak + this,
                              # identical for every session and modality, so the
                              # slope is not confounded by peak latency or by a
                              # long flat tail
MIN_DECAY_S = 0.2             # need at least this much trace after the peak
                              # to fit a decay; otherwise the peak sits at the
                              # window edge and the fit is meaningless
PRE_DROP_S = 1.0              # length of the pre-onset window analysed for a drop
TARGET_FS = 50.0
MIN_ISI = 3.0
MIN_TRIALS = 3
ORDER = ['press', 'sound', 'light']
MIN_PEAK_Z = 0.5   # QC: sessions whose mean-trace peak is below this are
                   # not a usable signal and are excluded from the parameter tables
ANIMAL_RE = re.compile(r'^(h\d+\.\d+)')


def animal_of(p):
    m = ANIMAL_RE.match(Path(p).name)
    return m.group(1) if m else Path(p).stem


def jobs():
    out = []
    for f in sorted(MSEN.rglob('*.csv')):
        rel = str(f.relative_to(MSEN))
        if re.search(r'(^|/)fr1/|not_retr|noretr', rel):
            continue
        if rel.startswith(('h166_dio_gcamp_new', 'h166_bad')):
            continue
        if f.name.startswith('th1'):
            continue
        if not re.search(r'inp0_lev_inp1_light|sensory|retraction', f.name, re.I):
            continue
        out.append(('sound', str(f), 'Input0', 'falling', f.parent.name))
        out.append(('light', str(f), 'Input1', 'rising', f.parent.name))

    seen = set()
    for coh in FR1_COHORTS:
        for f in sorted(glob.glob(str(FR1 / coh / '*.csv'))):
            if not re.search(r'noretr|no_retr', Path(f).name) or Path(f).name in seen:
                continue
            seen.add(Path(f).name)
            out.append(('press', f, 'Input0', 'rising', coh))
    return out



def pre_onset_drop(segs_long, t_long):
    """
    Signal change over the 1 s preceding event onset.

    Segments are re-baselined on [-0.5, 0) so these numbers sit on the same
    baseline as every other parameter; the extra half-second before that is
    therefore free to sit above or below zero.

    Negative slope / negative delta = the signal falls into the event.
    """
    base = (t_long >= -0.5) & (t_long < 0)
    S = segs_long - segs_long[:, base].mean(axis=1, keepdims=True)
    mean_tr = S.mean(axis=0)

    pre = (t_long >= -PRE_DROP_S) & (t_long < 0)
    tp, yp = t_long[pre], mean_tr[pre]
    out = {}
    if yp.size < 4:
        return {k: np.nan for k in
                ('pre_drop_slope_z_per_s', 'pre_drop_slope_r2', 'pre_drop_delta_z',
                 'pre_drop_min_z', 'pre_drop_min_latency_s', 'pre_drop_range_z')}

    sl = stats.linregress(tp, yp)
    out['pre_drop_slope_z_per_s'] = float(sl.slope)
    out['pre_drop_slope_r2'] = float(sl.rvalue ** 2)

    early = yp[tp < -0.5]
    late = yp[tp >= -0.5]
    out['pre_drop_delta_z'] = (float(late.mean() - early.mean())
                               if early.size and late.size else np.nan)

    k = int(np.argmin(yp))
    out['pre_drop_min_z'] = float(yp[k])
    out['pre_drop_min_latency_s'] = float(tp[k])
    out['pre_drop_range_z'] = float(yp.max() - yp.min())
    return out


def mean_trace_params(mean_tr, t, baseline_sd):
    """Waveform parameters read off a session's mean trace."""
    p = wp.waveform_parameters(mean_tr, t, baseline_sd)

    post = t >= 0
    tp, yp = t[post], mean_tr[post]
    k = int(np.argmax(yp))

    # linear decay slope (z per second) from the peak to the end of the window
    decay_span = float(tp[-1] - tp[k])
    p['decay_window_s'] = decay_span
    p['peak_at_window_edge'] = int(decay_span < MIN_DECAY_S)
    if decay_span >= MIN_DECAY_S and k < len(tp) - 2:
        sl = stats.linregress(tp[k:], yp[k:])
        p['decay_slope_z_per_s'] = float(sl.slope)
        p['decay_slope_r2'] = float(sl.rvalue ** 2)
    else:
        p['decay_slope_z_per_s'] = np.nan
        p['decay_slope_r2'] = np.nan
        p['decay_tau'] = np.nan
        p['half_decay'] = np.nan

    # fixed-duration decay slope: peak -> peak + FIXED_DECAY_S, same span for
    # every session, so modalities with different peak latencies stay comparable
    t_end = tp[k] + FIXED_DECAY_S
    p['decay_fixed_span_s'] = FIXED_DECAY_S
    if tp[-1] >= t_end - 1e-9:
        m = (tp >= tp[k]) & (tp <= t_end + 1e-9)
        if m.sum() >= 5:
            slf = stats.linregress(tp[m], yp[m])
            p['decay_slope_fixed_z_per_s'] = float(slf.slope)
            p['decay_slope_fixed_r2'] = float(slf.rvalue ** 2)
            # fraction of the peak remaining at peak + FIXED_DECAY_S
            p['decay_frac_remaining'] = (float(yp[m][-1] / yp[k])
                                         if yp[k] > 0 else np.nan)
        else:
            p['decay_slope_fixed_z_per_s'] = np.nan
            p['decay_slope_fixed_r2'] = np.nan
            p['decay_frac_remaining'] = np.nan
    else:
        # peak too late for a full fixed-span fit
        p['decay_slope_fixed_z_per_s'] = np.nan
        p['decay_slope_fixed_r2'] = np.nan
        p['decay_frac_remaining'] = np.nan

    # onset -> peak duration
    p['onset_to_peak'] = (float(p['peak_latency'] - p['onset_latency'])
                          if np.isfinite(p.get('onset_latency', np.nan)) else np.nan)
    return p



def _stars(pv):
    if not np.isfinite(pv):
        return 'n/a'
    if pv < 0.001:
        return '***'
    if pv < 0.01:
        return '**'
    if pv < 0.05:
        return '*'
    return 'ns'


def annotate_pairs(ax, stats_df, param, order, pairs):
    """Draw significance brackets for each paired contrast on one panel."""
    lo, hi = ax.get_ylim()
    rng = hi - lo
    step = 0.13 * rng
    y = hi - 0.02 * rng
    for i, (a, b) in enumerate(pairs):
        row = stats_df[(stats_df.contrast == f'{a} vs {b}') &
                       (stats_df.param == param)]
        if row.empty:
            continue
        pv = float(row.p_mannwhitney.iloc[0])
        n = f'{int(row.n_a.iloc[0])},{int(row.n_b.iloc[0])}'
        x1, x2 = order.index(a), order.index(b)
        yy = y + i * step
        bar = 0.035 * rng
        ax.plot([x1, x1, x2, x2], [yy, yy + bar, yy + bar, yy],
                lw=1.0, color='0.25', clip_on=False)
        ptxt = 'p < 0.001' if pv < 0.001 else f'p = {pv:.3f}'
        label = f'{_stars(pv)}  {ptxt}  n={n}'
        ax.text((x1 + x2) / 2, yy + bar + 0.01 * rng, label,
                ha='center', va='bottom', fontsize=7,
                color='crimson' if pv < 0.05 else '0.35', clip_on=False)
    ax.set_ylim(lo, y + len(pairs) * step + 0.12 * rng)


def main():
    rows, seg_store = [], {}
    for modality, f, col, edge, cohort in jobs():
        try:
            sess = preprocess_session(f)
        except Exception as e:
            print(f'  SKIP {Path(f).name}: {e}')
            continue
        ev = event_times(sess, col, edge)
        if ev.size == 0:
            continue
        # reward is delivered 2 s after a press and the dispenser is audible;
        # drop any press whose window could contain it
        excl = event_times(sess, 'Input1', 'rising') if modality == 'press' else None
        segs, t, _ = extract_segments(sess, ev, PRE_S, POST_S,
                                      min_isi=MIN_ISI, target_fs=TARGET_FS,
                                      exclude_ts=excl)
        if segs.shape[0] < MIN_TRIALS:
            continue

        mean_tr = segs.mean(axis=0)
        bsd = float(np.std(mean_tr[t < 0]))
        p = mean_trace_params(mean_tr, t, bsd)
        p.pop('responder', None)

        # second extraction with a longer pre-window, for the pre-onset drop
        segs_long, t_long, _ = extract_segments(
            sess, ev, PRE_DROP_S, POST_S, min_isi=MIN_ISI,
            target_fs=TARGET_FS, exclude_ts=excl)
        if segs_long.shape[0] >= MIN_TRIALS:
            p.update(pre_onset_drop(segs_long, t_long))
            p['n_trials_predrop'] = int(segs_long.shape[0])
        else:
            p.update({k: np.nan for k in
                      ('pre_drop_slope_z_per_s', 'pre_drop_slope_r2',
                       'pre_drop_delta_z', 'pre_drop_min_z',
                       'pre_drop_min_latency_s', 'pre_drop_range_z')})
            p['n_trials_predrop'] = int(segs_long.shape[0])
        p.update(animal=animal_of(f), modality=modality, cohort=cohort,
                 session=Path(f).name, n_trials=int(segs.shape[0]),
                 native_fs=round(sess['fs'], 2), baseline_sd=bsd)
        rows.append(p)
        seg_store[(p['animal'], modality, p['session'])] = (segs, t)
        print(f"  {modality:6s} {p['animal']:7s} {Path(f).name[:42]:42s} "
              f"n={segs.shape[0]:3d} peak={p['peak_amp']:5.2f}z "
              f"t_peak={p['peak_latency']:.3f}s slope={p['decay_slope_z_per_s']:7.3f}")

    df = pd.DataFrame(rows)
    COLS = ['animal', 'modality', 'cohort', 'session', 'n_trials', 'native_fs',
            'peak_amp', 'onset_latency', 'peak_latency', 'onset_to_peak',
            'decay_slope_z_per_s', 'decay_slope_r2', 'decay_tau',
            'half_decay', 'fwhm', 'rise_10_90', 'return_to_baseline',
            'auc', 'mean_post', 'baseline_sd',
            'pre_drop_slope_z_per_s', 'pre_drop_slope_r2', 'pre_drop_delta_z',
            'pre_drop_min_z', 'pre_drop_min_latency_s', 'pre_drop_range_z',
            'n_trials_predrop', 'decay_window_s', 'peak_at_window_edge',
            'decay_slope_fixed_z_per_s', 'decay_slope_fixed_r2',
            'decay_frac_remaining', 'decay_fixed_span_s']
    df = df[COLS]
    df['passes_qc'] = df['peak_amp'] >= MIN_PEAK_Z
    # full record kept, including sessions that fail QC
    df.to_csv(OUT / f'modality_waveforms_all_sessions{WIN_SUFFIX}.csv',
              index=False)

    dropped = df[~df.passes_qc]
    print(f'\n{len(dropped)} of {len(df)} sessions below {MIN_PEAK_Z} z peak '
          f'-> excluded:')
    for _, r in dropped.sort_values(['modality', 'animal']).iterrows():
        print(f"    {r.modality:6s} {r.animal:7s} peak={r.peak_amp:6.3f}z  {r.session[:46]}")

    df = df[df.passes_qc].copy()

    for mode, suffix, title in [
            ('best', WIN_SUFFIX, 'best session per animal'),
            ('mean', WIN_SUFFIX + '_mean', 'mean across sessions per animal')]:
        summarise(df, mode, suffix, title)

    print(f'\nOutputs -> {OUT}')


def summarise(df, mode, suffix, title):
    """Collapse sessions to one row per (animal, modality), then test and plot."""
    PARAMS = ['peak_amp', 'onset_latency', 'peak_latency', 'onset_to_peak',
              'decay_slope_z_per_s', 'decay_slope_fixed_z_per_s',
              'decay_frac_remaining', 'decay_tau', 'half_decay', 'fwhm', 'auc',
              'pre_drop_slope_z_per_s', 'pre_drop_delta_z', 'pre_drop_min_z']

    n_sess = (df.groupby(['animal', 'modality']).size()
              .rename('n_sessions_used').reset_index())

    if mode == 'best':
        # highest peak z-score
        tab = (df.sort_values('peak_amp', ascending=False)
               .groupby(['animal', 'modality'], as_index=False).first())
    else:
        # unweighted mean across every surviving session for that animal
        num = df.select_dtypes(include=[np.number]).columns.tolist()
        tab = (df.groupby(['animal', 'modality'], as_index=False)[num]
               .mean())
        tab['cohort'] = (df.groupby(['animal', 'modality'])['cohort']
                         .agg(lambda x: ';'.join(sorted(set(x))))
                         .reset_index(drop=True))
        tab['session'] = 'mean of surviving sessions'

    tab = tab.merge(n_sess, on=['animal', 'modality'])
    tab = tab.sort_values(['animal', 'modality']).reset_index(drop=True)
    tab.to_csv(OUT / f'modality_waveforms_long{suffix}.csv', index=False)

    def _vals(mod, param):
        return tab.loc[tab.modality == mod, param].dropna().values

    omni = []
    for param in PARAMS:
        groups = [g for g in (_vals(m, param) for m in ORDER) if g.size >= 3]
        if len(groups) < 2:
            continue
        H, pk = stats.kruskal(*groups)
        omni.append(dict(param=param, k_groups=len(groups),
                         n_total=int(sum(g.size for g in groups)),
                         H=float(H), p_kruskal=float(pk)))
    pd.DataFrame(omni).to_csv(OUT / f'modality_stats_omnibus{suffix}.csv',
                              index=False)

    out = []
    for a, b in [('press', 'sound'), ('press', 'light'), ('sound', 'light')]:
        for param in PARAMS:
            x, y = _vals(a, param), _vals(b, param)
            if x.size < 3 or y.size < 3:
                continue
            U, pu = stats.mannwhitneyu(x, y, alternative='two-sided')
            rb = 1 - 2 * U / (x.size * y.size)
            sp = np.sqrt(((x.size - 1) * x.std(ddof=1) ** 2 +
                          (y.size - 1) * y.std(ddof=1) ** 2) /
                         (x.size + y.size - 2))
            out.append(dict(contrast=f'{a} vs {b}', param=param,
                            n_a=int(x.size), n_b=int(y.size),
                            mean_a=float(x.mean()), mean_b=float(y.mean()),
                            median_a=float(np.median(x)),
                            median_b=float(np.median(y)),
                            sd_a=float(x.std(ddof=1)), sd_b=float(y.std(ddof=1)),
                            U=float(U), p_mannwhitney=float(pu),
                            rank_biserial=float(-rb),
                            cohens_d=float((x.mean() - y.mean()) / sp)
                            if sp > 0 else np.nan))
    st = pd.DataFrame(out)
    st.to_csv(OUT / f'modality_stats{suffix}.csv', index=False)

    colors = {'press': '#3b6ea5', 'sound': '#c2571a', 'light': '#4a8b52'}
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.6))
    PANEL = ['A', 'B', 'C']
    TITLES = ['Peak amplitude', 'Latency to peak', 'Decay slope']
    for k, (ax, param, ylab) in enumerate(zip(
            axes,
            ['peak_amp', 'peak_latency', 'decay_slope_fixed_z_per_s'],
            ['Peak amplitude (z)', 'Latency to peak (s)',
             f'Decay slope, peak\u2192+{FIXED_DECAY_S:g} s (z/s)'])):
        for i, m in enumerate(ORDER):
            v = tab.loc[tab.modality == m, param].dropna().values
            if v.size == 0:
                continue
            ax.scatter(np.full(v.size, i) + RNG.normal(0, .04, v.size), v,
                       s=26, color=colors[m], alpha=.85, zorder=3)
            ax.hlines(np.median(v), i - .26, i + .26, color='k', lw=2, zorder=4)
            q1, q3 = np.percentile(v, [25, 75])
            ax.vlines(i, q1, q3, color='k', lw=1.2, zorder=2)
        ax.set_xticks(range(len(ORDER)))
        ax.set_xticklabels(ORDER)
        ax.set_ylabel(ylab, fontsize=9)
        ax.set_title(r'$\bf{' + PANEL[k] + r'}$   ' + TITLES[k],
                     fontsize=10, loc='left')
        annotate_pairs(ax, st, param, ORDER,
                       [('press', 'sound'), ('sound', 'light'),
                        ('press', 'light')])
    fig.suptitle(f'Press vs sensory modalities \u2014 matched -0.5/+1.0 s window, '
                 f'{title} (peak $\\geq$ 0.5 z), post-event window {POST_S:g} s\n'
                 'Mann-Whitney U between modality populations (unpaired); '
                 'bars = median, whiskers = IQR', fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / f'fig_modality_comparison{suffix}.png', dpi=200,
                bbox_inches='tight')
    fig.savefig(OUT / f'fig_modality_comparison{suffix}.pdf', bbox_inches='tight')
    plt.close(fig)

    print(f'\n########## {title} ##########')
    print(tab[['animal', 'modality', 'n_sessions_used', 'peak_amp',
               'peak_latency', 'decay_slope_fixed_z_per_s',
               'decay_frac_remaining',
               'pre_drop_slope_z_per_s']].round(3).to_string(index=False))
    print('\n--- omnibus (Kruskal-Wallis) ---')
    print(pd.DataFrame(omni).round(4).to_string(index=False))
    print('\n--- population contrasts (Mann-Whitney U, unpaired) ---')
    print(st[['contrast', 'param', 'n_a', 'n_b', 'median_a', 'median_b',
              'U', 'p_mannwhitney', 'cohens_d']].round(4).to_string(index=False))


if __name__ == '__main__':
    main()
