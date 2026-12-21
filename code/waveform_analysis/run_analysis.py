"""
Figure 3 waveform analysis.

Datasets
  auditory  : naive mice, lever-retraction sound (Input0, 2 s TTL)   -> Fig 3D
  visual    : naive mice, light cue            (3 s TTL)             -> Fig 3D
  press     : delayed-reward FR1, lever press  (Input0, short TTL)   -> Fig 3B
  retrieval : delayed-reward FR1, magazine entry (Input1)            -> Fig 3B

Outputs (waveform_analysis/output/):
  trials_<ds>.csv        per-trial waveform parameters
  animals_<ds>.csv       per-animal means
  animal_summary.csv     all datasets, one row per animal
  stats_response.csv     circular-shift permutation test per animal + Fisher
  stats_contrasts.csv    press vs retrieval, auditory vs visual
  sig_window_<ds>.csv    bootstrap CI band and significant samples per timepoint
  fig_<ds>.pdf/.png      mean +/- bootstrap CI with significance bar
  fig_parameters.pdf/png per-animal parameter comparison
"""
import sys, re, glob, os, json
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from waveform_core import preprocess_session, event_times, extract_segments
import waveform_params as wp

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats

OUT = HERE / 'output'
OUT.mkdir(exist_ok=True)
RNG = np.random.default_rng(20260919)
TARGET_FS = 50.0   # common resampling grid (Hz) for pooling across cohorts
MIN_TRIALS = 3     # minimum isolated trials for an animal to enter a dataset

MSEN = Path('/Users/laura/Desktop/fiber/multi_sensory')
SAT = Path('/Users/laura/Desktop/zi-opto-fiber/single_animals_traces')
FR1 = Path('/Users/laura/Desktop/fiber/comparing_paradigms_fiber/fr1_no_retr_delay')
FR1_COHORTS = ['h166', 'h170', 'h22h24', 'h54h60']   # th1 = TH-Cre, excluded
ANIMAL_RE = re.compile(r'^(h\d+\.\d+)')


def animal_of(p):
    m = ANIMAL_RE.match(Path(p).name)
    return m.group(1) if m else Path(p).stem


def build_filelist():
    """(dataset, filepath, input_col, edge) tuples."""
    files = []

    # ---- multimodal sensory (primary source: fiber/multi_sensory) ----------
    # TTL convention verified across every file in this tree:
    #   Input1 = light cue, 3.00 s pulse -> rising edge is light onset
    #   Input0 = lever extended, 10-45 s pulse -> FALLING edge is retraction
    #     (the retraction sound is the auditory stimulus; the rising edge is
    #      lever extension, analysed separately as a control)
    sensory = []
    for f in MSEN.rglob('*.csv'):
        rel = str(f.relative_to(MSEN))
        if re.search(r'(^|/)fr1/|not_retr|noretr', rel):
            continue
        if rel.startswith('h166_dio_gcamp_new') or rel.startswith('h166_bad'):
            continue                      # duplicates / excluded session
        if f.name.startswith('th1'):
            continue                      # TH-Cre, different genotype
        if not re.search(r'inp0_lev_inp1_light|sensory|retraction', f.name, re.I):
            continue
        sensory.append(str(f))

    for f in sorted(set(sensory)):
        files.append(('visual', f, 'Input1', 'rising'))
        files.append(('auditory', f, 'Input0', 'falling'))
        files.append(('lever_extend', f, 'Input0', 'rising'))

    # ---- delayed-reward FR1 (Fig 3B) --------------------------------------
    seen = set()
    for coh in FR1_COHORTS:
        for f in sorted(glob.glob(str(FR1 / coh / '*.csv'))):
            name = Path(f).name
            if not re.search(r'noretr|no_retr', name):
                continue      # excludes the 'random_light1' sessions (other task)
            if name in seen:
                continue
            seen.add(name)
            files.append(('press', f, 'Input0', 'rising'))

    return files


# Reward is delivered 2 s after the press and the dispenser is audible, so the
# press window stops at +1.5 s and any press whose window contains a reward TTL
# is dropped. The reward-delivery response itself is NOT analysed: it cannot be
# separated from the auditory (dispenser sound) response in this design.
WINDOWS = {'auditory': (0.5, 1.0), 'visual': (0.5, 1.0),
           'lever_extend': (0.5, 1.0),
           'press': (1.0, 1.5)}
MIN_ISI = {'auditory': 3.0, 'visual': 3.0, 'lever_extend': 3.0, 'press': 3.0}
LABEL = {'auditory': 'Auditory cue (lever retraction)',
         'visual': 'Visual cue (light onset)',
         'lever_extend': 'Lever extension (control)',
         'press': 'Lever press'}
ORDER = ['auditory', 'visual', 'lever_extend', 'press']


def main():
    files = build_filelist()
    print(f'{len(files)} (dataset, file, channel) jobs\n')

    cache = {}
    trials_rows, perm_rows = [], []
    segs_by = {}          # (dataset, animal) -> list of (n_trials, n_samp)
    tvec_by = {}

    for ds, f, col, edge in files:
        pre_s, post_s = WINDOWS[ds]
        if f not in cache:
            try:
                cache[f] = preprocess_session(f)
            except Exception as e:
                print(f'  SKIP {Path(f).name}: {e}')
                cache[f] = None
        sess = cache[f]
        if sess is None:
            continue

        ev = event_times(sess, col, edge)
        if ev.size == 0:
            continue

        # for lever press, drop any trial whose window contains reward delivery
        excl = event_times(sess, 'Input1', 'rising') if ds == 'press' else None

        segs_all, t, _ = extract_segments(sess, ev, pre_s, post_s,
                                          target_fs=TARGET_FS, exclude_ts=excl)
        segs_iso, _, kept = extract_segments(sess, ev, pre_s, post_s,
                                             min_isi=MIN_ISI[ds],
                                             target_fs=TARGET_FS,
                                             exclude_ts=excl)
        if segs_iso.shape[0] < MIN_TRIALS:
            print(f'  {ds:12s} {Path(f).name[:44]:44s} SKIP '
                  f'{segs_iso.shape[0]}/{segs_all.shape[0]} trials (< {MIN_TRIALS})')
            continue

        animal = animal_of(f)
        tvec_by[ds] = t
        segs_by.setdefault((ds, animal), []).append(segs_iso)

        for row in wp.trial_table(segs_iso, t, pre_s):
            row.update(dataset=ds, animal=animal, file=Path(f).name,
                       channel=col, edge=edge,
                       native_fs=round(sess['fs'], 2),
                       cohort=Path(f).parent.name)
            trials_rows.append(row)

        # circular-shift permutation test, this session
        fs = sess['fs']
        pre_n, post_n = int(round(pre_s * fs)), int(round(post_s * fs))
        ev_idx = np.searchsorted(sess['ts'], kept)
        null, obs = wp.circular_shift_null(sess['z'], fs, ev_idx, pre_n, post_n,
                                           n_perm=1000, rng=RNG)
        perm_rows.append(dict(dataset=ds, animal=animal, file=Path(f).name,
                              channel=col, edge=edge,
                              n_trials=int(segs_iso.shape[0]),
                              n_trials_all=int(segs_all.shape[0]),
                              observed_auc=obs,
                              null_mean=float(np.mean(null)) if null.size else np.nan,
                              null_sd=float(np.std(null)) if null.size else np.nan,
                              p_perm=wp.perm_pvalue(null, obs, 'greater'),
                              fit=sess['fit_mode'], fs=round(fs, 2)))
        print(f'  {ds:10s} {animal:7s} {Path(f).name[:44]:44s} '
              f'{segs_iso.shape[0]:3d}/{segs_all.shape[0]:3d} trials  '
              f'AUC={obs:6.3f}  p={perm_rows[-1]["p_perm"]:.4f}')

    trials = pd.DataFrame(trials_rows)
    perm = pd.DataFrame(perm_rows)
    trials.to_csv(OUT / 'trials_all.csv', index=False)
    for ds, g in trials.groupby('dataset'):
        g.to_csv(OUT / f'trials_{ds}.csv', index=False)

    PARAMS = ['peak_amp', 'peak_latency', 'onset_latency', 'rise_10_90',
              'half_decay', 'decay_tau', 'fwhm', 'auc', 'auc_per_s',
              'return_to_baseline', 'mean_post']

    animals = (trials.groupby(['dataset', 'animal'])
               .agg(n_trials=('trial', 'size'),
                    frac_responder=('responder', 'mean'),
                    **{p: (p, 'mean') for p in PARAMS})
               .reset_index())
    animals.to_csv(OUT / 'animal_summary.csv', index=False)
    for ds, g in animals.groupby('dataset'):
        g.to_csv(OUT / f'animals_{ds}.csv', index=False)

    # ---- animal-level permutation p (Fisher across that animal's sessions) ----
    rows = []
    for (ds, a), g in perm.groupby(['dataset', 'animal']):
        chi2, p = wp.fisher_combine(g['p_perm'].values)
        rows.append(dict(dataset=ds, animal=a, n_sessions=len(g),
                         n_trials=int(g['n_trials'].sum()),
                         mean_auc=float(g['observed_auc'].mean()),
                         fisher_chi2=chi2, p_animal=p))
    animal_perm = pd.DataFrame(rows)
    perm.to_csv(OUT / 'stats_response_sessions.csv', index=False)
    animal_perm.to_csv(OUT / 'stats_response.csv', index=False)

    # ---- group traces, bootstrap CI, significance window, figures ----
    trace_summary = []
    for ds in ORDER:
        keys = [k for k in segs_by if k[0] == ds]
        if not keys:
            continue
        t = tvec_by[ds]
        per_animal = {k[1]: np.vstack(segs_by[k]) for k in keys}
        boot = wp.hierarchical_bootstrap(list(per_animal.values()),
                                         n_boot=2000, rng=RNG)
        sig, lo, hi = wp.sig_samples(boot)
        mean_tr = np.mean([v.mean(axis=0) for v in per_animal.values()], axis=0)

        pd.DataFrame(dict(time=t, mean=mean_tr, ci_lo=lo, ci_hi=hi,
                          sig=sig.astype(int))).to_csv(
            OUT / f'sig_window_{ds}.csv', index=False)

        post = t >= 0
        sig_post = sig & post
        # longest contiguous significant run after event onset
        onset_sig = end_sig = np.nan
        if sig_post.any():
            idx = np.flatnonzero(sig_post)
            runs, start = [], idx[0]
            for a, b in zip(idx[:-1], idx[1:]):
                if b - a > 1:
                    runs.append((start, a))
                    start = b
            runs.append((start, idx[-1]))
            s0, s1 = max(runs, key=lambda r: r[1] - r[0])
            onset_sig, end_sig = float(t[s0]), float(t[s1])
        dt = float(np.mean(np.diff(t)))
        trace_summary.append(dict(
            dataset=ds, n_animals=len(per_animal),
            n_trials=int(sum(v.shape[0] for v in per_animal.values())),
            sig_onset_s=onset_sig, sig_offset_s=end_sig,
            sig_duration_s=(end_sig - onset_sig)
            if np.isfinite(onset_sig) else np.nan,
            sig_total_s=float(sig_post.sum() * dt),
            peak_of_mean=float(np.max(mean_tr[post])),
            peak_latency_of_mean=float(t[post][np.argmax(mean_tr[post])])))

        fig, ax = plt.subplots(figsize=(5.2, 3.6))
        for a, v in sorted(per_animal.items()):
            ax.plot(t, v.mean(axis=0), lw=0.9, alpha=0.55, label=a)
        ax.fill_between(t, lo, hi, color='0.55', alpha=0.45, lw=0,
                        label='95% CI (hier. bootstrap)')
        ax.plot(t, mean_tr, color='k', lw=2.2, label='Group mean')
        ax.axvline(0, color='r', ls='--', lw=1)
        ax.axhline(0, color='k', lw=0.6, alpha=0.5)
        if sig.any():
            y = ax.get_ylim()[1]
            ax.plot(t[sig], np.full(sig.sum(), y), '|', color='crimson',
                    ms=7, mew=2)
            ax.text(0.98, 0.97, 'CI excludes 0', transform=ax.transAxes,
                    ha='right', va='top', color='crimson', fontsize=8)
        ax.set_xlabel('Time from event (s)')
        ax.set_ylabel('z-scored $\\Delta$F/F (baseline-normalised)')
        ax.set_title(f'{LABEL[ds]}\n{len(per_animal)} mice, '
                     f'{sum(v.shape[0] for v in per_animal.values())} trials',
                     fontsize=9)
        ax.legend(fontsize=6, frameon=False, ncol=2, loc='upper left')
        fig.tight_layout()
        fig.savefig(OUT / f'fig_{ds}.png', dpi=200)
        fig.savefig(OUT / f'fig_{ds}.pdf')
        plt.close(fig)

    pd.DataFrame(trace_summary).to_csv(OUT / 'trace_summary.csv', index=False)

    # per-cohort breakdown: the FR1 recordings span four surgical cohorts with
    # different rigs/wiring, so pooling them is a choice that should be visible.
    coh = (trials.groupby(['dataset', 'cohort', 'animal'])
           .agg(n_trials=('trial', 'size'), auc=('auc', 'mean'),
                peak_amp=('peak_amp', 'mean'), native_fs=('native_fs', 'first'))
           .reset_index())
    coh.to_csv(OUT / 'animal_by_cohort.csv', index=False)
    coh_summary = (coh.groupby(['dataset', 'cohort'])
                   .agg(n_animals=('animal', 'nunique'),
                        n_trials=('n_trials', 'sum'),
                        mean_auc=('auc', 'mean'),
                        mean_peak=('peak_amp', 'mean'))
                   .reset_index())
    coh_summary.to_csv(OUT / 'cohort_summary.csv', index=False)
    print('\n--- per-cohort breakdown ---')
    print(coh_summary.round(3).to_string(index=False))

    # ---- contrasts ----
    contrasts = []

    def paired(ds_a, ds_b, param):
        A = animals[animals.dataset == ds_a].set_index('animal')[param]
        B = animals[animals.dataset == ds_b].set_index('animal')[param]
        common = sorted(set(A.index) & set(B.index))
        a, b = A.loc[common].values, B.loc[common].values
        ok = np.isfinite(a) & np.isfinite(b)
        a, b = a[ok], b[ok]
        if a.size < 2:
            return None
        try:
            w, p = stats.wilcoxon(a, b)
        except ValueError:
            w, p = np.nan, np.nan
        tt, pt = stats.ttest_rel(a, b)
        return dict(contrast=f'{ds_a} vs {ds_b}', test='paired (within animal)',
                    param=param, n=int(a.size),
                    mean_a=float(np.mean(a)), mean_b=float(np.mean(b)),
                    W=float(w) if np.isfinite(w) else np.nan, p_wilcoxon=float(p),
                    t=float(tt), p_ttest=float(pt),
                    cohens_dz=wp.cohens_dz(a - b))

    def unpaired(ds_a, ds_b, param):
        a = animals[animals.dataset == ds_a][param].dropna().values
        b = animals[animals.dataset == ds_b][param].dropna().values
        if a.size < 2 or b.size < 2:
            return None
        u, p = stats.mannwhitneyu(a, b, alternative='two-sided')
        sp = np.sqrt(((a.size - 1) * a.std(ddof=1) ** 2 +
                      (b.size - 1) * b.std(ddof=1) ** 2) / (a.size + b.size - 2))
        return dict(contrast=f'{ds_a} vs {ds_b}', test='unpaired (between cohorts)',
                    param=param, n=int(a.size + b.size),
                    mean_a=float(a.mean()), mean_b=float(b.mean()),
                    W=float(u), p_wilcoxon=float(p), t=np.nan, p_ttest=np.nan,
                    cohens_dz=float((a.mean() - b.mean()) / sp) if sp > 0 else np.nan)

    for param in PARAMS:
        for r in (paired('auditory', 'visual', param),
                  paired('auditory', 'lever_extend', param)):
            if r:
                contrasts.append(r)

    con = pd.DataFrame(contrasts)
    con.to_csv(OUT / 'stats_contrasts.csv', index=False)

    # ---- parameter figure ----
    show = ['peak_amp', 'peak_latency', 'onset_latency', 'half_decay',
            'decay_tau', 'auc']
    order = [d for d in ORDER if d in set(animals.dataset)]
    fig, axes = plt.subplots(2, 3, figsize=(10, 6))
    for ax, param in zip(axes.ravel(), show):
        for i, ds in enumerate(order):
            v = animals[animals.dataset == ds][param].dropna().values
            if v.size == 0:
                continue
            ax.scatter(np.full(v.size, i) + RNG.normal(0, .05, v.size), v,
                       s=22, alpha=.8, zorder=3)
            ax.hlines(np.mean(v), i - .25, i + .25, color='k', lw=2, zorder=4)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order, rotation=20, fontsize=8)
        ax.set_title(param, fontsize=9)
        ax.set_ylabel('z' if param in ('peak_amp',)
                      else ('z*s' if param == 'auc' else 's'), fontsize=8)
    fig.suptitle('Peri-event waveform parameters (animal means)', fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / 'fig_parameters.png', dpi=200)
    fig.savefig(OUT / 'fig_parameters.pdf')
    plt.close(fig)

    print('\n--- trace summary ---')
    print(pd.DataFrame(trace_summary).to_string(index=False))
    print('\n--- per-animal response test ---')
    print(animal_perm.to_string(index=False))
    print(f'\nOutputs -> {OUT}')


if __name__ == '__main__':
    main()
