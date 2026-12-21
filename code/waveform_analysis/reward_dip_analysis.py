"""
Reviewer question: is the dip before reward delivery in Fig 3B worth interpreting?

Reward delivery is not recorded on its own TTL. In the delayed-FR1 task it
occurs at a FIXED 2 s after each lever press, so the epoch "1 s before reward"
is, by construction, the epoch "1-2 s after the press". Any pre-reward dip is
therefore inseparable from the post-press response in this design.

This script (1) measures that epoch aligned to the press, and (2) measures the
SAME epoch after the auditory and visual cues in the multimodal sessions, where
no reward is ever delivered. If the deflection is equally present there, it is a
generic property of the signal, not reward anticipation.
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
RNG = np.random.default_rng(20260919)

MSEN = Path('/Users/laura/Desktop/fiber/multi_sensory')
FR1 = Path('/Users/laura/Desktop/fiber/comparing_paradigms_fiber/fr1_no_retr_delay')
FR1_COHORTS = ['h166', 'h170', 'h22h24', 'h54h60']

PRE_S, POST_S = 1.0, 3.0
TARGET_FS = 50.0
MIN_ISI = 4.0          # no other same-type event inside the 4 s window
MIN_TRIALS = 3
REWARD_DELAY = 2.0     # seconds from press to pellet delivery (task program)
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
        if rel.startswith(('h166_dio_gcamp_new', 'h166_bad')) or f.name.startswith('th1'):
            continue
        if not re.search(r'inp0_lev_inp1_light|sensory|retraction', f.name, re.I):
            continue
        out.append(('sound', str(f), 'Input0', 'falling'))
        out.append(('light', str(f), 'Input1', 'rising'))
    seen = set()
    for coh in FR1_COHORTS:
        for f in sorted(glob.glob(str(FR1 / coh / '*.csv'))):
            if not re.search(r'noretr|no_retr', Path(f).name) or Path(f).name in seen:
                continue
            seen.add(Path(f).name)
            out.append(('press', f, 'Input0', 'rising'))
    return out


def main():
    rows, traces = [], {}
    for modality, f, col, edge in jobs():
        try:
            sess = preprocess_session(f)
        except Exception:
            continue
        ev = event_times(sess, col, edge)
        if ev.size == 0:
            continue
        segs, t, _ = extract_segments(sess, ev, PRE_S, POST_S,
                                      min_isi=MIN_ISI, target_fs=TARGET_FS)
        if segs.shape[0] < MIN_TRIALS:
            continue
        mt = segs.mean(axis=0)
        w_pre_rew = (t >= 1.0) & (t < 2.0)    # the epoch the reviewer is asking about
        w_post_rew = (t >= 2.0) & (t < 3.0)
        w_peak = (t >= 0.0) & (t < 0.6)
        rows.append(dict(
            modality=modality, animal=animal_of(f), session=Path(f).name,
            n_trials=int(segs.shape[0]),
            peak_z=float(mt[w_peak].max()),
            epoch_1to2s=float(mt[w_pre_rew].mean()),
            epoch_2to3s=float(mt[w_post_rew].mean()),
            min_1to2s=float(mt[w_pre_rew].min()),
            baseline_sd=float(mt[t < 0].std())))
        traces.setdefault((modality, animal_of(f)), []).append(segs)
        print(f"  {modality:6s} {animal_of(f):7s} n={segs.shape[0]:3d} "
              f"peak={rows[-1]['peak_z']:5.2f}  mean[1-2s]={rows[-1]['epoch_1to2s']:6.3f}")

    df = pd.DataFrame(rows)
    df.to_csv(OUT / 'reward_dip_sessions.csv', index=False)
    per_animal = df.groupby(['modality', 'animal'], as_index=False).mean(numeric_only=True)
    per_animal.to_csv(OUT / 'reward_dip_animals.csv', index=False)

    # ---- is the 1-2 s epoch below baseline, in each modality? ----
    res = []
    for m in ['press', 'sound', 'light']:
        v = per_animal.loc[per_animal.modality == m, 'epoch_1to2s'].dropna().values
        if v.size < 3:
            continue
        W, p = stats.wilcoxon(v)
        res.append(dict(modality=m, n_animals=int(v.size),
                        mean=float(v.mean()), median=float(np.median(v)),
                        sd=float(v.std(ddof=1)), W=float(W), p_vs_zero=float(p),
                        cohens_dz=wp.cohens_dz(v)))
    one = pd.DataFrame(res)

    # ---- does the deflection differ between press and the no-reward cues? ----
    cmp_rows = []
    for a, b in [('press', 'sound'), ('press', 'light'), ('sound', 'light')]:
        x = per_animal.loc[per_animal.modality == a, 'epoch_1to2s'].dropna().values
        y = per_animal.loc[per_animal.modality == b, 'epoch_1to2s'].dropna().values
        if x.size < 3 or y.size < 3:
            continue
        U, p = stats.mannwhitneyu(x, y, alternative='two-sided')
        cmp_rows.append(dict(contrast=f'{a} vs {b}', n_a=int(x.size), n_b=int(y.size),
                             mean_a=float(x.mean()), mean_b=float(y.mean()),
                             U=float(U), p_mannwhitney=float(p)))
    cmp = pd.DataFrame(cmp_rows)
    one.to_csv(OUT / 'reward_dip_vs_baseline.csv', index=False)
    cmp.to_csv(OUT / 'reward_dip_contrasts.csv', index=False)

    # ---- figure ----
    t = np.linspace(-PRE_S, POST_S, int((PRE_S + POST_S) * TARGET_FS) + 1)
    colors = {'press': '#3b6ea5', 'sound': '#c2571a', 'light': '#4a8b52'}
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for m in ['press', 'sound', 'light']:
        per = [np.vstack(v) for k, v in traces.items() if k[0] == m]
        if not per:
            continue
        boot = wp.hierarchical_bootstrap(per, n_boot=1000, rng=RNG)
        sig, lo, hi = wp.sig_samples(boot)
        mean_tr = np.mean([p.mean(axis=0) for p in per], axis=0)
        ax.fill_between(t, lo, hi, color=colors[m], alpha=.18, lw=0)
        ax.plot(t, mean_tr, color=colors[m], lw=2,
                label=f'{m} ({len(per)} mice)')
    ax.axvspan(1.0, 2.0, color='0.85', alpha=.5, zorder=0)
    ax.axvline(0, color='k', ls='--', lw=1)
    ax.axvline(REWARD_DELAY, color='crimson', ls='--', lw=1.2)
    ax.text(REWARD_DELAY, ax.get_ylim()[1], ' reward\n delivery', color='crimson',
            fontsize=8, va='top')
    ax.text(1.5, ax.get_ylim()[0], 'epoch queried\nby reviewer', fontsize=7,
            ha='center', va='bottom', color='0.35')
    ax.axhline(0, color='k', lw=.6, alpha=.5)
    ax.set_xlabel('Time from event (s)')
    ax.set_ylabel('z-scored $\\Delta$F/F (baseline-normalised)')
    ax.set_title('Pre-reward epoch aligned to press, vs the same epoch after\n'
                 'auditory / visual cues where no reward is delivered', fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / 'fig_reward_dip.png', dpi=200)
    fig.savefig(OUT / 'fig_reward_dip.pdf')
    plt.close(fig)

    print('\n--- 1-2 s epoch vs baseline (one-sample Wilcoxon, per animal) ---')
    print(one.round(4).to_string(index=False))
    print('\n--- press vs no-reward cues, same epoch ---')
    print(cmp.round(4).to_string(index=False))
    print(f'\nOutputs -> {OUT}')


if __name__ == '__main__':
    main()
