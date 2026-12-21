"""
Per-animal panels of the delayed-FR1 press-aligned response, to show the
between-animal variance behind the Fig. 3B group trace.

One subplot per animal: mean +/- SEM across all that animal's isolated press
trials, pooled over sessions. Press onset at 0, reward delivery at +2 s.

Produces both normalisations, because they give very different impressions:
  fig_fr1_per_animal.png          session-wide z  (as the Methods describe)
  fig_fr1_per_animal_pertrial.png per-trial baseline z (as Fig. 3B was made)
"""
import sys, re, glob
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from waveform_core import preprocess_session, event_times, extract_segments

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats

OUT = HERE / 'output'
FR1 = Path('/Users/laura/Desktop/fiber/comparing_paradigms_fiber/fr1_no_retr_delay')
COHORTS = ['h166', 'h170', 'h22h24', 'h54h60']
PRE, POST, FS = 0.5, 3.0, 50.0
MIN_ISI = 4.0
REWARD = 2.0
ANIMAL_RE = re.compile(r'^(h\d+\.\d+)')


def collect():
    per_animal, sessions = {}, {}
    seen = set()
    for coh in COHORTS:
        for f in sorted(glob.glob(str(FR1 / coh / '*.csv'))):
            n = Path(f).name
            if not re.search(r'noretr|no_retr', n) or n in seen:
                continue
            seen.add(n)
            try:
                sess = preprocess_session(f)
            except Exception:
                continue
            ev = event_times(sess, 'Input0', 'rising')
            if ev.size == 0:
                continue
            segs, t, _ = extract_segments(sess, ev, PRE, POST,
                                          min_isi=MIN_ISI, target_fs=FS)
            if segs.shape[0] < 3:
                continue
            a = ANIMAL_RE.match(n).group(1)
            per_animal.setdefault(a, []).append(segs)
            sessions.setdefault(a, []).append(n)
    return per_animal, sessions, t


def renorm(segs, t):
    """Per-trial baseline z: each trial divided by the SD of its own baseline."""
    pre = t < 0
    out = []
    for s in segs:
        sd = s[pre].std()
        out.append((s - s[pre].mean()) / sd if sd > 0 else s - s[pre].mean())
    return np.vstack(out)


def make_figure(per_animal, sessions, t, mode, fname, subtitle):
    animals = sorted(per_animal, key=lambda a: (a.split('.')[0], a))
    n = len(animals)
    ncol = 4
    nrow = int(np.ceil((n + 1) / ncol))

    data = {}
    for a in animals:
        S = np.vstack(per_animal[a])
        if mode == 'pertrial':
            S = renorm(S, t)
        data[a] = S

    all_means = np.vstack([d.mean(axis=0) for d in data.values()])
    lo = np.percentile(all_means, 0.5) - 0.35
    hi = np.percentile(all_means, 99.5) + 0.35

    fig, axes = plt.subplots(nrow, ncol, figsize=(3.1 * ncol, 2.5 * nrow),
                             sharex=True, sharey=True)
    axes = axes.ravel()

    for ax, a in zip(axes, animals):
        S = data[a]
        m = S.mean(axis=0)
        se = stats.sem(S, axis=0)
        ax.fill_between(t, m - se, m + se, color='tab:green', alpha=.30, lw=0)
        ax.plot(t, m, color='tab:green', lw=1.5)
        ax.axvline(0, color='r', ls=':', lw=1)
        ax.axvline(REWARD, color='b', ls=':', lw=1)
        ax.axhline(0, color='0.5', lw=.6)
        peak = m[(t >= 0) & (t < 0.6)].max()
        dip = m[(t >= 1) & (t < 2)].mean()
        ax.set_title(f'{a}   {S.shape[0]} trials / {len(sessions[a])} sess.\n'
                     f'peak {peak:+.2f}   dip {dip:+.2f}', fontsize=8)
        ax.tick_params(labelsize=7)

    # final panel: every animal mean, with the group mean on top
    ax = axes[len(animals)]
    for a in animals:
        ax.plot(t, data[a].mean(axis=0), lw=0.8, alpha=.55)
    gm = np.mean([data[a].mean(axis=0) for a in animals], axis=0)
    ax.plot(t, gm, color='k', lw=2.2)
    ax.axvline(0, color='r', ls=':', lw=1)
    ax.axvline(REWARD, color='b', ls=':', lw=1)
    ax.axhline(0, color='0.5', lw=.6)
    ax.set_title(f'ALL {len(animals)} animals\nblack = group mean', fontsize=8)
    ax.tick_params(labelsize=7)

    for ax in axes[len(animals) + 1:]:
        ax.axis('off')

    axes[0].set_ylim(lo, hi)
    axes[0].set_xlim(-PRE, POST)
    for i in range(len(animals) + 1):
        if i % ncol == 0:
            axes[i].set_ylabel('Z-score (dF/F)', fontsize=8)
        if i >= len(animals) + 1 - ncol:
            axes[i].set_xlabel('Time from press (sec)', fontsize=8)
    for ax in axes[max(0, len(animals) + 1 - ncol):len(animals) + 1]:
        ax.set_xlabel('Time from press (sec)', fontsize=8)

    fig.suptitle('Delayed-FR1: press-aligned response, every animal separately\n'
                 + subtitle + '   |   red = press onset, blue = reward delivery (+2 s)',
                 fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(OUT / f'{fname}.png', dpi=200)
    fig.savefig(OUT / f'{fname}.pdf')
    plt.close(fig)

    rows = [dict(animal=a, n_sessions=len(sessions[a]), n_trials=data[a].shape[0],
                 peak=float(data[a].mean(axis=0)[(t >= 0) & (t < 0.6)].max()),
                 dip_1to2s=float(data[a].mean(axis=0)[(t >= 1) & (t < 2)].mean()),
                 post_reward=float(data[a].mean(axis=0)[t >= 2.2].mean()))
            for a in animals]
    return pd.DataFrame(rows)


def main():
    per_animal, sessions, t = collect()
    print(f'{len(per_animal)} animals\n')
    s1 = make_figure(per_animal, sessions, t, 'session',
                     'fig_fr1_per_animal',
                     'session-wide z-scoring (as Methods describe)')
    s2 = make_figure(per_animal, sessions, t, 'pertrial',
                     'fig_fr1_per_animal_pertrial',
                     'per-trial baseline z-scoring (as Fig. 3B was made)')
    s = s1.merge(s2, on=['animal', 'n_sessions', 'n_trials'],
                 suffixes=('_sessionz', '_pertrialz'))
    s.to_csv(OUT / 'fr1_per_animal_summary.csv', index=False)
    pd.set_option('display.width', 200)
    print(s.round(3).to_string(index=False))
    print(f'\nOutputs -> {OUT}')


if __name__ == '__main__':
    main()
