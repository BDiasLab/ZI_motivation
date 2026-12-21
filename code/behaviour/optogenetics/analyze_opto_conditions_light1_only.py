import pandas as pd
import matplotlib
matplotlib.use('Agg')  # Non-interactive backend
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

# Load the data
df = pd.read_csv('pressing_rates_summary_opto.csv')

# Filter for only Light 1 ON and Outside Light 1
df = df[df['light_type'].isin(['Light 1 ON', 'Outside Light 1'])]

# Pivot to get conditions as columns for comparison
pivot_df = df.pivot_table(
    index=['animal', 'sex', 'light_type'],
    columns='condition',
    values='avg_pressing_rate_per_sec'
).reset_index()

# Compute difference: light_stim - random_stim
pivot_df['difference'] = pivot_df['light_stim'] - pivot_df['random_stim']

print("=== Per-Animal Differences (light_stim - random_stim) ===")
print("(Light 1 ON and Outside Light 1 only)")
print(pivot_df.to_string(index=False))
print()

# Save the difference table
pivot_df.to_csv('pressing_rate_differences_light1_only.csv', index=False)
print("Saved to: pressing_rate_differences_light1_only.csv\n")

# Summary statistics by sex and light type
summary = pivot_df.groupby(['sex', 'light_type']).agg({
    'light_stim': ['mean', 'std'],
    'random_stim': ['mean', 'std'],
    'difference': ['mean', 'std', 'count']
}).round(4)
print("=== Summary by Sex and Light Type ===")
print(summary)
print()

# === Statistical Tests ===
print("="*70)
print("=== Statistical Tests ===")
print("="*70)

# 1. Paired t-test: light_stim vs random_stim within each sex and light type
print("\n--- Paired t-test: light_stim vs random_stim (within animals) ---")
for sex in pivot_df['sex'].unique():
    for lt in ['Light 1 ON', 'Outside Light 1']:
        subset = pivot_df[(pivot_df['sex'] == sex) & (pivot_df['light_type'] == lt)].dropna(subset=['light_stim', 'random_stim'])
        if len(subset) >= 2:
            t_stat, p_val = stats.ttest_rel(subset['light_stim'], subset['random_stim'])
            print(f"{sex:8} | {lt:16} | t={t_stat:7.3f}, p={p_val:.4f} {'*' if p_val < 0.05 else ''}")

# 2. Independent t-test: male vs female within each condition and light type
print("\n--- Independent t-test: Male vs Female ---")
for lt in ['Light 1 ON', 'Outside Light 1']:
    for cond in ['light_stim', 'random_stim', 'difference']:
        lt_data = pivot_df[pivot_df['light_type'] == lt]
        male_vals = lt_data[lt_data['sex'] == 'male'][cond].dropna()
        female_vals = lt_data[lt_data['sex'] == 'female'][cond].dropna()
        if len(male_vals) >= 2 and len(female_vals) >= 2:
            t_stat, p_val = stats.ttest_ind(male_vals, female_vals)
            print(f"{lt:16} | {cond:12} | t={t_stat:7.3f}, p={p_val:.4f} {'*' if p_val < 0.05 else ''}")
print()

# Get unique sexes and light types
sexes = pivot_df['sex'].unique()
light_types = ['Light 1 ON', 'Outside Light 1']

# Create visualization - 2 rows (sex) x 3 columns (plots)
fig, axes = plt.subplots(2, 3, figsize=(15, 10))

for row, sex in enumerate(sexes):
    sex_data = pivot_df[pivot_df['sex'] == sex]

    # Plot 1: Bar plot comparing conditions for each light type
    ax1 = axes[row, 0]
    x = np.arange(len(light_types))
    width = 0.35

    means_light_stim = [sex_data[sex_data['light_type'] == lt]['light_stim'].mean() for lt in light_types]
    means_random_stim = [sex_data[sex_data['light_type'] == lt]['random_stim'].mean() for lt in light_types]
    std_light_stim = [sex_data[sex_data['light_type'] == lt]['light_stim'].std() for lt in light_types]
    std_random_stim = [sex_data[sex_data['light_type'] == lt]['random_stim'].std() for lt in light_types]

    # Handle NaN for std (when only one sample)
    std_light_stim = [0 if pd.isna(s) else s for s in std_light_stim]
    std_random_stim = [0 if pd.isna(s) else s for s in std_random_stim]

    bars1 = ax1.bar(x - width/2, means_random_stim, width, yerr=std_random_stim,
                    label='random_stim', color='#5DA5DA', capsize=5)
    bars2 = ax1.bar(x + width/2, means_light_stim, width, yerr=std_light_stim,
                    label='light_stim', color='#FAA43A', capsize=5)

    ax1.set_ylabel('Pressing Rate (presses/sec)')
    ax1.set_title(f'{sex.capitalize()}: Average Pressing Rate by Condition')
    ax1.set_xticks(x)
    ax1.set_xticklabels(['Light 1 ON', 'Outside\nLight 1'], fontsize=9)
    ax1.legend()
    ax1.set_ylim(0, None)

    # Plot 2: Difference bar plot
    ax2 = axes[row, 1]
    diff_means = [sex_data[sex_data['light_type'] == lt]['difference'].mean() for lt in light_types]
    diff_stds = [sex_data[sex_data['light_type'] == lt]['difference'].std() for lt in light_types]

    # Handle NaN
    diff_means = [0 if pd.isna(m) else m for m in diff_means]
    diff_stds = [0 if pd.isna(s) else s for s in diff_stds]

    colors = ['#60BD68' if d >= 0 else '#F15854' for d in diff_means]
    bars = ax2.bar(x, diff_means, width=0.5, yerr=diff_stds, color=colors, capsize=5)

    ax2.axhline(y=0, color='black', linestyle='-', linewidth=0.5)
    ax2.set_ylabel('Difference in Pressing Rate\n(light_stim - random_stim)')
    ax2.set_title(f'{sex.capitalize()}: Effect of Condition')
    ax2.set_xticks(x)
    ax2.set_xticklabels(['Light 1 ON', 'Outside\nLight 1'], fontsize=9)

    # Add value labels on bars
    for bar, val in zip(bars, diff_means):
        height = bar.get_height()
        ax2.annotate(f'{val:.4f}',
                    xy=(bar.get_x() + bar.get_width() / 2, height),
                    xytext=(0, 3 if height >= 0 else -12),
                    textcoords="offset points",
                    ha='center', va='bottom' if height >= 0 else 'top',
                    fontsize=9)

    # Plot 3: Individual animal differences (paired plot)
    ax3 = axes[row, 2]
    markers = ['o', 's']
    colors_scatter = ['#4D4D4D', '#F17CB0']

    for lt, marker, color in zip(light_types, markers, colors_scatter):
        subset = sex_data[sex_data['light_type'] == lt]
        label = lt.replace(' ON', '').replace('Outside ', 'Outside\n')
        ax3.scatter(subset['random_stim'], subset['light_stim'],
                    label=label, marker=marker, s=80, alpha=0.7, color=color)

        # Add animal labels
        for _, row_data in subset.iterrows():
            ax3.annotate(row_data['animal'], (row_data['random_stim'], row_data['light_stim']),
                        xytext=(3, 3), textcoords='offset points', fontsize=7, alpha=0.7)

    # Add diagonal line (no difference line)
    max_val = max(sex_data[['light_stim', 'random_stim']].max().max() * 1.1, 0.35)
    ax3.plot([0, max_val], [0, max_val], 'k--', alpha=0.5, label='No difference')
    ax3.set_xlabel('random_stim (presses/sec)')
    ax3.set_ylabel('light_stim (presses/sec)')
    ax3.set_title(f'{sex.capitalize()}: Individual Animals')
    ax3.legend(loc='upper left', fontsize=8)
    ax3.set_xlim(0, max_val)
    ax3.set_ylim(0, max_val)

plt.tight_layout()
plt.savefig('opto_condition_comparison_light1_only.png', dpi=150, bbox_inches='tight')
plt.savefig('opto_condition_comparison_light1_only.pdf', bbox_inches='tight')
print("Figures saved: opto_condition_comparison_light1_only.png and .pdf")

# Additional summary figure comparing sexes
fig2, axes2 = plt.subplots(1, 2, figsize=(10, 5))

# Plot differences by sex side-by-side for each light type
for i, lt in enumerate(light_types):
    ax = axes2[i]
    lt_data = pivot_df[pivot_df['light_type'] == lt]

    x_pos = np.arange(len(sexes))
    means = [lt_data[lt_data['sex'] == s]['difference'].mean() for s in sexes]
    stds = [lt_data[lt_data['sex'] == s]['difference'].std() for s in sexes]

    # Handle NaN
    means = [0 if pd.isna(m) else m for m in means]
    stds = [0 if pd.isna(s) else s for s in stds]

    colors = ['#E377C2' if s == 'female' else '#17BECF' for s in sexes]
    bars = ax.bar(x_pos, means, yerr=stds, color=colors, capsize=5, width=0.5)

    ax.axhline(y=0, color='black', linestyle='-', linewidth=0.5)
    ax.set_ylabel('Difference (light_stim - random_stim)')
    ax.set_title(f'{lt}')
    ax.set_xticks(x_pos)
    ax.set_xticklabels([s.capitalize() for s in sexes])

    # Add individual points
    for j, s in enumerate(sexes):
        s_data = lt_data[lt_data['sex'] == s]['difference'].dropna()
        ax.scatter([j] * len(s_data), s_data, color='black', alpha=0.5, s=40, zorder=5)

    # Add value labels
    for bar, val in zip(bars, means):
        height = bar.get_height()
        ax.annotate(f'{val:.4f}',
                   xy=(bar.get_x() + bar.get_width() / 2, height),
                   xytext=(0, 3 if height >= 0 else -12),
                   textcoords="offset points",
                   ha='center', va='bottom' if height >= 0 else 'top',
                   fontsize=10)

plt.suptitle('Condition Effect (light_stim - random_stim) by Sex\n(Light 1 ON and Outside Light 1 only)', fontsize=12, fontweight='bold')
plt.tight_layout()
plt.savefig('opto_sex_comparison_light1_only.png', dpi=150, bbox_inches='tight')
plt.savefig('opto_sex_comparison_light1_only.pdf', bbox_inches='tight')
print("Sex comparison figures saved: opto_sex_comparison_light1_only.png and .pdf")

# === NEW COMPARISON: Light 1 vs Outside Light 1 difference by sex and condition ===
print("\n" + "="*70)
print("=== Light 1 ON vs Outside Light 1 Difference (Stimulation Selectivity) ===")
print("="*70)

# Reshape data to compare Light 1 ON vs Outside Light 1 for each animal/condition
light1_data = pivot_df[pivot_df['light_type'] == 'Light 1 ON'][['animal', 'sex', 'light_stim', 'random_stim']].copy()
light1_data.columns = ['animal', 'sex', 'light1_light_stim', 'light1_random_stim']

outside_data = pivot_df[pivot_df['light_type'] == 'Outside Light 1'][['animal', 'light_stim', 'random_stim']].copy()
outside_data.columns = ['animal', 'outside_light_stim', 'outside_random_stim']

# Merge the two
selectivity_df = light1_data.merge(outside_data, on='animal')

# Calculate selectivity (Light 1 - Outside) for each condition
selectivity_df['selectivity_light_stim'] = selectivity_df['light1_light_stim'] - selectivity_df['outside_light_stim']
selectivity_df['selectivity_random_stim'] = selectivity_df['light1_random_stim'] - selectivity_df['outside_random_stim']

print("\nPer-Animal Selectivity (Light 1 ON - Outside Light 1):")
print(selectivity_df[['animal', 'sex', 'selectivity_light_stim', 'selectivity_random_stim']].to_string(index=False))

# Summary by sex
print("\n=== Summary: Selectivity by Sex and Condition ===")
selectivity_summary = selectivity_df.groupby('sex').agg({
    'selectivity_light_stim': ['mean', 'std', 'count'],
    'selectivity_random_stim': ['mean', 'std', 'count']
}).round(4)
print(selectivity_summary)

# === Statistical Tests for Selectivity ===
print("\n" + "="*70)
print("=== Statistical Tests for Selectivity ===")
print("="*70)

# 1. Paired t-test: light_stim vs random_stim selectivity within each sex
print("\n--- Paired t-test: light_stim vs random_stim selectivity (within animals) ---")
for sex in selectivity_df['sex'].unique():
    subset = selectivity_df[selectivity_df['sex'] == sex].dropna(subset=['selectivity_light_stim', 'selectivity_random_stim'])
    if len(subset) >= 2:
        t_stat, p_val = stats.ttest_rel(subset['selectivity_light_stim'], subset['selectivity_random_stim'])
        print(f"{sex:8} | t={t_stat:7.3f}, p={p_val:.4f} {'*' if p_val < 0.05 else ''}")

# 2. Independent t-test: male vs female selectivity for each condition
print("\n--- Independent t-test: Male vs Female selectivity ---")
for cond in ['selectivity_light_stim', 'selectivity_random_stim']:
    male_vals = selectivity_df[selectivity_df['sex'] == 'male'][cond].dropna()
    female_vals = selectivity_df[selectivity_df['sex'] == 'female'][cond].dropna()
    if len(male_vals) >= 2 and len(female_vals) >= 2:
        t_stat, p_val = stats.ttest_ind(male_vals, female_vals)
        cond_label = cond.replace('selectivity_', '')
        print(f"{cond_label:12} | t={t_stat:7.3f}, p={p_val:.4f} {'*' if p_val < 0.05 else ''}")

# 3. One-sample t-test: is selectivity significantly different from 0?
print("\n--- One-sample t-test: Selectivity different from 0? ---")
for sex in selectivity_df['sex'].unique():
    for cond in ['selectivity_light_stim', 'selectivity_random_stim']:
        vals = selectivity_df[selectivity_df['sex'] == sex][cond].dropna()
        if len(vals) >= 2:
            t_stat, p_val = stats.ttest_1samp(vals, 0)
            cond_label = cond.replace('selectivity_', '')
            print(f"{sex:8} | {cond_label:12} | t={t_stat:7.3f}, p={p_val:.4f} {'*' if p_val < 0.05 else ''}")

# Save selectivity data
selectivity_df.to_csv('light1_vs_outside_selectivity.csv', index=False)
print("\nSelectivity data saved to: light1_vs_outside_selectivity.csv")

# Create selectivity comparison figure
fig3, axes3 = plt.subplots(1, 2, figsize=(12, 5))

# Plot 1: Selectivity by condition for each sex
ax = axes3[0]
x_pos = np.arange(2)  # light_stim, random_stim
width = 0.35

for i, sex in enumerate(sexes):
    sex_select = selectivity_df[selectivity_df['sex'] == sex]
    means = [sex_select['selectivity_light_stim'].mean(), sex_select['selectivity_random_stim'].mean()]
    stds = [sex_select['selectivity_light_stim'].std(), sex_select['selectivity_random_stim'].std()]

    # Handle NaN
    means = [0 if pd.isna(m) else m for m in means]
    stds = [0 if pd.isna(s) else s for s in stds]

    offset = (i - 0.5) * width
    color = '#E377C2' if sex == 'female' else '#17BECF'
    bars = ax.bar(x_pos + offset, means, width, yerr=stds, label=sex.capitalize(),
                  color=color, capsize=5, alpha=0.8)

    # Add individual points
    for j, col in enumerate(['selectivity_light_stim', 'selectivity_random_stim']):
        points = sex_select[col].dropna()
        ax.scatter([x_pos[j] + offset] * len(points), points, color='black', alpha=0.5, s=30, zorder=5)

ax.axhline(y=0, color='black', linestyle='-', linewidth=0.5)
ax.set_ylabel('Selectivity\n(Light 1 ON - Outside Light 1)')
ax.set_title('Stimulation Selectivity by Sex and Condition')
ax.set_xticks(x_pos)
ax.set_xticklabels(['light_stim', 'random_stim'])
ax.legend()

# Plot 2: Direct male vs female comparison for each condition
ax2 = axes3[1]
conditions = ['light_stim', 'random_stim']
x_pos = np.arange(len(sexes))

for i, cond in enumerate(conditions):
    col = f'selectivity_{cond}'
    means = [selectivity_df[selectivity_df['sex'] == s][col].mean() for s in sexes]
    stds = [selectivity_df[selectivity_df['sex'] == s][col].std() for s in sexes]

    # Handle NaN
    means = [0 if pd.isna(m) else m for m in means]
    stds = [0 if pd.isna(s) else s for s in stds]

    offset = (i - 0.5) * width
    color = '#FAA43A' if cond == 'light_stim' else '#5DA5DA'
    bars = ax2.bar(x_pos + offset, means, width, yerr=stds, label=cond,
                   color=color, capsize=5, alpha=0.8)

    # Add value labels
    for bar, val in zip(bars, means):
        height = bar.get_height()
        ax2.annotate(f'{val:.3f}',
                    xy=(bar.get_x() + bar.get_width() / 2, height),
                    xytext=(0, 3 if height >= 0 else -12),
                    textcoords="offset points",
                    ha='center', va='bottom' if height >= 0 else 'top',
                    fontsize=9)

ax2.axhline(y=0, color='black', linestyle='-', linewidth=0.5)
ax2.set_ylabel('Selectivity\n(Light 1 ON - Outside Light 1)')
ax2.set_title('Male vs Female Selectivity by Condition')
ax2.set_xticks(x_pos)
ax2.set_xticklabels([s.capitalize() for s in sexes])
ax2.legend()

plt.suptitle('Light 1 ON vs Outside Light 1: Stimulation Selectivity Comparison', fontsize=12, fontweight='bold')
plt.tight_layout()
plt.savefig('light1_selectivity_comparison.png', dpi=150, bbox_inches='tight')
plt.savefig('light1_selectivity_comparison.pdf', bbox_inches='tight')
print("Selectivity comparison figures saved: light1_selectivity_comparison.png and .pdf")
