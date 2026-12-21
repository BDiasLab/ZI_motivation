import pandas as pd
import matplotlib
matplotlib.use('Agg')  # Non-interactive backend
import matplotlib.pyplot as plt
import numpy as np

# Load the data
df = pd.read_csv('pressing_rates_summary_opto.csv')

# Pivot to get conditions as columns for comparison
pivot_df = df.pivot_table(
    index=['animal', 'sex', 'light_type'],
    columns='condition',
    values='avg_pressing_rate_per_sec'
).reset_index()

# Compute difference: light_stim - random_stim
pivot_df['difference'] = pivot_df['light_stim'] - pivot_df['random_stim']

print("=== Per-Animal Differences (light_stim - random_stim) ===")
print(pivot_df.to_string(index=False))
print()

# Save the difference table
pivot_df.to_csv('pressing_rate_differences.csv', index=False)
print("Saved to: pressing_rate_differences.csv\n")

# Summary statistics by sex and light type
summary = pivot_df.groupby(['sex', 'light_type']).agg({
    'light_stim': ['mean', 'std'],
    'random_stim': ['mean', 'std'],
    'difference': ['mean', 'std', 'count']
}).round(4)
print("=== Summary by Sex and Light Type ===")
print(summary)
print()

# Get unique sexes and light types
sexes = pivot_df['sex'].unique()
light_types = ['Light 1 ON', 'Light 2 ON', 'Outside Light 1']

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
    ax1.set_xticklabels(['Light 1', 'Light 2', 'Outside\nLight 1'], fontsize=9)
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
    ax2.set_xticklabels(['Light 1', 'Light 2', 'Outside\nLight 1'], fontsize=9)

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
    markers = ['o', 's', '^']
    colors_scatter = ['#4D4D4D', '#B276B2', '#F17CB0']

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
plt.savefig('opto_condition_comparison_by_sex.png', dpi=150, bbox_inches='tight')
plt.savefig('opto_condition_comparison_by_sex.pdf', bbox_inches='tight')
print("Figures saved: opto_condition_comparison_by_sex.png and .pdf")

# Additional summary figure comparing sexes
fig2, axes2 = plt.subplots(1, 3, figsize=(14, 5))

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

plt.suptitle('Condition Effect (light_stim - random_stim) by Sex', fontsize=12, fontweight='bold')
plt.tight_layout()
plt.savefig('opto_sex_comparison.png', dpi=150, bbox_inches='tight')
plt.savefig('opto_sex_comparison.pdf', bbox_inches='tight')
print("Sex comparison figures saved: opto_sex_comparison.png and .pdf")
