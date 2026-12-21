import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

# Load the data
df = pd.read_csv('/Users/laura/Desktop/GRADSCHOOL/DIAS/DLC_gq_gi_cont/corner_proportions.csv')

# Filter out GQ group, keep only GI and cont
df = df[df['group'].isin(['GI', 'cont'])]

print("Data for analysis:")
print(df[['animal', 'group', 'sex', 'proportion_outside']])

# Statistical comparison
gi_data = df[df['group'] == 'GI']['proportion_outside']
cont_data = df[df['group'] == 'cont']['proportion_outside']

# Test normality with Shapiro-Wilk
_, p_norm_gi = stats.shapiro(gi_data)
_, p_norm_cont = stats.shapiro(cont_data)
print(f"\nNormality tests (Shapiro-Wilk):")
print(f"  GI: p={p_norm_gi:.4f}")
print(f"  cont: p={p_norm_cont:.4f}")

# Use appropriate test based on normality
is_normal = (p_norm_gi > 0.05) and (p_norm_cont > 0.05)

if is_normal:
    t_stat, p_value = stats.ttest_ind(gi_data, cont_data)
    test_name = "t-test"
    print(f"\nData is normally distributed (p > 0.05)")
    print(f"Independent t-test: t={t_stat:.3f}, p={p_value:.4f}")
else:
    u_stat, p_value = stats.mannwhitneyu(gi_data, cont_data, alternative='two-sided')
    test_name = "Mann-Whitney U"
    print(f"\nData is NOT normally distributed (p <= 0.05)")
    print(f"Mann-Whitney U test: U={u_stat:.1f}, p={p_value:.4f}")

# Create figure
fig, ax = plt.subplots(figsize=(6, 7))

# Box plot
box_positions = [0, 1]
bp = ax.boxplot([cont_data, gi_data], positions=box_positions, widths=0.5,
                patch_artist=True, showfliers=False)

# Style box plots
for patch in bp['boxes']:
    patch.set_facecolor('lightgray')
    patch.set_alpha(0.5)

# Add individual data points with jitter, color by sex
colors = {'fem': '#E91E63', 'male': '#2196F3'}  # Pink for female, blue for male
jitter_amount = 0.08

for i, group in enumerate(['cont', 'GI']):
    group_data = df[df['group'] == group]
    for _, row in group_data.iterrows():
        x_pos = i + np.random.uniform(-jitter_amount, jitter_amount)
        ax.scatter(x_pos, row['proportion_outside'],
                   c=colors[row['sex']], s=80, edgecolor='black',
                   linewidth=1, zorder=5, alpha=0.8)

# Add legend for sex
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0], [0], marker='o', color='w', markerfacecolor='#E91E63',
           markersize=10, markeredgecolor='black', label='Female'),
    Line2D([0], [0], marker='o', color='w', markerfacecolor='#2196F3',
           markersize=10, markeredgecolor='black', label='Male')
]
ax.legend(handles=legend_elements, loc='upper right')

# Add statistics annotation
y_max = df['proportion_outside'].max()
ax.plot([0, 0, 1, 1], [y_max + 0.05, y_max + 0.08, y_max + 0.08, y_max + 0.05],
        'k-', linewidth=1)
sig_text = f'{test_name}: p = {p_value:.3f}' if p_value >= 0.001 else f'{test_name}: p < 0.001'
ax.text(0.5, y_max + 0.10, sig_text, ha='center', va='bottom', fontsize=11)

# Labels and formatting
ax.set_xticks([0, 1])
ax.set_xticklabels(['cont', 'GI'], fontsize=12)
ax.set_ylabel('Proportion outside corner', fontsize=12)
ax.set_title('Corner Proportion: GI vs Control', fontsize=14)
ax.set_ylim(0, y_max + 0.18)

# Add sample sizes
ax.text(0, -0.05, f'n={len(cont_data)}', ha='center', va='top', fontsize=10)
ax.text(1, -0.05, f'n={len(gi_data)}', ha='center', va='top', fontsize=10)

plt.tight_layout()
plt.savefig('/Users/laura/Desktop/GRADSCHOOL/DIAS/DLC_gq_gi_cont/gi_vs_cont_boxplot.png',
            dpi=150, bbox_inches='tight')
print("\nPlot saved to: gi_vs_cont_boxplot.png")
