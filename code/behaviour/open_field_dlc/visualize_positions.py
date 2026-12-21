import pandas as pd
import matplotlib
matplotlib.use('Agg')  # Non-interactive backend
import matplotlib.pyplot as plt
import numpy as np

# Load the data
df = pd.read_csv('/Users/laura/Desktop/GRADSCHOOL/DIAS/DLC_gq_gi_cont/gq_test_cnoDLC.csv')

# Filter out points with likelihood < 0.5
df = df[df['likelihood'] >= 0.5]
print(f"Kept {len(df)} points with likelihood >= 0.5")

# Get unique subjects
subjects = df['animal'].unique()
print(f"Found {len(subjects)} subjects: {subjects}")

# Create a figure with subplots for each subject
n_subjects = len(subjects)
n_cols = min(3, n_subjects)
n_rows = int(np.ceil(n_subjects / n_cols))

fig, axes = plt.subplots(n_rows, n_cols, figsize=(6*n_cols, 5*n_rows))

# Flatten axes array for easy iteration
if n_subjects == 1:
    axes = [axes]
else:
    axes = axes.flatten()

# Plot each subject
for idx, subject in enumerate(subjects):
    ax = axes[idx]

    # Filter data for this subject
    subject_data = df[df['animal'] == subject]

    # Create scatter plot with color based on likelihood
    scatter = ax.scatter(
        subject_data['x'],
        subject_data['y'],
        c=subject_data['likelihood'],
        cmap='viridis',
        s=5,
        alpha=0.7,
        vmin=0,
        vmax=1
    )

    ax.set_xlabel('X Position')
    ax.set_ylabel('Y Position')
    ax.set_title(f'Subject: {subject}\n(n={len(subject_data)} points)')
    ax.invert_yaxis()  # Invert y-axis (common for video coordinates)

    # Add colorbar
    cbar = plt.colorbar(scatter, ax=ax)
    cbar.set_label('Likelihood')

# Hide empty subplots
for idx in range(n_subjects, len(axes)):
    axes[idx].set_visible(False)

plt.suptitle('Position Distribution by Subject (Color = Likelihood)', fontsize=14, y=1.02)
plt.tight_layout()
plt.savefig('/Users/laura/Desktop/GRADSCHOOL/DIAS/DLC_gq_gi_cont/position_distribution.png', dpi=150, bbox_inches='tight')
plt.show()

print("\nPlot saved to: position_distribution.png")
