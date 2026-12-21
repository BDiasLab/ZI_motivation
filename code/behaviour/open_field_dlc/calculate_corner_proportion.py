import pandas as pd

# Load the data
df = pd.read_csv('/Users/laura/Desktop/GRADSCHOOL/DIAS/DLC_gq_gi_cont/gq_test_cnoDLC.csv')

# Filter out points with likelihood < 0.5
df = df[df['likelihood'] >= 0.5]

# Define right top corner (200x200 box)
# Right: x >= (max_x - 200)
# Top: y <= 200 (since y=0 is at top in video coordinates)

# Get the x range to define "right"
max_x = df['x'].max()
right_threshold = max_x - 200

print(f"Data x range: {df['x'].min():.1f} - {max_x:.1f}")
print(f"Data y range: {df['y'].min():.1f} - {df['y'].max():.1f}")
print(f"\nRight top corner defined as: x >= {right_threshold:.1f} AND y <= 200")
print("=" * 60)

# Calculate proportion outside corner for each animal
results = []
for animal in sorted(df['animal'].unique()):
    animal_data = df[df['animal'] == animal]
    total_points = len(animal_data)

    # Points IN the right top corner
    in_corner = animal_data[(animal_data['x'] >= right_threshold) & (animal_data['y'] <= 200)]
    points_in_corner = len(in_corner)

    # Points OUTSIDE the right top corner
    points_outside = total_points - points_in_corner
    proportion_outside = points_outside / total_points if total_points > 0 else 0

    results.append({
        'animal': animal,
        'total_points': total_points,
        'in_corner': points_in_corner,
        'outside_corner': points_outside,
        'proportion_outside': proportion_outside
    })

    print(f"{animal}: {proportion_outside:.4f} ({points_outside}/{total_points} points outside)")

# Summary
print("=" * 60)
results_df = pd.DataFrame(results)
print(f"\nMean proportion outside: {results_df['proportion_outside'].mean():.4f}")
print(f"Min: {results_df['proportion_outside'].min():.4f}")
print(f"Max: {results_df['proportion_outside'].max():.4f}")

# Save to CSV
results_df.to_csv('/Users/laura/Desktop/GRADSCHOOL/DIAS/DLC_gq_gi_cont/corner_proportions.csv', index=False)
print("\nResults saved to: corner_proportions.csv")
