import pandas as pd

# Load the existing opto file to get sex and condition mappings
opto_existing = pd.read_csv('pressing_rates_summary_opto.csv')

# Create mapping from (animal, Date) to (sex, condition)
# Normalize date format
opto_existing['Date_norm'] = pd.to_datetime(opto_existing['Date']).dt.strftime('%-m/%-d/%Y')

mapping = opto_existing.groupby(['animal', 'Date_norm']).first()[['sex', 'condition']].reset_index()
mapping_dict = {(row['animal'], row['Date_norm']): (row['sex'], row['condition'])
                for _, row in mapping.iterrows()}

# Also create mapping with alternate date format
opto_existing['Date_norm2'] = pd.to_datetime(opto_existing['Date']).dt.strftime('%m/%d/%Y')
for _, row in opto_existing.iterrows():
    key = (row['animal'], row['Date_norm2'])
    if key not in mapping_dict:
        mapping_dict[key] = (row['sex'], row['condition'])

print("Mapping dictionary:")
for k, v in mapping_dict.items():
    print(f"  {k}: {v}")

# Load the new summary with Outside Light 1
summary = pd.read_csv('pressing_rates_summary.csv')

# Normalize date format in summary
summary['Date_norm'] = pd.to_datetime(summary['Date']).dt.strftime('%-m/%-d/%Y')

# Filter to only include sessions that have sex/condition info
# (i.e., only the opto experiment sessions)
results = []

for _, row in summary.iterrows():
    key = (row['animal'], row['Date_norm'])
    if key in mapping_dict:
        sex, condition = mapping_dict[key]
        results.append({
            'animal': row['animal'],
            'Date': row['Date_norm'],
            'sex': sex,
            'condition': condition,
            'Clock time': row['Clock time'],
            'light_type': row['light_type'],
            'total_presses': row['total_presses'],
            'avg_presses_per_block': row['avg_presses_per_block'],
            'avg_pressing_rate_per_sec': row['avg_pressing_rate_per_sec']
        })

new_opto = pd.DataFrame(results)

# Sort for readability
new_opto = new_opto.sort_values(['animal', 'Date', 'light_type']).reset_index(drop=True)

# Save
new_opto.to_csv('pressing_rates_summary_opto.csv', index=False)
print(f"\nUpdated opto summary saved with {len(new_opto)} rows")
print("\n--- Preview ---")
print(new_opto.to_string())
