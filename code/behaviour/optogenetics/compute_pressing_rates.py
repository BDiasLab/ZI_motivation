import pandas as pd
import numpy as np

# Load the data
lights_df = pd.read_csv('box5_lights.csv', encoding='utf-8-sig')
lever_df = pd.read_csv('box7_lever.csv', encoding='utf-8-sig')

# Clean column names (remove any extra whitespace)
lights_df.columns = lights_df.columns.str.strip()
lever_df.columns = lever_df.columns.str.strip()

# Normalize date format (convert to consistent format)
lights_df['Date'] = pd.to_datetime(lights_df['Date']).dt.strftime('%m/%d/%Y')
lever_df['Date'] = pd.to_datetime(lever_df['Date']).dt.strftime('%m/%d/%Y')

# Create session identifier from Date + Clock time
lights_df['session'] = lights_df['Date'].astype(str) + '_' + lights_df['Clock time'].astype(str)
lever_df['session'] = lever_df['Date'].astype(str) + '_' + lever_df['Clock time'].astype(str)

# Filter for Light 1 ON and Light 2 ON events only
lights_df = lights_df[lights_df['Element/Status'].isin(['Light 1 ON', 'Light 2 ON'])]

# Block duration in seconds
BLOCK_DURATION = 20

# Store results
results = []
outside_results = []

# Process each unique session
for session in lights_df['session'].unique():
    # Get light events for this session
    session_lights = lights_df[lights_df['session'] == session].copy()

    # Get lever presses for this session
    session_lever = lever_df[lever_df['session'] == session].copy()

    if session_lever.empty:
        continue

    # Extract date and clock time for the output
    date = session_lights['Date'].iloc[0]
    clock_time = session_lights['Clock time'].iloc[0]

    # Get animal ID if available
    animal = session_lever['animal'].iloc[0] if 'animal' in session_lever.columns else 'unknown'

    # Get Light 1 ON windows for calculating "outside" pressing rate
    light1_events = session_lights[session_lights['Element/Status'] == 'Light 1 ON']
    light1_windows = [(row['Time'], row['Time'] + BLOCK_DURATION) for _, row in light1_events.iterrows()]

    # Process each light event (Light 1 ON and Light 2 ON blocks)
    for _, light_row in session_lights.iterrows():
        light_type = light_row['Element/Status']
        block_start = light_row['Time']
        block_end = block_start + BLOCK_DURATION
        block_index = light_row['Index']

        # Count lever presses within the 20-second block
        presses_in_block = session_lever[
            (session_lever['Time'] >= block_start) &
            (session_lever['Time'] < block_end)
        ]

        press_count = len(presses_in_block)
        pressing_rate = press_count / BLOCK_DURATION  # presses per second

        results.append({
            'animal': animal,
            'Date': date,
            'Clock time': clock_time,
            'block_index': block_index,
            'light_type': light_type,
            'block_start_time': block_start,
            'block_end_time': block_end,
            'press_count': press_count,
            'pressing_rate_per_sec': pressing_rate
        })

    # Calculate pressing rate OUTSIDE Light 1 ON windows
    # Determine session duration (from first to last lever press or light event)
    all_times = list(session_lever['Time']) + list(session_lights['Time'])
    session_start = 0  # Assume session starts at time 0
    session_end = max(all_times) + BLOCK_DURATION  # Add buffer for last block

    # Calculate total time inside Light 1 ON windows
    total_light1_time = len(light1_windows) * BLOCK_DURATION

    # Count presses outside Light 1 ON windows
    def is_outside_light1(press_time):
        for start, end in light1_windows:
            if start <= press_time < end:
                return False
        return True

    presses_outside = session_lever[session_lever['Time'].apply(is_outside_light1)]
    presses_outside_count = len(presses_outside)

    # Calculate time outside Light 1 ON (approximate based on session duration)
    time_outside_light1 = session_end - session_start - total_light1_time

    if time_outside_light1 > 0:
        pressing_rate_outside = presses_outside_count / time_outside_light1
    else:
        pressing_rate_outside = 0

    outside_results.append({
        'animal': animal,
        'Date': date,
        'Clock time': clock_time,
        'light_type': 'Outside Light 1',
        'total_presses': presses_outside_count,
        'total_time_sec': time_outside_light1,
        'avg_pressing_rate_per_sec': pressing_rate_outside
    })

# Create results DataFrame
results_df = pd.DataFrame(results)
outside_df = pd.DataFrame(outside_results)

# Save detailed results
results_df.to_csv('pressing_rates_by_block.csv', index=False)
print("Detailed block-by-block results saved to: pressing_rates_by_block.csv")
print(f"Total blocks analyzed: {len(results_df)}")

# Compute average pressing rates per session and light type
if not results_df.empty:
    summary = results_df.groupby(['animal', 'Date', 'Clock time', 'light_type']).agg({
        'press_count': ['sum', 'mean'],
        'pressing_rate_per_sec': 'mean'
    }).round(4)

    summary.columns = ['total_presses', 'avg_presses_per_block', 'avg_pressing_rate_per_sec']
    summary = summary.reset_index()

    # Add outside Light 1 results
    outside_summary = outside_df[['animal', 'Date', 'Clock time', 'light_type',
                                   'total_presses', 'avg_pressing_rate_per_sec']].copy()
    outside_summary['avg_presses_per_block'] = np.nan  # Not applicable for outside

    # Combine summaries
    full_summary = pd.concat([summary, outside_summary], ignore_index=True)

    full_summary.to_csv('pressing_rates_summary.csv', index=False)
    print("\nSummary by session and light type saved to: pressing_rates_summary.csv")

    print("\n--- Summary Preview ---")
    print(full_summary.to_string())

    # Overall averages by light type
    print("\n--- Overall Average Pressing Rates by Light Type ---")
    overall = full_summary.groupby('light_type')['avg_pressing_rate_per_sec'].agg(['mean', 'std', 'count'])
    overall.columns = ['mean_rate', 'std_rate', 'n_sessions']
    print(overall.round(4))
else:
    print("No matching data found between lights and lever files.")

# Save outside Light 1 detailed results
outside_df.to_csv('pressing_rates_outside_light1.csv', index=False)
print("\nOutside Light 1 results saved to: pressing_rates_outside_light1.csv")
