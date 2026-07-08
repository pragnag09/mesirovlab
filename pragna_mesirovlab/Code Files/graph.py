import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

test_scores = pd.read_csv('ssGSEA_scores.tsv', sep='\t', index_col=0)

print("Available columns:")
print(test_scores.columns.tolist())
# map timepoints (S, M, E to days 0, 14, 180)
def get_timepoint_day(col_name):
    if col_name.endswith('_S'):
        return 0
    elif col_name.endswith('_M'):
        return 14
    elif col_name.endswith('_E'):
        return 180
    return None

pathways = test_scores.index.tolist()
colors = {'BIOCARTA_ERK_PATHWAY': '#5BA3CF', 'ST_JNK_MAPK_PATHWAY': '#F4C542'}

fig, ax = plt.subplots(figsize=(6, 4))

for pathway in pathways:
    # organize data by patient and timepoint
    patient_data = {}
    for col in test_scores.columns:
        day = get_timepoint_day(col)
        if day is not None:
            # extract patient ID (ex. P13 from P13_S)
            patient_id = col.rsplit('_', 1)[0]
            if patient_id not in patient_data:
                patient_data[patient_id] = {}
            patient_data[patient_id][day] = test_scores.loc[pathway, col]

    day_to_position = {0: 0, 14: 1, 180: 2}
    days = sorted(day_to_position.keys())
    positions = [day_to_position[day] for day in days]

    # calculate mean and std for each timepoint
    data_by_time = {}
    for patient_id, timepoints in patient_data.items():
        for day, value in timepoints.items():
            if day not in data_by_time:
                data_by_time[day] = []
            data_by_time[day].append(value)

    means = [np.mean(data_by_time[day]) for day in days]
    stds = [np.std(data_by_time[day]) for day in days]

    color = colors.get(pathway, '999999')

    # plot mean line
    ax.plot(positions, means, color=color, linewidth=2, label=pathway.replace('_', ' '))

    # plot confidence band (mean ± std)
    ax.fill_between(positions, 
                     [m - s for m, s in zip(means, stds)],
                     [m + s for m, s in zip(means, stds)],
                     color=color, alpha=0.3)

    # plot individual patient traces with dashed lines
    for patient_id, timepoints in patient_data.items():
        patient_days = sorted(timepoints.keys())
        patient_positions = [day_to_position[day] for day in patient_days]
        patient_values = [timepoints[day] for day in patient_days]

        # only plot if patient has at least 2 timepoints
        if len(patient_days) >= 2:
            ax.plot(patient_positions, patient_values, 
                   color=color, linestyle='--', alpha=0.4, linewidth=0.8)
            
print("\nPatient timepoint coverage:")
for pathway in pathways:
    print(f"\n{pathway}:")
    patient_data = {}
    for col in test_scores.columns:
        day = get_timepoint_day(col)
        if day is not None:
            patient_id = col.rsplit('_', 1)[0]
            if patient_id not in patient_data:
                patient_data[patient_id] = []
            patient_data[patient_id].append(day)

    for patient_id, days in sorted(patient_data.items()):
        print(f"  {patient_id}: {sorted(days)}")

ax.set_xlabel('Day', fontsize=12)
ax.set_ylabel('Pathway activity', fontsize=12)
ax.set_title('Continuous low dose ribociclib - Resistant', fontsize=11, pad=10)
ax.axhline(y=0, color='black', linestyle='-', linewidth=0.5)
ax.set_xticks([0, 1, 2])
ax.set_xticklabels(['0', '14', '180'])
ax.set_ylim(0.5, 0.8)
ax.legend(title='Pathway', loc='upper right', frameon=True)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()
plt.savefig('pathway_activity_timeseries.png', dpi=300, bbox_inches='tight')
plt.show()

print("Plot saved as 'pathway_activity_timeseries.png'")