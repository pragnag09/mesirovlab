"""
three types of visualizations for:
1. overall ssGSEA score boxplots 
2. coefficient of Variation (CV) boxplots across permutations 
3. representative cells analysis
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
from scipy import stats
import warnings
import os
warnings.filterwarnings('ignore')

from permute_ties import _reorder_ad_genes
from ssgsea_for_ties_reordering import single_sample_gsea

stat = "auc"

# load data
H5AD_FILE = 'GSE158724_md-clr_test-full.h5'
OUTPUT_DIR = 'all_arms_results'

N_PERMUTATIONS = 50
CELLS_PER_TIMEPOINT = 50  # sample 50 cells
N_REPRESENTATIVE_CELLS = 5  # per timepoint

# load gene sets
JNK_GENES = [
    'MAP3K5', 'MAPK8', 'MAPK9', 'MAPK10',  # core JNK pathway
    'MAP2K4', 'MAP2K7',  # MKK4/7
    'JUN', 'JUNB', 'JUND', 'FOS', 'FOSB',  # AP-1 components
    'ATF2', 'ATF3', 'ATF4',
    'ELK1', 'NFATC1', 'NFATC2', 'NFATC3'
]

ERK_GENES = [
    'MAPK1', 'MAPK3',  # ERK1/2
    'MAP2K1', 'MAP2K2',  # MEK1/2
    'BRAF', 'RAF1', 'ARAF',
    'HRAS', 'KRAS', 'NRAS', 
    'ELK1', 'MYC', 'FOS', 'FOSB', 
    'EGFR', 'ERBB2', 'ERBB3', 'ERBB4'  # growth factor receptors
]

TIME_COLORS = {'S': '#ADD8E6', 'M': '#90EE90', 'E': '#FFB3BA'}
TIME_LABELS = {'S': 'Start', 'M': 'Mid', 'E': 'End'}
ARM_COLORS = {'A': '#4A90E2', 'B': '#F5A623', 'C': '#7ED321'}
ARM_NAMES = {
    'A': 'Letrozole Alone',
    'B': 'High Dose Intermittent',
    'C': 'Low Dose Continuous'
}


def extract_time_status(cell_barcode):
    parts = cell_barcode.split('_')
    if len(parts) >= 2:
        return parts[1]
    return None


def main():
    # output directory
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    adata = sc.read_h5ad(H5AD_FILE).T
    print(f"Loaded: {adata.n_vars} genes × {adata.n_obs} cells")
    
    # check for arm metadata
    if 'arm' not in adata.obs.columns:
        print("\nERROR: 'arm' column not found in h5 file.")
        print("Analysis requires arm assignments in the h5 file metadata.")
        return
    
    print(f"\nArm distribution: {adata.obs['arm'].value_counts().to_dict()}")
    
    # map cells to time status and arm
    cell_to_time = {}
    cell_to_arm = {}
    for cell in adata.obs_names:
        time_status = extract_time_status(cell)
        if time_status:
            cell_to_time[cell] = time_status
        cell_to_arm[cell] = adata.obs.loc[cell, 'arm']
    
    # group cells by arm and time status
    cells_by_arm_time = {}
    for arm in ['A', 'B', 'C']:
        cells_by_arm_time[arm] = {'S': [], 'M': [], 'E': []}
    
    for cell in adata.obs_names:
        if cell in cell_to_time and cell in cell_to_arm:
            arm = cell_to_arm[cell]
            time = cell_to_time[cell]
            if arm in cells_by_arm_time and time in cells_by_arm_time[arm]:
                cells_by_arm_time[arm][time].append(cell)
    
    # print cell counts
    for arm in ['A', 'B', 'C']:
        print(f"\nArm {arm}: {ARM_NAMES.get(arm, 'Unknown')}")
        for time in ['S', 'M', 'E']:
            print(f"  Time {time}: {len(cells_by_arm_time[arm][time])} cells")
    
    # sample cells per arm and timepoint
    print(f"\nSampling {CELLS_PER_TIMEPOINT} cells per arm-timepoint combination...")
    np.random.seed(42)
    selected_samples = {}
    
    for arm in ['A', 'B', 'C']:
        selected_samples[arm] = []
        print(f"\nArm {arm}:")
        for time in ['S', 'M', 'E']:
            available = cells_by_arm_time[arm][time]
            
            if len(available) > 0:
                n_samples = min(CELLS_PER_TIMEPOINT, len(available))
                time_selected = np.random.choice(available, size=n_samples, replace=False)
                selected_samples[arm].extend(time_selected)
                print(f"  Time {time}: Selected {n_samples} cells")
            else:
                print(f"  Time {time}: No cells available")
        
        print(f"  Total for Arm {arm}: {len(selected_samples[arm])} cells")
    
    # combine all selected samples
    all_selected = []
    for arm in ['A', 'B', 'C']:
        all_selected.extend(selected_samples[arm])
    
    print(f"\nTotal selected cells across all arms: {len(all_selected)}")

    adata_subset = adata[all_selected, :].copy()
    
    jnk_genes = pd.Series(JNK_GENES)
    erk_genes = pd.Series(ERK_GENES)
    
    jnk_genes_avail = [g for g in JNK_GENES if g in adata_subset.var_names]
    erk_genes_avail = [g for g in ERK_GENES if g in adata_subset.var_names]

    if len(jnk_genes_avail) == 0 or len(erk_genes_avail) == 0:
        print("\nERROR: No genes found in pathways.")
        return
    
    results = {'Sample': [], 'Time': [], 'Arm': [], 'Iteration': [], 'JNK_Score': [], 'ERK_Score': []}
    
    # permute ties
    print(f"\nPermuting ties: {N_PERMUTATIONS} permutations for {len(all_selected)} cells...")
    
    for iteration in range(N_PERMUTATIONS):
        if (iteration + 1) % 10 == 0:
            print(f"  Iteration {iteration + 1}/{N_PERMUTATIONS}")
        
        permuted_adata = _reorder_ad_genes(adata_subset, np.random.default_rng(seed=42 + iteration))
        
        for sample_idx, sample in enumerate(all_selected):
            time = cell_to_time.get(sample, 'Unknown')
            arm = cell_to_arm.get(sample, 'Unknown')
            
            # get expression values for this cell
            idx = sample_idx
            
            if hasattr(permuted_adata.X, 'toarray'):
                expr_values = permuted_adata.X[idx, :].toarray().flatten()
            else:
                expr_values = permuted_adata.X[idx, :].flatten()
            
            permuted_gene_scores = pd.Series(
                expr_values,
                index=permuted_adata.var_names
            )
            
            # sort by descending expression values 
            permuted_gene_scores = permuted_gene_scores.sort_values(ascending=False)
            
            # calculate ssGSEA scores
            try:
                jnk_score = single_sample_gsea(permuted_gene_scores, jnk_genes, statistic=stat)
                if jnk_score is None or np.isnan(jnk_score) or np.isinf(jnk_score):
                    jnk_score = np.nan
            except Exception as e:
                jnk_score = np.nan
            
            try:
                erk_score = single_sample_gsea(permuted_gene_scores, erk_genes, statistic=stat)
                if erk_score is None or np.isnan(erk_score) or np.isinf(erk_score):
                    erk_score = np.nan
            except Exception as e:
                erk_score = np.nan
            
            results['Sample'].append(sample)
            results['Time'].append(time)
            results['Arm'].append(arm)
            results['Iteration'].append(iteration)
            results['JNK_Score'].append(jnk_score)
            results['ERK_Score'].append(erk_score)
    
    results_df = pd.DataFrame(results)
    
    # calculate coefficient of variation
    print("\nCalculating coefficient of variation...")
    cv_data = {'Sample': [], 'Time': [], 'Arm': [], 'Pathway': [], 'CV': [], 'Mean': [], 'Std': []}
    
    for sample in all_selected:
        time = cell_to_time.get(sample, 'Unknown')
        arm = cell_to_arm.get(sample, 'Unknown')
        cell_results = results_df[results_df['Sample'] == sample]

        jnk_scores = cell_results['JNK_Score'].dropna()
        if len(jnk_scores) > 0:
            jnk_mean = jnk_scores.mean()
            jnk_std = jnk_scores.std()
            jnk_cv = np.var(jnk_scores)
            
            cv_data['Sample'].append(sample)
            cv_data['Time'].append(time)
            cv_data['Arm'].append(arm)
            cv_data['Pathway'].append('JNK')
            cv_data['CV'].append(jnk_cv)
            cv_data['Mean'].append(jnk_mean)
            cv_data['Std'].append(jnk_std)
        
        erk_scores = cell_results['ERK_Score'].dropna()
        if len(erk_scores) > 0:
            erk_mean = erk_scores.mean()
            erk_std = erk_scores.std()
            erk_cv = np.var(erk_scores)
            
            cv_data['Sample'].append(sample)
            cv_data['Time'].append(time)
            cv_data['Arm'].append(arm)
            cv_data['Pathway'].append('ERK')
            cv_data['CV'].append(erk_cv)
            cv_data['Mean'].append(erk_mean)
            cv_data['Std'].append(erk_std)
    
    cv_df = pd.DataFrame(cv_data)
    
    results_df.to_csv(f'{OUTPUT_DIR}/{stat}_all_permutation_results.csv', index=False)
    cv_df.to_csv(f'{OUTPUT_DIR}/{stat}_coefficient_of_variation.csv', index=False)
    print("  Saved CoV data to .csv")
    
    # CoV boxplots - arms side by side
    print("\nCreating CoV boxplots...")
    
    fig, axes = plt.subplots(1, 2, figsize=(18, 6))
    
    for pathway_idx, pathway in enumerate(['JNK', 'ERK']):
        ax = axes[pathway_idx]
        pathway_cv = cv_df[cv_df['Pathway'] == pathway]
        
        data_to_plot = []
        labels = []
        colors = []
        
        # organize by arm then time
        for arm in ['A', 'B', 'C']:
            for timepoint in ['S', 'M', 'E']:
                arm_time_cv = pathway_cv[(pathway_cv['Arm'] == arm) & 
                                        (pathway_cv['Time'] == timepoint)]['CV'].dropna()
                if len(arm_time_cv) > 0:
                    data_to_plot.append(arm_time_cv.values)
                    n_samples = len(arm_time_cv)
                    #labels.append(f'{timepoint}\n(n={n_samples})')
                    colors.append(TIME_COLORS[timepoint])
        
        if data_to_plot:
            bp = ax.boxplot(data_to_plot, labels=labels, patch_artist=True,
                           showfliers=False, widths=0.6)
            
            for patch, color in zip(bp['boxes'], colors):
                patch.set_facecolor(color)
                patch.set_alpha(0.6)
            
            # add scatter points with jitter
            for i, (time_data, color) in enumerate(zip(data_to_plot, colors)):
                x_jitter = np.random.normal(i + 1, 0.04, len(time_data))
                ax.scatter(x_jitter, time_data, alpha=0.4, s=30,
                          color=color, edgecolors='black', linewidth=0.5)
            
            # add vertical lines to separate arms
            ax.axvline(3.5, color='gray', linestyle='--', alpha=0.5)
            ax.axvline(6.5, color='gray', linestyle='--', alpha=0.5)
            
            # add arm labels below x-axis
            y_min = ax.get_ylim()[0]
            y_range = ax.get_ylim()[1] - ax.get_ylim()[0]
            label_y = y_min - 0.15 * y_range
            
            ax.text(2, label_y, f'Arm A\n{ARM_NAMES["A"]}', 
                   ha='center', va='top', fontsize=10, fontweight='bold')
            ax.text(5, label_y, f'Arm B\n{ARM_NAMES["B"]}', 
                   ha='center', va='top', fontsize=10, fontweight='bold')
            ax.text(8, label_y, f'Arm C\n{ARM_NAMES["C"]}', 
                   ha='center', va='top', fontsize=10, fontweight='bold')
        
        ax.set_title(f'{pathway} Pathway\nCoefficient of Variation Across Permutations',
                    fontsize=12, fontweight='bold')
        ax.set_ylabel('Coefficient of Variation', fontsize=11)
        ax.set_xlabel('Treatment Time', fontsize=11)
        ax.grid(True, alpha=0.3, axis='y')
        ax.tick_params(axis='x', rotation=0)
    
    plt.tight_layout()
    plt.savefig(f'{OUTPUT_DIR}/cv_boxplots_{stat}.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved to {OUTPUT_DIR}/cv_boxplots.png")
    
    # overall ssgsea boxplots - with averaged points per cell
    print("\nCreating Overall ssGSEA score boxplots...")
    
    # calculate mean scores per cell across permutations
    print("  Calculating mean scores per cell across permutations...")
    cell_means = {'Sample': [], 'Time': [], 'Arm': [], 'JNK_Mean': [], 'ERK_Mean': []}
    
    for sample in all_selected:
        time = cell_to_time.get(sample, 'Unknown')
        arm = cell_to_arm.get(sample, 'Unknown')
        cell_results = results_df[results_df['Sample'] == sample]
        
        jnk_mean = cell_results['JNK_Score'].mean()
        erk_mean = cell_results['ERK_Score'].mean()
        
        cell_means['Sample'].append(sample)
        cell_means['Time'].append(time)
        cell_means['Arm'].append(arm)
        cell_means['JNK_Mean'].append(jnk_mean)
        cell_means['ERK_Mean'].append(erk_mean)
    
    cell_means_df = pd.DataFrame(cell_means)
    cell_means_df.to_csv(f'{OUTPUT_DIR}/{stat}_cell_mean_scores.csv', index=False)
    
    fig, axes = plt.subplots(1, 2, figsize=(18, 6))
    
    for pathway_idx, (pathway, score_col) in enumerate([('JNK_MAPK', 'JNK_Mean'), 
                                                         ('ERK', 'ERK_Mean')]):
        ax = axes[pathway_idx]
        
        data_to_plot = []
        labels = []
        colors = []
        
        # organize by arm then time
        for arm in ['A', 'B', 'C']:
            for timepoint in ['S', 'M', 'E']:
                arm_time_means = cell_means_df[(cell_means_df['Arm'] == arm) & 
                                               (cell_means_df['Time'] == timepoint)][score_col].dropna()
                
                if len(arm_time_means) > 0:
                    data_to_plot.append(arm_time_means.values)
                    n_samples = len(arm_time_means)
                    #labels.append(f'{timepoint}\n(n={n_samples})')
                    colors.append(TIME_COLORS[timepoint])
        
        if data_to_plot:
            bp = ax.boxplot(data_to_plot, labels=labels, patch_artist=True,
                           showfliers=False, widths=0.6)
            
            for patch, color in zip(bp['boxes'], colors):
                patch.set_facecolor(color)
                patch.set_alpha(0.6)
            
            # add scatter points with jitter - one point per cell
            for i, (time_data, color) in enumerate(zip(data_to_plot, colors)):
                x_jitter = np.random.normal(i + 1, 0.04, len(time_data))
                ax.scatter(x_jitter, time_data, alpha=0.5, s=30,
                          color=color, edgecolors='black', linewidth=0.5)
            
            # add vertical lines to separate arms
            ax.axvline(3.5, color='gray', linestyle='--', alpha=0.5)
            ax.axvline(6.5, color='gray', linestyle='--', alpha=0.5)
            
            # add arm labels below x-axis
            y_min = ax.get_ylim()[0]
            y_range = ax.get_ylim()[1] - ax.get_ylim()[0]
            label_y = y_min - 0.15 * y_range
            
            ax.text(2, label_y, f'Arm A\n{ARM_NAMES["A"]}', 
                   ha='center', va='top', fontsize=10, fontweight='bold')
            ax.text(5, label_y, f'Arm B\n{ARM_NAMES["B"]}', 
                   ha='center', va='top', fontsize=10, fontweight='bold')
            ax.text(8, label_y, f'Arm C\n{ARM_NAMES["C"]}', 
                   ha='center', va='top', fontsize=10, fontweight='bold')
        
        ax.set_title(f'{pathway} Pathway\n(Mean across {N_PERMUTATIONS} permutations per cell)',
                    fontsize=12, fontweight='bold')
        ax.set_ylabel('Mean ssGSEA Score', fontsize=11)
        ax.set_xlabel('Treatment Time', fontsize=11)
        ax.grid(True, alpha=0.3, axis='y')
        ax.tick_params(axis='x', rotation=0)
    
    plt.tight_layout()
    plt.savefig(f'{OUTPUT_DIR}/overall_boxplots_{stat}.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved to {OUTPUT_DIR}/overall_boxplots.png")
    
    # representative cells - arms side by side
    print("\nCreating Graph of STD of Few Representative Cells...")
    
    # select representative cells based on std closest to mean
    representative_cells = {}
    
    for arm in ['A', 'B', 'C']:
        for timepoint in ['S', 'M', 'E']:
            arm_time_cv = cv_df[(cv_df['Arm'] == arm) & (cv_df['Time'] == timepoint)]
            
            for pathway in ['JNK', 'ERK']:
                pathway_cv = arm_time_cv[arm_time_cv['Pathway'] == pathway]
                
                if len(pathway_cv) > 0:
                    # find cells with std closest to overall mean std
                    mean_std = pathway_cv['Std'].mean()
                    pathway_cv = pathway_cv.copy()
                    pathway_cv['dist_to_mean_std'] = abs(pathway_cv['Std'] - mean_std)
                    
                    # select N representative cells
                    n_select = min(N_REPRESENTATIVE_CELLS, len(pathway_cv))
                    top_cells = pathway_cv.nsmallest(n_select, 'dist_to_mean_std')
                    
                    for _, cell_data in top_cells.iterrows():
                        key = (arm, timepoint, pathway)
                        if key not in representative_cells:
                            representative_cells[key] = []
                        representative_cells[key].append(cell_data['Sample'])
    
    fig, axes = plt.subplots(2, 1, figsize=(20, 10))
    
    for pathway_idx, (pathway, score_col) in enumerate([('JNK_MAPK', 'JNK_Score'),
                                                         ('ERK', 'ERK_Score')]):
        ax = axes[pathway_idx]
        
        plot_data = []
        plot_labels = []
        plot_colors = []
        arm_boundaries = []  # track where each arm section ends
        current_pos = 0
        
        # organize by arm then time
        for arm in ['A', 'B', 'C']:
            arm_start = current_pos
            for timepoint in ['S', 'M', 'E']:
                key = (arm, timepoint, pathway.split('_')[0])  # remove _MAPK suffix
                if key in representative_cells:
                    for idx, sample in enumerate(representative_cells[key]):
                        sample_scores = results_df[results_df['Sample'] == sample][score_col].dropna()
                        
                        if len(sample_scores) > 0:
                            plot_data.append(sample_scores.values)
                            # simplified label - just time and cell number
                            plot_labels.append(f'{timepoint}-{idx+1}')
                            plot_colors.append(TIME_COLORS[timepoint])
                            current_pos += 1
            arm_boundaries.append((arm, arm_start, current_pos))
        
        if plot_data:
            # calculate overall mean std
            all_stds = [np.std(scores) for scores in plot_data]
            mean_std = np.mean(all_stds)
            
            bp = ax.boxplot(plot_data, labels=plot_labels, patch_artist=True,
                           showfliers=True, widths=0.6)
            
            for patch, color in zip(bp['boxes'], plot_colors):
                patch.set_facecolor(color)
                patch.set_alpha(0.7)
            
            ax.axhline(mean_std, color='orange', linestyle='--', linewidth=2,
                      label=f'Overall mean std: {mean_std:.6f}')
            
            ax.text(0.02, 0.98, f'Overall mean std: {mean_std:.6f}',
                   transform=ax.transAxes, fontsize=10,
                   verticalalignment='top',
                   bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))
            
            # add vertical lines between arms and arm labels
            y_min = ax.get_ylim()[0]
            y_range = ax.get_ylim()[1] - ax.get_ylim()[0]
            label_y = y_min - 0.12 * y_range
            
            for i, (arm, start, end) in enumerate(arm_boundaries):
                if i > 0:  # add separator line
                    ax.axvline(start + 0.5, color='gray', linestyle='--', alpha=0.5)
                
                # add arm label
                if end > start:  # only if there are cells in this arm
                    center = (start + end) / 2 + 0.5
                    ax.text(center, label_y, f'Arm {arm}\n{ARM_NAMES[arm]}', 
                           ha='center', va='top', fontsize=9, fontweight='bold')
        
        ax.set_title(f'{pathway} Pathway - Representative Cells\n'
                    f'({N_REPRESENTATIVE_CELLS} cells per arm-time closest to mean standard deviation)',
                    fontsize=12, fontweight='bold')
        ax.set_ylabel('ssGSEA Scores Of All Permutations', fontsize=11)
        ax.set_xlabel('Representative Cells (Time-Cell#)', fontsize=11)
        ax.tick_params(axis='x', rotation=45)
        ax.grid(True, alpha=0.3, axis='y')
    
    plt.tight_layout()
    plt.savefig(f'{OUTPUT_DIR}/representative_cells_boxplots_{stat}.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved to {OUTPUT_DIR}/representative_cells_boxplots.png")


if __name__ == "__main__":
    main()