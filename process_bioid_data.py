import pandas as pd
import numpy as np
from scipy import stats

# Read the Excel file
df = pd.read_excel('Qiyao_CDH2_CDH5_Combined_Protein_SPCIntensity.xlsx')

print(f"Original data shape: {df.shape}")
print(f"Last row (BIRA_MINI): {df.iloc[-1]['Gene']}")

# Define count columns
c2_count_cols = ['c2_1 Spectral Count', 'c2_2 Spectral Count', 'c2_3 Spectral Count']
c5_count_cols = ['c5_1 Spectral Count', 'c5_2 Spectral Count', 'c5_3 Spectral Count']

# Define intensity columns
c2_intensity_cols = ['c2_1 Intensity', 'c2_2 Intensity', 'c2_3 Intensity']
c5_intensity_cols = ['c5_1 Intensity', 'c5_2 Intensity', 'c5_3 Intensity']
all_intensity_cols = c2_intensity_cols + c5_intensity_cols

# Get BIRA_MINI values (last row) for normalization
bira_mini_row = df.iloc[-1]
bira_mini_intensities = {col: bira_mini_row[col] for col in all_intensity_cols}
print("\nBIRA_MINI intensity values for normalization:")
for col, val in bira_mini_intensities.items():
    print(f"  {col}: {val}")

# Separate data (exclude last row which is BIRA_MINI)
data_df = df.iloc[:-1].copy()
print(f"\nData rows (excluding BIRA_MINI): {len(data_df)}")

# Filter: Keep genes where C2 has >=2 non-zero counts OR C5 has >=2 non-zero counts
def count_nonzero(row, cols):
    return sum(row[col] > 0 for col in cols)

c2_nonzero = data_df.apply(lambda row: count_nonzero(row, c2_count_cols), axis=1)
c5_nonzero = data_df.apply(lambda row: count_nonzero(row, c5_count_cols), axis=1)

# Keep if either group has at least 2 non-zero replicates
filter_mask = (c2_nonzero >= 2) | (c5_nonzero >= 2)
filtered_df = data_df[filter_mask].copy()
print(f"After filtering (>=2 non-zero in either group): {len(filtered_df)} genes")

# Normalize intensities by BIRA_MINI values
for col in all_intensity_cols:
    norm_col_name = col.replace(' Intensity', ' Norm_Intensity')
    if bira_mini_intensities[col] > 0:
        filtered_df[norm_col_name] = filtered_df[col] / bira_mini_intensities[col]
    else:
        # If BIRA_MINI value is 0, set normalized value to NaN
        filtered_df[norm_col_name] = np.nan

# Define normalized intensity columns
c2_norm_cols = ['c2_1 Norm_Intensity', 'c2_2 Norm_Intensity', 'c2_3 Norm_Intensity']
c5_norm_cols = ['c5_1 Norm_Intensity', 'c5_2 Norm_Intensity', 'c5_3 Norm_Intensity']

# Calculate mean normalized intensity for each group
filtered_df['C2_Mean_Norm_Intensity'] = filtered_df[c2_norm_cols].mean(axis=1)
filtered_df['C5_Mean_Norm_Intensity'] = filtered_df[c5_norm_cols].mean(axis=1)

# Calculate fold change (C5/C2)
# Add small value to avoid division by zero
epsilon = 1e-10
filtered_df['Fold_Change_C5_vs_C2'] = (filtered_df['C5_Mean_Norm_Intensity'] + epsilon) / (filtered_df['C2_Mean_Norm_Intensity'] + epsilon)

# Calculate log2 fold change
filtered_df['Log2_Fold_Change'] = np.log2(filtered_df['Fold_Change_C5_vs_C2'])

# Calculate p-value using t-test
def calc_ttest_pvalue(row):
    c2_vals = [row[col] for col in c2_norm_cols]
    c5_vals = [row[col] for col in c5_norm_cols]
    
    # Filter out NaN values
    c2_vals = [v for v in c2_vals if pd.notna(v)]
    c5_vals = [v for v in c5_vals if pd.notna(v)]
    
    # Need at least 2 values in each group for t-test
    if len(c2_vals) >= 2 and len(c5_vals) >= 2:
        try:
            _, pvalue = stats.ttest_ind(c2_vals, c5_vals, equal_var=False)
            return pvalue
        except:
            return np.nan
    else:
        return np.nan

filtered_df['P_Value'] = filtered_df.apply(calc_ttest_pvalue, axis=1)

# Select columns for output
output_cols = ['Protein', 'Protein ID', 'Entry Name', 'Gene', 'Description'] + \
              c2_count_cols + c5_count_cols + \
              c2_intensity_cols + c5_intensity_cols + \
              c2_norm_cols + c5_norm_cols + \
              ['C2_Mean_Norm_Intensity', 'C5_Mean_Norm_Intensity', 
               'Fold_Change_C5_vs_C2', 'Log2_Fold_Change', 'P_Value']

# Create output dataframe
output_df = filtered_df[output_cols].copy()

# Sort by p-value
output_df = output_df.sort_values('P_Value')

# Save to Excel
output_file = 'BioID_Normalized_FoldChange_Analysis.xlsx'
output_df.to_excel(output_file, index=False)
print(f"\nResults saved to: {output_file}")

# Print summary statistics
print(f"\n=== Summary ===")
print(f"Total genes analyzed: {len(output_df)}")
print(f"Significant genes (p < 0.05): {(output_df['P_Value'] < 0.05).sum()}")
print(f"Upregulated in C5 (FC > 1.5, p < 0.05): {((output_df['Fold_Change_C5_vs_C2'] > 1.5) & (output_df['P_Value'] < 0.05)).sum()}")
print(f"Downregulated in C5 (FC < 0.67, p < 0.05): {((output_df['Fold_Change_C5_vs_C2'] < 0.67) & (output_df['P_Value'] < 0.05)).sum()}")
