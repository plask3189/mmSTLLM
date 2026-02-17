from pathlib import Path
import pandas as pd
base_dir = Path("/Users/kateplas/Library/Mobile Documents/com~apple~CloudDocs/Documents/Zhan_Lab/LLMiniST_Image")


results_dir = Path(base_dir, "run_results")
files = list(results_dir.rglob("cluster*results.csv"))


print(f"Found {len(files)} files")

# Read and concatenate
df_list = [pd.read_csv(f) for f in files]

combined_df = pd.concat(df_list, ignore_index=True)

# Save combined file
output_path = base_dir / "analysis/all_clusters_combined_results.csv"
combined_df.to_csv(output_path, index=False)

print(f"Saved combined file to: {output_path}")



# --- Filter rows where Rank == 1 ---
filtered_df = combined_df[combined_df["Rank"] == 1].copy()

print(f"Rows before filtering: {len(combined_df)}")
print(f"Rows with Rank == 1: {len(filtered_df)}")

# Save filtered file
output_path = base_dir / "analysis/all_clusters_rank1_results.csv"
filtered_df.to_csv(output_path, index=False)

print(f"Saved filtered file to: {output_path}")
