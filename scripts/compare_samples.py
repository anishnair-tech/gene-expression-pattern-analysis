
import pandas as pd
import numpy as np

# Read the two samples
control = pd.read_csv(
    "data/raw/GSM8416025_BglaC2_RPKM.txt",
    sep="\t",
    comment="#"
)

treated = pd.read_csv(
    "data/raw/GSM8416028_BglaT2_RPKM.txt",
    sep="\t",
    comment="#"
)

# Remove the unwanted extra column
control = control.loc[:, ~control.columns.str.startswith("Unnamed")]
treated = treated.loc[:, ~treated.columns.str.startswith("Unnamed")]

# Keep only the gene ID and expression measurement
control = control[["locus_id", "RPKM"]]
treated = treated[["locus_id", "RPKM"]]

# Match the same genes between the two samples
comparison = pd.merge(
    control,
    treated,
    on="locus_id",
    suffixes=("_control", "_treated"),
    validate="one_to_one"
)

# Calculate expression difference
comparison["RPKM_difference"] = (
    comparison["RPKM_treated"] - comparison["RPKM_control"]
)

# Calculate log2 fold change using a pseudocount of 1
comparison["log2_fold_change"] = np.log2(
    (comparison["RPKM_treated"] + 1) /
    (comparison["RPKM_control"] + 1)
)

# Display results
print("Number of matched genes:", len(comparison))

print("\nTop 10 genes with increased expression:")
print(
    comparison.nlargest(10, "log2_fold_change")[
        ["locus_id", "RPKM_control", "RPKM_treated",
         "log2_fold_change"]
    ].to_string(index=False)
)

print("\nTop 10 genes with decreased expression:")
print(
    comparison.nsmallest(10, "log2_fold_change")[
        ["locus_id", "RPKM_control", "RPKM_treated",
         "log2_fold_change"]
    ].to_string(index=False)
)

# Save the comparison
comparison.to_csv(
    "data/processed/BglaC2_vs_BglaT2_comparison.csv",
    index=False
)

print("\nComparison saved successfully.")
