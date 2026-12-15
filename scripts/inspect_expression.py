import pandas as pd

file_path = "data/raw/GSM8416028_BglaT2_RPKM.txt"

data = pd.read_csv(
    file_path,
    sep="\t",
    comment="#"
)

print("Dataset dimensions:", data.shape)

print("\nColumn names:")
print(data.columns.tolist())

print("\nFirst five gene records:")
print(data.head())

print("\nMissing values:")
print(data.isnull().sum())

print("\nExpression summary:")
print(data["RPKM"].describe())
print("\nExtra column check:")
print(data["Unnamed: 8"].unique())

print("\nDuplicate gene IDs:")
print(data["locus_id"].duplicated().sum())

print("\nGenes with zero expression:")
print((data["RPKM"] == 0).sum())
print("\nTop 10 genes by RPKM:")

top_genes = data.nlargest(10, "RPKM")

print(
    top_genes[["locus_id", "reads", "RPKM"]].to_string(index=False)
)