import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
file_path = "TABLE.csv"
df = pd.read_csv(file_path, sep="|")


print (df)

# Clean column names just in case there are trailing/leading spaces from the pipe format
df.columns = df.columns.str.strip()

# 2. Check if DIST column exists and plot
if "DIST" in df.columns:
    plt.figure(figsize=(10, 6))
    df['DIST'] = pd.to_numeric(df['DIST'].astype(str).str.strip(), errors='coerce')

    df['DIST'] = (df['DIST'] / 110).round(2)

    # Create the distribution plot (Histogram + KDE curve)
    sns.histplot(data=df, x="DIST", kde=True, color="teal", bins=30)

    # Style the plot
    plt.title("Distribution of the First Pick over Distance", fontsize=14, fontweight="bold")
    plt.xlabel("Distance (degree)", fontsize=12)
    plt.ylabel("Count", fontsize=12)
    plt.grid(axis="y", linestyle="--", alpha=0.7)
    
    print("--- General Summary Statistics ---")
    print(df["DIST"].describe())
    print("\n--- Specific Earthquake Metrics ---")
    print(f"Min. DIST& {df['DIST'].min():.2f}\\\ \hline")
    print(f"Max. DIST& {df['DIST'].max():.2f}\\\ \hline")
    print(f"Avg. DIST& {df['DIST'].mean():.2f}\\\ \hline")

    # Show the plot
    plt.tight_layout()
#    plt.show()
    plt.savefig('histogramas_dist.png', dpi=150, bbox_inches='tight')
    print(" ^|^e Histogramas guardados como 'histogramas_parametros.png'")
else:
    print("Error: 'DIST' column not found. Available columns are:", df.columns.tolist())

