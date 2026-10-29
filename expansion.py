import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# 1. Define primitive lattice parameters (in Ångströms)
a_A = 3.78  # TiO2 primitive parameter
a_B = 3.05  # Ti3C2 MXene primitive parameter

# 2. Define the range of integers n and m (from 1 to 10)
n_values = np.arange(1, 11)
m_values = np.arange(1, 11)

results = []

# 3. Evaluate all combinations of n and m
for n in n_values:
    for m in m_values:
        dim_A = n * a_A
        dim_B = m * a_B
        
        # Calculate percentage mismatch error
        error_pct = abs(dim_A - dim_B) / dim_B * 100
        
        results.append({
            "n (TiO2)": n,
            "m (MXene)": m,
            "Supercell A": f"{n}x{n}",
            "Supercell B": f"{m}x{m}",
            "Dim A (Å)": round(dim_A, 4),
            "Dim B (Å)": round(dim_B, 4),
            "Error (%)": round(error_pct, 4)
        })

# Convert to Pandas DataFrame
df = pd.DataFrame(results)

# 4. Sort table by lowest error to find the best commensurate ratios
df_sorted = df.sort_values(by="Error (%)").reset_index(drop=True)

print("=== TOP 10 BEST SUPERCELL COMBINATIONS (LOWEST MISMATCH) ===")
print(df_sorted.head(10).to_string(index=False))

# 5. Generate Heatmap (Blue = Lowest Error, Red = Highest Error, No Title)
plt.figure(figsize=(8, 6))

pivot_table = df.pivot(
    index="n (TiO2)",
    columns="m (MXene)",
    values="Error (%)"
)

sns.heatmap(
    pivot_table,
    annot=True,
    fmt=".1f",
    cmap="RdYlBu_r",
    linewidths=0.4,
    linecolor="white",
    cbar_kws={"label": "Mismatch Error (%)"}
)

plt.xlabel("MXene Supercell Multiplier (m)", fontsize=11)
plt.ylabel("TiO2 Supercell Multiplier (n)", fontsize=11)
plt.tight_layout()
plt.show()
