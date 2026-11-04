#ESTO ES UNA EXPANCION SIMETRICA, ES DECIR, SE EXPANDE PARA AMBOS LADOS EJES DE IGUAL FORMA

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# 1. Define primitive lattice parameters (in Ångströms)

# Material A: anatase TiO2 (tetragonal)
a_A = 3.784
b_A = 3.784
gamma_A = np.deg2rad(90.0)

# Material B: Ti3C2 MXene (hexagonal)
a_B = 3.057
b_B = 3.057
gamma_B = np.deg2rad(120.0)

# Construct 2D lattice matrices (lattice vectors as columns)
A = np.array([
    [a_A, b_A * np.cos(gamma_A)],
    [0.0, b_A * np.sin(gamma_A)]
])

B = np.array([
    [a_B, b_B * np.cos(gamma_B)],
    [0.0, b_B * np.sin(gamma_B)]
])

# 2. Define the range of integers n and m (from 1 to 10)
n_values = np.arange(1, 11)
m_values = np.arange(1, 11)

results = []

# 3. Evaluate all combinations of n and m
for n in n_values:
    for m in m_values:

        # Construct supercell matrices
        A_super = n * A
        B_super = m * B

        # Calculate matrix mismatch using the Frobenius norm
        error_pct = (
            np.linalg.norm(A_super - B_super, ord="fro")
            / np.linalg.norm(A_super, ord="fro")
        ) * 100

        results.append({
            "n (TiO2)": n,
            "m (MXene)": m,
            "Supercell A": f"{n}x{n}",
            "Supercell B": f"{m}x{m}",
            "Error (%)": round(error_pct, 4)
        })

# Convert to Pandas DataFrame
df = pd.DataFrame(results)

# 4. Sort table by lowest error to find the best commensurate ratios
df_sorted = df.sort_values(by="Error (%)").reset_index(drop=True)

print("=== TOP 10 BEST SUPERCELL COMBINATIONS (LOWEST MATRIX MISMATCH) ===")
print(df_sorted.head(10).to_string(index=False))

# 5. Generate Heatmap
plt.figure(figsize=(8, 6))
pivot_table = df.pivot(
    index="n (TiO2)",
    columns="m (MXene)",
    values="Error (%)"
)

sns.heatmap(
    pivot_table,
    annot=True,
    fmt=".2f",
    cmap="RdYlBu_r",
    linewidths=0.4,
    linecolor="white",
    cbar_kws={"label": "Mismatch Error (%)"}
)

plt.xlabel("MXene Supercell Multiplier (m)", fontsize=11)
plt.ylabel("TiO2 Supercell Multiplier (n)", fontsize=11)
plt.tight_layout()

plt.show()
