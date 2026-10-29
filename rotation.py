
import numpy as np
import matplotlib.pyplot as plt
# =============================================================================
# 1. LATTICE PARAMETERS (angstrom, degrees)
# =============================================================================

#    |--------------------------------------------------------|
#    | Material A: anatase TiO2, tetragonal in-plane lattice  |
#    |--------------------------------------------------------|
a_A = 3.784
b_A = 3.784
gamma_A = np.deg2rad(90.0)


#    |--------------------------------------------------------|
#    |  Material B: Ti3C2 MXene, hexagonal in-plane lattice  |
#    |--------------------------------------------------------|
a_B = 3.057
b_B = 3.057
gamma_B = np.deg2rad(120.0)

# From materialsproject.org
# TiO2: mp-390 ; https://next-gen.materialsproject.org/materials/mp-390
# MXene-Ti3C2: mp-1094034 ; https://next-gen.materialsproject.org/materials/mp-1094034

def lattice_matrix(a, b, gamma):
    """Construct a 2D lattice matrix with lattice vectors as columns."""
    return np.array([
        [a, b * np.cos(gamma)],
        [0.0, b * np.sin(gamma)]
    ])

A = lattice_matrix(a_A, b_A, gamma_A)
B = lattice_matrix(a_B, b_B, gamma_B)
# =============================================================================
# 2. ROTATION AND MISMATCH METRIC
# =============================================================================
def rotation_matrix(theta):
    """Counterclockwise rotation by theta radians."""
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s], [s, c]])
def mismatch_percent(theta):
    """
    Relative Frobenius mismatch, normalized by the reference lattice A.
    This is a basis-dependent geometric measure, not a strain measure.
    """
    difference = A - rotation_matrix(theta) @ B
    return 100.0 * np.linalg.norm(difference, ord="fro") / np.linalg.norm(
        A, ord="fro"
    )
# =============================================================================
# 3. ANALYTICAL OPTIMUM FOR THE SQUARED FROBENIUS MISMATCH
# =============================================================================
# The objective is ||A - R(theta) B||_F^2. (Frobenius)
# Maximizing the alignment term gives theta_opt = atan2(q, p).

p = sum(np.dot(A[:, i], B[:, i]) for i in range(2))

q = sum(
    B[0, i] * A[1, i] - B[1, i] * A[0, i]
    for i in range(2)
)

theta_opt = np.arctan2(q, p)
theta_worst = np.arctan2(-q, -p) # worst: the other minimun,

theta_opt_deg = np.rad2deg(theta_opt)
theta_worst_deg = np.rad2deg(theta_worst)

mismatch_min = mismatch_percent(theta_opt)
mismatch_max = mismatch_percent(theta_worst)

# =============================================================================
# 4. NUMERICAL ANGULAR SCAN
# =============================================================================
angles_deg = np.linspace(-360.0, 360.0, 1441)
angles_rad = np.deg2rad(angles_deg)

mismatch_values = np.array([
    mismatch_percent(theta) for theta in angles_rad
])
# Numerical minimum and maximum within the sampled interval
i_min = np.argmin(mismatch_values)
i_max = np.argmax(mismatch_values)

theta_scan_min = angles_deg[i_min]
theta_scan_max = angles_deg[i_max]

# Consistency check: analytical and numerical minima should agree
if not np.isclose(mismatch_min, mismatch_values[i_min], atol=1e-3):
    print("Warning: refine the angular grid or check the objective function.")

# =============================================================================
# 5. CONSOLE RESUME
# =============================================================================
print("=" * 60)
print("2D LATTICE ROTATION: GEOMETRIC MISMATCH")
print("=" * 60)
print(f"Analytical optimal angle : {theta_opt_deg:9.3f} deg")
print(f"Minimum mismatch         : {mismatch_min:9.3f} %")
print(f"Opposite angle           : {theta_worst_deg:9.3f} deg")
print(f"Maximum mismatch         : {mismatch_max:9.3f} %")
print("-" * 60)
print(f"Grid minimum angle       : {theta_scan_min:9.3f} deg")
print(f"Grid maximum angle       : {theta_scan_max:9.3f} deg")
print("=" * 60)
# =============================================================================
# 6. FIGURE
# =============================================================================
fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=300)

ax.plot(
    angles_deg,
    mismatch_values,
    color="tab:blue",
    linewidth=1.8,
    label=r"$\delta_F(\theta)$"
)

for shift in (-360, 0, 360):
    angle = theta_opt_deg + shift
    if -360 <= angle <= 360:
        ax.axvline(
            angle, color="tab:red", linestyle="--",
            linewidth=0.9, alpha=0.65
        )

ax.scatter(
    [theta_opt_deg],
    [mismatch_min],
    color="tab:red",
    s=28,
    zorder=3,
    label=r"Optimal orientation"
)

ax.set(
    xlabel=r"Rotation angle $\theta$ (degrees)",
    ylabel=r"Relative Frobenius mismatch, $\delta_F$ (%)",
    xlim=(-360, 360)
)

ax.set_xticks(np.arange(-360, 361, 90))
ax.grid(True, linestyle=":", linewidth=0.7, alpha=0.6)
ax.legend(frameon=False)
fig.tight_layout()

plt.show()
