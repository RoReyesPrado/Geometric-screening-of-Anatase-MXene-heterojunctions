import numpy as np
import matplotlib.pyplot as plt
from fractions import Fraction

# ---------------- Parameters (angstrom, radians) ----------------
a_A, b_A, gamma_A = 3.784, 3.784, np.deg2rad(90.0)     # TiO2 anatase 
a_B, b_B, gamma_B = 3.057, 3.057, np.deg2rad(120.0)    # Ti3C2 MXene
n_max = 10                               # n, m = 1...n
theta_range = (-45, 45)                  # angle (deg)
theta_step = 0.1                         # angle step (deg)
ratio_range = None                       # displayed n/m window; None = auto
save_as = "Rotation_Expansion_3D.png"

# ---------------- Model ----------------
def lattice(a, b, gamma):
    M = np.array([[a, b * np.cos(gamma)], [0.0, b * np.sin(gamma)]])
    M[np.abs(M) < 1e-12] = 0.0
    return M

def mismatch(theta, rho, A, B):
    theta, rho = np.broadcast_arrays(np.asarray(theta, float), np.asarray(rho, float))
    c, s = np.cos(theta), np.sin(theta)
    R = np.array([[c, -s], [s, c]])
    RB = np.einsum("ij...,jk->ik...", R, B)
    D = A.reshape((2, 2) + (1,) * theta.ndim) - RB / rho
    return 100 * np.sqrt(np.sum(D**2, axis=(0, 1))) / np.linalg.norm(A)

def analytic_optimum(A, B):
    J = np.array([[0.0, -1.0], [1.0, 0.0]])
    p, r = np.trace(A.T @ B), np.trace(A.T @ J @ B)
    t = float(np.hypot(p, r))
    nA2, nB2 = float(np.sum(A**2)), float(np.sum(B**2))
    floor = 100 * np.sqrt(max(0.0, 1 - t**2 / (nA2 * nB2)))
    return float(np.arctan2(r, p)), nB2 / t, floor, (t, nA2, nB2)

def min_mismatch(rho, inv):
    t, nA2, nB2 = inv
    rho = np.asarray(rho, float)
    return 100 * np.sqrt(np.maximum(nA2 + nB2 / rho**2 - 2 * t / rho, 0) / nA2)

A = lattice(a_A, b_A, gamma_A)
B = lattice(a_B, b_B, gamma_B)
print("Matrix A (TiO2):\n", A, "\nMatrix B (Ti3C2):\n", B)

theta_star, rho_star, floor, inv = analytic_optimum(A, B)
th_star = np.degrees(theta_star)

# Brute-force angular scan must reproduce the closed form
fine = np.linspace(-np.pi, np.pi, 72001)
for rho in (0.7, 0.9, rho_star, 1.1, 1.5):
    brute = mismatch(fine, rho, A, B)
    assert abs(brute.min() - float(min_mismatch(rho, inv))) < 1e-4, "scan != closed form"

# ---------------- Integer scan (distinct n/m, no repetitions) ----------------
fr = sorted({Fraction(n, m) for n in range(1, n_max + 1) for m in range(1, n_max + 1)})
rho_all = np.array([float(f) for f in fr])
angles = np.arange(-180, 180 + theta_step / 2, theta_step)
E_scan = mismatch(np.radians(angles)[None, :], rho_all[:, None], A, B)
e_star = min_mismatch(rho_all, inv)
assert np.all(E_scan.min(axis=1) - e_star < 1e-3), "reduce theta_step"
theta_scan = angles[E_scan.argmin(axis=1)]

rows = sorted(
    [dict(n=f.numerator, m=f.denominator, ratio=float(f), err=float(e), theta=float(t))
     for f, e, t in zip(fr, e_star, theta_scan)],
    key=lambda r: (r["err"], r["n"] + r["m"]))
best = rows[0]

print(f"\nContinuous optimum: theta* = {th_star:.3f} deg, (n/m)* = {rho_star:.4f}, "
      f"floor = {floor:.3f} %")
print("Floor = shape (gamma) mismatch: isotropic n x n / m x m supercells cannot remove it.")
print(f"Distinct ratios: {len(rows)} | angles scanned: {len(angles)} (step {theta_step} deg)\n")
print(f"{'n(TiO2)':>8}{'m(MXene)':>10}{'n/m':>9}{'mismatch %':>12}{'excess %':>11}{'theta':>9}")
for r in rows[:8]:
    print(f"{r['n']:>8}{r['m']:>10}{r['ratio']:>9.4f}{r['err']:>12.4f}"
          f"{r['err'] - floor:>11.4f}{r['theta']:>9.2f}")

n, m = best["n"], best["m"]
c, s = np.cos(theta_star), np.sin(theta_star)
A_sc, B_sc = n * A, m * np.array([[c, -s], [s, c]]) @ B
assert np.isclose(100 * np.linalg.norm(A_sc - B_sc) / np.linalg.norm(A_sc), best["err"])
print(f"\nBest pair n={n}, m={m}, theta*={th_star:.2f} deg (columns = vectors, angstrom)")
for j, name in enumerate(("a1", "a2")):
    d = np.linalg.norm(A_sc[:, j] - B_sc[:, j])
    print(f"{name}: TiO2 {A_sc[:, j].round(3)} | MXene rotated {B_sc[:, j].round(3)} "
          f"| |diff| = {d:.3f} A ({100 * d / np.linalg.norm(A_sc[:, j]):.1f} % of |{name}|)")

# ---------------- Figure ----------------
lo, hi = theta_range
r_lo, r_hi = ratio_range or (rho_star / 1.4, rho_star * 1.4)

theta = np.arange(lo, hi + theta_step / 2, theta_step)

T, Rr = np.meshgrid(theta, np.linspace(r_lo, r_hi, 250))
E = mismatch(np.radians(T), Rr, A, B)

fig = plt.figure(figsize=(15, 6.5))

# 3D surface
ax1 = fig.add_subplot(121, projection="3d")

surf = ax1.plot_surface(
    T, Rr, E,
    cmap="RdYlBu_r",
    edgecolor="none"
)

ax1.set(
    xlim=(lo, hi),
    ylim=(r_lo, r_hi),
    zlim=(0, E.max()),
    xlabel=r"Rotation angle $\theta$ (°)",
    ylabel=r"Expansion ratio $n/m$",
    zlabel="Matrix mismatch (%)",
    title="(a) Rotation + symmetric expansion"
)

ax1.view_init(elev=30, azim=-55)

# 2D heatmap
ax2 = fig.add_subplot(122)

heat = ax2.contourf(
    T, Rr, E,
    levels=35,
    cmap="RdYlBu_r"
)

ax2.set(
    xlim=(lo, hi),
    ylim=(r_lo, r_hi),
    xlabel=r"Rotation angle $\theta$ (°)",
    ylabel=r"Expansion ratio $n/m$",
    title="(b) Top view"
)

# Shared colorbar
fig.subplots_adjust(
    left=0.06,
    right=0.86,
    bottom=0.13,
    top=0.88,
    wspace=0.35
)

cbar_ax = fig.add_axes([0.89, 0.20, 0.018, 0.60])

fig.colorbar(
    surf,
    cax=cbar_ax,
    label="Matrix mismatch (%)"
)

plt.savefig(save_as, dpi=600, bbox_inches="tight")
plt.show()
