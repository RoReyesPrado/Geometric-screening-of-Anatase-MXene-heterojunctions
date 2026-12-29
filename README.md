# Tetragonal–hexagonal lattice matching

These scripts screen ordered in-plane lattice vectors for anatase TiO₂ and bare Ti₃C₂.
They print selected candidates and display figures. They write no result files.

## Running the scans

Use Python 3.10 or later. Keep the scripts and lattice_metrics.py in the same directory.

```sh
python -m pip install -r requirements.txt
python rotation.py
python expansion_sy.py
python rot_exp-sy.py
python -m unittest -v
```

Use `--no-plot` for terminal output alone. Use `--limit 10` to set the inclusive
upper bound for both integer multipliers in the expansion and joint searches.
The primitive rotation scan uses 0.1° increments and the joint scan uses 0.5°
increments over [−180°, 180°]. The reported analytical optimum is checked
against the sampled minimum. The continuous contour covers 0.5 ≤ r ≤ 1.6,
where r = m a₂ / (n a₁). Only integer candidates enter the rankings.

## Conventions and method

Columns are lattice vectors in Å. The fixed square cell A has a₁ = 3.784 Å.
The two vectors of B have a₂ = 3.057 Å and enclose 120°. By default they
point at −60° and +60°, matching the coordinate convention of the manuscript.
Use `--basis canonical` for 0° and 120°. Positive rotation is counterclockwise.
The same optimum is +45° and −15°, respectively. The two zero-rotation
searches therefore evaluate different ordered vector pairs.

For X = nA and Y = mR(θ)B, the manuscript defines relative Frobenius mismatch as

$$\delta_F = 100\,\frac{\lVert X-Y\rVert_F}{\lVert X\rVert_F}.$$

The numerator is the residual for a proper least-squares rotation
[Kabsch, 1976](https://doi.org/10.1107/S0567739476001873).
The reference normalization and vector correspondence are choices of this study.
This basis-dependent score can exceed 100%. With J a positive quarter turn,
p = ⟨A,B⟩ and q = ⟨A,JB⟩ in the Frobenius inner product, the angle maximizing
overlap is atan2(q,p). The continuous optimum of n/m is ‖B‖² / hypot(p,q)
using the Frobenius norm. Its mismatch of 25.881905% is a lower bound.

The deformation acts on Ti₃C₂ alone. The code solves FY = X and evaluates

$$E = \tfrac12(F^{\mathsf T}F-I).$$

See [Clayton, 2025, Eq. (2)](https://doi.org/10.1107/S2053273324011021)
for the Green–Lagrange tensor in crystal elasticity. E1 and E2 are its ordered
eigenvalues multiplied by 100. The strain objective is max(|E1|, |E2|).
For fixed n,m the deformation gradient is F(0)Rᵀ. Its singular values and
principal strains are independent of angle. The joint scan reports the angle
minimizing mismatch for each pair. Heat maps flag strains above 100% without
clipping numerical results. Counts assume 12n² + 5m² atoms.

## Reference results

| Selection | n | m | Angle (°) | Mismatch (%) | E1 (%) | E2 (%) | Atoms |
|---|---:|---:|---:|---:|---:|---:|---:|
| Rotation | 1 | 1 | 45 | 30.3261 | +1.0729 | +103.2186 | 17 |
| Expansion, mismatch | 7 | 6 | 0 | 73.0468 | +19.5158 | +158.5475 | 768 |
| Expansion, strain | 7 | 10 | 0 | 86.9151 | −24.9743 | +25.0771 | 1088 |
| Joint, mismatch | 5 | 6 | 45 | 25.8843 | −14.5327 | +56.4018 | 480 |
| Joint, strain | 7 | 10 | 45 | 31.9999 | −24.9743 | +25.0771 | 1088 |

Tests compare all 100 pairs against complex-vector rotations and signed strains
derived from singular stretches. The search covers isotropic integer multiples.
It excludes general integer transformations, atomic registry, relaxation and
energetics. Large cell strains limit physical interpretation of these candidates.
