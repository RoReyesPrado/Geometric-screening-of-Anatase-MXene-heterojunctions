# Lattice matching for TiO₂ / Ti₃C₂

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/RoReyesPrado/Systematic-Approach-for-Constructing-Tetragonal-Hexagonal-Heterojunctions/blob/35c04abc42278c56456c26c74fd066798ef32f3a/Quickstart_Colab.ipynb) · [Notebook](Quickstart_Colab.ipynb) · [Methods](#conventions-and-method) · [LaTeX table](docs/screening_table.tex)

How much deformation does the closest geometric match require? These four
searches compare square anatase and hexagonal bare Ti₃C₂ using ordered in-plane
lattice vectors. The substrate stays fixed.

![Relative Frobenius mismatch versus rotation and continuous length ratio, with the integer strain map](docs/joint.png)

For isotropic multipliers through 10, **(5, 6)** minimizes mismatch at 25.88%.
**(7, 10)** reduces peak strain from 56.40% to 25.08%, at the cost of 608 more
atoms. Gray marks values above 105% in all plots. Calculations and rankings use
the full values.

## Start in Colab

1. Open the badge above and choose **Runtime → Run all**. A CPU is sufficient.
2. Read the output below each cell. No manual upload is required.
3. Change `limit` in section 2 and rerun sections 2 and 3 to explore other cell sizes.

The badge links to a fixed notebook revision. Its setup cell loads the
[corresponding Python sources](https://github.com/RoReyesPrado/Systematic-Approach-for-Constructing-Tetragonal-Hexagonal-Heterojunctions/tree/70bd75dd1a660c35e48d7513f7760c23e13fbc59) in Colab.

## Run in VS Code

Open the repository folder and select a Python 3.10+ interpreter with **Python: Select Interpreter**.
Open a new terminal and run the following commands. On Windows, use
`python3.10` in place of `python` if that is the interpreter you selected.

```sh
python -m pip install -r requirements.txt
python rotation.py
python expansion_sy.py --limit 10
python rot_exp-sy.py --limit 10
python rot_exp_2x2.py --max-index 2 --max-det 8
python -m unittest -v
```

For notebook mode, install the VS Code Python and Jupyter extensions,
open `Quickstart_Colab.ipynb`, select the same environment as the kernel and
click **Run All**. Local files take precedence outside Colab.

Use `--no-plot` for console output alone. Append `--save result.pdf` to save a
new figure in PDF, SVG or PNG format. Existing files are protected.
No CSV files are written.

## Four search spaces

| Script | Independent variables | Output |
|---|---|---|
| [Rotation](rotation.py) | θ in 0.1° steps | Mismatch and signed strain curves |
| [Expansion](expansion_sy.py) | Integer n, m | Two heat maps at θ = 0° |
| [Joint](rot_exp-sy.py) | θ in 0.5° steps and integer n, m | Continuous mismatch surface and discrete peak strain |
| [Matrices](rot_exp_2x2.py) | Ordered 2 × 2 integer matrices M, N | Three discrete surfaces grouped by determinants |

The scalar angle scans cover −180° to 180°. The joint surface uses
0.5 ≤ r ≤ 1.6 with r = m a₂ / (n a₁). Only integer pairs enter the rankings.

<details>
<summary>Primitive rotation and integer expansion figures</summary>

![Rotation scan](docs/rotation.png)
![Expansion heat maps](docs/expansion.png)

</details>

### Integer cell transformations

![Independent minima on the determinant grid](docs/matrix.png)

The positive determinant counts parent cells and scales in-plane area.
Doubling both cell vectors gives a determinant of four. At determinants
(3, 5) the model contains 12 × 3 + 5 × 5 = 61 atoms.

With entries from −2 to 2 and positive determinants through 8, the search
compares 61,504 ordered basis pairs representing 324 pairs of sublattices
under column Hermite normal form. Different bases may change the ordered
vector mismatch. The search retains them. Determinant 7 is unattainable
under these bounds, leaving gaps in the surfaces.

Each tile minimizes one quantity within a determinant pair. The first two
panels compare zero rotation and optimal rotation. The third gives the
minimum peak strain common to both branches. For a fixed matrix pair,
rotation leaves both principal strains invariant. Winners in different
panels may have different matrices.

The matrix scan is exploratory. Its bounds restrict the search, and it
does not determine atomic registry, adhesion or stability.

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
minimizing mismatch for each pair. The 105% display limit applies to both metrics. Counts assume 12n² + 5m² atoms.

## Reference results

| Selection | n | m | Angle (°) | Mismatch (%) | E1 (%) | E2 (%) | Atoms |
|---|---:|---:|---:|---:|---:|---:|---:|
| Rotation | 1 | 1 | 45 | 30.3261 | +1.0729 | +103.2186 | 17 |
| Expansion, mismatch | 7 | 6 | 0 | 73.0468 | +19.5158 | +158.5475 | 768 |
| Expansion, strain | 7 | 10 | 0 | 86.9151 | −24.9743 | +25.0771 | 1088 |
| Joint, mismatch | 5 | 6 | 45 | 25.8843 | −14.5327 | +56.4018 | 480 |
| Joint, strain | 7 | 10 | 45 | 31.9999 | −24.9743 | +25.0771 | 1088 |

The scalar reference cases use the coordinate basis. Tests compare vector
residuals in the complex plane, singular stretches and an independent
SVD alignment on a small integer grid. Local validation used Python 3.10.11,
NumPy 2.2.6 and Matplotlib 3.10.6.
