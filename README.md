# Lattice matching for TiO₂ / Ti₃C₂ (Tetragonal - Hexagonal)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/RoReyesPrado/Geometric-screening-of-Anatase-MXene-heterojunctions/blob/3d33474f06ce33f9627a3332e5b2b054d74dbf42/Quickstart_Colab.ipynb) · [Notebook](Quickstart_Colab.ipynb) · [Run locally](#run-in-vs-code)

In Colab, choose **Runtime → Run all**. Change `limit` in section 2 to explore larger cells.

Anatase TiO₂ is fixed. Each search reports the mismatch, the largest absolute
principal Green–Lagrange strain of bare Ti₃C₂ and the atom count.

## Isotropic supercells

| Search | Selected by | n | m | θ | Mismatch | Peak strain | Atoms |
|---|---|---:|---:|---:|---:|---:|---:|
| Rotation | Mismatch | 1 | 1 | +45° | **30.33%** | 103.22% | 17 |
| Expansion | Mismatch | 7 | 6 | 0° | **73.05%** | 158.55% | 768 |
| Expansion | Strain | 7 | 10 | 0° | 86.92% | **25.08%** | 1088 |
| Joint | Mismatch | 5 | 6 | +45° | **25.88%** | 56.40% | 480 |
| Joint | Strain | 7 | 10 | +45° | 32.00% | **25.08%** | 1088 |

[Rotation](rotation.py) · Rigid rotation changes mismatch while both principal strains stay constant.

![Primitive-cell mismatch and principal strains](docs/rotation.png)

[Expansion](expansion_sy.py) · Isotropic expansion with 1 ≤ n, m ≤ 10.

![Expansion at zero rotation](docs/expansion.png)

[Joint search](rot_exp-sy.py) · The continuous surface uses r = m a₂/(n a₁). The strain map uses integer pairs.

![Continuous mismatch and discrete peak strain](docs/joint.png)

## Integer supercells

[Matrix search](rot_exp_2x2.py) · Entries from −2 to 2 and positive determinants through 8
give 61,504 ordered basis pairs and 324 sublattice pairs. Each determinant counts parent cells.

| Minimum | det M | det N | Angle | Mismatch | Peak strain | Atoms |
|---|---:|---:|---:|---:|---:|---:|
| Zero-angle mismatch | 4 | 6 | 0° | **20.02%** | 32.88% | 78 |
| Optimal mismatch and peak strain | 3 | 5 | +15.475° | **3.81%** | **5.16%** | 61 |

![Independent minima at each determinant pair](docs/matrix.png)

For the same 61-atom correspondence, rotation lowers mismatch from 26.73% to 3.81%.
The signed strains remain +1.07% and +5.16%. Each tile minimizes its own objective.
Determinant 7 is absent under these bounds. Gray denotes values above 100% in maps
and surfaces. Surface heights stop at 105%. Rankings use the complete data.

These geometric results are bounded by the search domain. External validation,
atomic registry and DFT relaxation remain open.

## Run in VS Code

Open the project folder, select Python 3.10 or later and run:

```sh
python -m pip install -r requirements.txt
python rotation.py
python expansion_sy.py
python rot_exp-sy.py
python rot_exp_2x2.py
```

Use `--save result.pdf` to save a figure or `--no-plot` for console output.
Use `python rotation.py --paper` for the single-panel rotation figure.

<details>
<summary>Geometry, references and numerical checks</summary>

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
For fixed ordered cells, rotation gives $F_\theta=F_0 R^{\mathsf T}$ and
$E_\theta=R E_0 R^{\mathsf T}$. This rotates the principal directions while
preserving both eigenvalues. Changing the cell correspondence can change them.

The [test suite](tests/) checks the analytical solutions, rotation invariance,
integer searches and plots. Run `python -m unittest` from the project root
after changing the code. External benchmarking remains pending.

</details>

### Acknowledgments

OpenAI Codex assisted with Python implementation, numerical tests, visualization and documentation.
