# Lattice matching for TiO₂ / Ti₃C₂

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/RoReyesPrado/Systematic-Approach-for-Constructing-Tetragonal-Hexagonal-Heterojunctions/blob/da15a0ca2523f7294ef295aada777207c5a43220/Quickstart_Colab.ipynb) · [Notebook](Quickstart_Colab.ipynb) · [Run locally](#run-in-vs-code) · [LaTeX table](docs/screening_table.tex)

How much strain does a close geometric match require? We hold anatase TiO₂ fixed
and map the ordered vectors of bare Ti₃C₂ onto the substrate. The searches compare
relative Frobenius mismatch, peak absolute principal Green–Lagrange strain and atom count.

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

[Expansion](expansion_sy.py) · The navy outlines mark independent minima for 1 ≤ n, m ≤ 10.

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

## Start in Colab

1. Open the badge above and choose **Runtime → Run all**. A CPU is sufficient.
2. Read the output below each cell. No manual upload is required.
3. Change `limit` in section 2 and rerun sections 2 and 3 to explore other cell sizes.

The badge links to a fixed notebook revision. Its setup cell loads the
[corresponding Python sources](https://github.com/RoReyesPrado/Systematic-Approach-for-Constructing-Tetragonal-Hexagonal-Heterojunctions/tree/16a5916a11ccdb6bd39ba9fb5f0268fd83ad03c6) in Colab.

## Run in VS Code

Open the repository folder and select a Python 3.10+ interpreter with **Python: Select Interpreter**.
Open a new terminal and run the following commands. On Windows, use
`python3.10` in place of `python` if that is the interpreter you selected.

```sh
python -m pip install -r requirements.txt
python rotation.py
python rotation.py --paper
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

The rotation scan uses 0.1° steps and the joint scan uses 0.5° steps from −180° to 180°.
The `--paper` option displays the full mismatch curve alone.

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
For fixed n,m the deformation gradient is F(0)Rᵀ. Its singular values and
principal strains are independent of angle. The joint scan reports the angle
minimizing mismatch for each pair. Counts assume 12n² + 5m² atoms.

Tests compare complex-vector residuals, singular stretches and an independent
SVD alignment across all 61,504 ordered pairs. The 147 populated surface values agree
within 10⁻⁹ percentage points. External benchmarking remains pending. Tested with Python 3.10.11, NumPy 2.2.6
and Matplotlib 3.10.6.

</details>

### Acknowledgments

OpenAI Codex assisted with Python implementation, numerical tests, visualization and documentation.
