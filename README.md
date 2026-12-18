# SI Symmetry Numbers

The notebooks, reference data, and exported reports in this repository accompany
the paper [Symmetry Numbers: A Flexible Approach for Molecules and Transition States](https://doi.org/10.1021/acs.jpca.6c04361)
(Maxim Papusha, Andreas V. Copan, Brandon Rotavera, and Kai Leonhard,
*J. Phys. Chem. A* **2026**, *130* (49), 10104–10113).

The symmetry-number implementation is available in the
[StereoMolGraph repository](https://github.com/maxim-papusha/StereoMolGraph).
For the underlying stereochemistry-aware graph representation and isomorphism
algorithms, see [StereoMolGraph: Stereochemistry-Aware Molecular and Reaction Graphs](https://doi.org/10.1021/acs.jcim.5c02523).

## Contents

- `data/`: reference datasets used by the notebooks.
- `notebooks/`: Jupyter notebooks and small notebook helpers.
- `reports/`: exported HTML reports generated from selected notebooks.
- `pyproject.toml`: Python dependency metadata for reproducing the notebook environment.

## Environment

The notebooks target Python 3.13+.

Install the environment with:

```bash
pip install -e .
```

The main runtime dependencies are `stereomolgraph`, `rdkit`, `pandas`, and
`ipykernel`.

## Data Provenance

`data/kinbot.csv` contains the KinBot benchmark data used for the manuscript's
topological symmetry-number comparison.

The benchmark originates from:

> Van de Vijver, R.; Zador, J. KinBot: Automated Stationary Point Search on
> Potential Energy Surfaces. *Computer Physics Communications* **2020**, *248*,
> 106947. https://doi.org/10.1016/j.cpc.2019.106947

The CSV in this repository is the local benchmark table used by the notebooks
for reproducing the manuscript comparisons.