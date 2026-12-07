<div align="center">

# MOWAO

**A Multi-Objective Water Algorithm for Optimization of NP-Hard Problems**

*A physics-inspired metaheuristic that models the behaviour of water molecules to approximate Pareto fronts.*

<p>
  <img src="https://img.shields.io/badge/Python-3.12%2B-3776AB?style=for-the-badge&logo=python&logoColor=white" alt="Python">
  <img src="https://img.shields.io/badge/C-A8B9CC?style=for-the-badge&logo=c&logoColor=black" alt="C">
  <img src="https://img.shields.io/badge/NumPy-013243?style=for-the-badge&logo=numpy&logoColor=white" alt="NumPy">
  <img src="https://img.shields.io/badge/Matplotlib-11557C?style=for-the-badge&logo=plotly&logoColor=white" alt="Matplotlib">
</p>

<p>
  <img src="https://img.shields.io/pypi/v/mowao?style=flat-square&label=PyPI&color=blue" alt="PyPI version">
  <img src="https://img.shields.io/badge/Journal-Array%20(Elsevier)-orange?style=flat-square" alt="Array">
  <img src="https://img.shields.io/badge/License-MIT-yellow?style=flat-square" alt="MIT License">
  <img src="https://img.shields.io/badge/Platform-Linux%20%7C%20Windows-lightgrey?style=flat-square" alt="Platform">
</p>

</div>

---

## Overview

Many engineering and computational problems require several **conflicting objectives** to be optimised at the same time. Instead of a single best answer, such problems have a set of trade-off solutions called the **Pareto front**.

**MOWAO** (Multi-Objective Water Algorithm Optimization) is a multi-objective extension of the Water Optimization Algorithm (WAO). Inspired by the physicochemical behaviour of water molecules, it introduces three mechanisms that regulate the search and balance exploration against exploitation:

| Mechanism | Purpose |
|-----------|---------|
| **Adaptive bonding** | Lets solutions interact and share information in the way molecules form bonds |
| **Velocity-based movement** | Moves candidate solutions through the search space with bounded velocities |
| **Evaporation** | Releases solutions to escape crowded or stagnant regions and keep diversity |

The algorithm core is written in **C** for speed and exposed to **Python** as an installable package, so it can be used from Python scripts or directly from C.

## Highlights

- **223 multi-objective test cases** in the evaluation
- Benchmarks from **ZDT, CEC 2009, CEC 2018, CEC 2020 and CEC 2023**
- **16 real-world engineering problems**
- Compared against **NSGA-II, SPEA2, MOEA/D, MOPSO, MOGNDO, MOFDO and MOANA**
- Measured with **Inverted Generational Distance (IGD)** and **Hypervolume (HV)**
- Competitive and, in many cases, superior Pareto-front approximation across scenarios

## How it works

```mermaid
flowchart LR
    A[Initialise population] --> B[Evaluate objectives]
    B --> C[Adaptive bonding]
    C --> D[Velocity-based movement]
    D --> E[Evaporation]
    E --> F[Update repository of non-dominated solutions]
    F -->|next iteration| B
    F -->|max iterations reached| G[Pareto front]
```

## Repository structure

```
MOWAO/
├── mowao/            # Algorithm implementation
├── src/              # Source code of the Python package
├── example/          # Three ready-to-run examples (Python and C)
├── pyproject.toml
├── setup.py
├── LICENSE
└── README.md
```

## Installation

### From PyPI

Pre-built wheels are published for **CPython 3.12, 3.13 and 3.14** on **Linux (x86-64)** and **Windows (x86-64)**.

```bash
pip install mowao
```

### From source

```bash
git clone https://github.com/arman-daliri/MOWAO
cd MOWAO
pip install .
```

Building from source requires a C compiler such as GCC or Clang.

## Quick start

The example below solves the two-objective **ZDT1** benchmark.

```python
import mowao


def ZDT1(x, f, cb):
    f1 = x[0]
    g = 1 + 9.0 / (len(x) - 1) * sum(x[1:])
    f2 = g * (1 - pow((f1 / g), 0.5))
    f[0] = f1
    f[1] = f2


def main():
    mw = mowao.mowao()

    # Algorithm parameters
    mw.maxiter = 100
    mw.hpop = 100
    mw.nrepo = 80
    mw.bond_radius = 0.001
    mw.push = 0.5
    mw.evaporate = 0.5
    mw.coef = 2

    # Problem definition
    mw.nobj = 2
    mw.nvar = 10
    mw.func_set(ZDT1, None)
    mw.alloc()

    for i in range(mw.nvar):
        mw.lb[i] = 0.0       # lower bound of variable i
        mw.ub[i] = 1.0       # upper bound of variable i
        mw.vlb[i] = -0.15    # lower bound of velocity
        mw.vub[i] = 0.15     # upper bound of velocity

    mw.init()
    mw.run(0)
    # ... inspect or plot the resulting Pareto front (see the example folder)
    mw.clean()


main()
```

### Defining your own problem

An objective function receives the decision vector `x` and writes its objective values into the output vector `f`:

```python
def my_problem(x, f, cb):
    f[0] = x[0] ** 2
    f[1] = (x[0] - 2) ** 2
```

Then set `mw.nobj` (number of objectives), `mw.nvar` (number of variables), register the function with `mw.func_set(my_problem, None)`, define the bounds and call `alloc()`, `init()` and `run()` as shown above.

### Parameters

| Parameter | Description |
|-----------|-------------|
| `maxiter` | Maximum number of iterations |
| `hpop` | Population size |
| `nrepo` | Size of the repository of stored non-dominated solutions |
| `bond_radius` | Radius that controls bonding between solutions |
| `push` | Strength of the velocity-based push |
| `evaporate` | Evaporation rate |
| `coef` | Algorithm coefficient |
| `nobj` | Number of objectives |
| `nvar` | Number of decision variables |
| `lb`, `ub` | Lower and upper bounds of each variable |
| `vlb`, `vub` | Lower and upper bounds of each velocity component |

### Running the bundled examples

```bash
git clone https://github.com/arman-daliri/MOWAO
cd MOWAO/example/
python example1.py      # or: python example2.py
```

To run the **C example**, you need a C compiler such as GCC or Clang:

```bash
make
./example               # Windows: example.exe
```

If you use Clang instead of GCC, change `CC = gcc` to `CC = clang` in the `Makefile`.

## Evaluation protocol

| Item | Details |
|------|---------|
| Benchmark suites | ZDT, CEC 2009, CEC 2018, CEC 2020, CEC 2023 |
| Real-world problems | 16 engineering optimisation problems |
| Total test cases | 223 |
| Competitors | NSGA-II, SPEA2, MOEA/D, MOPSO, MOGNDO, MOFDO, MOANA |
| Metrics | IGD (lower is better), HV (higher is better) |

## Background

MOWAO builds on the single-objective **Water Optimization Algorithm (WAO)**, introduced in *The water optimization algorithm: a novel metaheuristic for solving optimization problems* (Applied Intelligence, 2022).

## Authors

- Mohammad Mahdi Mir
- Parastoo Ghazanfari
- Nima Zaeimzadeh
- Nora Mahdavi
- Arman Daliri
- Mahdieh Zabihimayvan
- Seyed Mohsen Mirhosseini

## Citation

If you use MOWAO in your research, please cite:

> Mir M. M., Ghazanfari P., Zaeimzadeh N., Mahdavi N., Daliri A., Zabihimayvan M., Mirhosseini S. M. *MOWAO: A multi-objective water algorithm for optimization of NP-hard problems.* Array, 2026, 32, 101217. DOI: 10.1016/j.array.2026.101217

```bibtex
@article{mir2026mowao,
  title   = {MOWAO: A multi-objective water algorithm for optimization of NP-hard problems},
  author  = {Mir, Mohammad Mahdi and Ghazanfari, Parastoo and Zaeimzadeh, Nima and Mahdavi, Nora and Daliri, Arman and Zabihimayvan, Mahdieh and Mirhosseini, Seyed Mohsen},
  journal = {Array},
  volume  = {32},
  pages   = {101217},
  year    = {2026},
  doi     = {10.1016/j.array.2026.101217}
}
```

## License

This project is released under the MIT License. See the `LICENSE` file for details.
