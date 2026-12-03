# What is [SCRIMP](https://g-haine.github.io/scrimp/)?

**[SCRIMP](https://g-haine.github.io/scrimp/)** (Simulation and ContRol of Interactions in Multi-Physics) is a python package of methods and classes for the structure-preserving discretization and simulation of multi-physics models, using the formalism of port-Hamiltonian systems ([van der Schaft and Maschke (2002)](https://doi.org/10.1016/S0393-0440(01)00083-3)). 

**[SCRIMP](https://g-haine.github.io/scrimp/)** aims at speeding the coding process of the **Partitioned Finite Element Method** on a wide range of (multi-)physical systems ([Ferraro *et al.* (2024)](https://doi.org/10.1016/j.ifacol.2024.08.267)), and scrimp and save time!

The main objective of a **structure-preserving discretization** in the port-Hamiltonian formalism is to obtain a discrete version of the power balance satisfied by the Hamiltonian functional.

**See the website for more information and documentation: https://g-haine.github.io/scrimp/**

## SCRIMP v1.3.2 — numerical release candidate (not yet published)

The candidate extends the default consistent algebraic initializer to
qualified nonlinear and global-DOF DAEs. Supported selective nonlinear
mass bricks now prefer an exact GetFEM weak mass action and Newton
tangent, avoiding numerical mass-Hessian finite differences. Complex
or unqualified weak forms retain the historical matrix/FD fallback;
there is no unconditional claim of exact tangents for all GWFL models.

This candidate is tested locally first. The stable public version remains
v1.3.1 until the v1.3.2 acceptance gates and release publication complete.
See [the candidate numerical guide](docs/source/v132_numerical_defaults.rst).

## SCRIMP v1.3.1: nonlinear partial-time mass correction

SCRIMP **v1.3.1** contains an important numerical correctness fix.
For a nonlinear `dt=True` weak brick, `h*p.Test_p` in v1.3.0
differentiates the full product `d_t(h*p)`. If the physics requires
only `h*d_t(p)`, use the new explicit selector
`dt_variables=("p",)`. Omitting the selector intentionally retains
the previous interpretation for backwards compatibility: **affected
user weak bricks require an explicit migration**.

Use the [v1.3.1 GitHub Release](https://github.com/g-haine/scrimp/releases/tag/v1.3.1)
and its matching Docker image **once the published release is verified**.
The previous [v1.3.0 release](https://github.com/g-haine/scrimp/releases/tag/v1.3.0)
and its image remain immutable. Consult the
[mathematical and migration guide](docs/source/nonlinear_mass.rst),
[scientific issue #34](https://github.com/g-haine/scrimp/issues/34),
[merged PR #33](https://github.com/g-haine/scrimp/pull/33) and
[release qualification record](docs/V131_NONLINEAR_DT_RELEASE_GATE.md).

## Important: GWFL matrices are not NumPy matrices

SCRIMP is a **Python** package, but the weak-form strings passed to
GetFEM use its **Generic Weak-Form Language (GWFL)**. In nested
GWFL matrices, inner lists are **columns**, not the rows one expects
from Python/NumPy. Confusing these conventions can reverse the
direction of a physical boundary control.

See the [SCRIMP matrix notation and sign-check guide](docs/source/getfem_gwfl.rst)
and the [official GetFEM GWFL documentation ("Explicit matrices")](https://getfem.org/userdoc/gasm_high.html#explicit-matrices).

# Installation — Docker first, SCRIMP v1.3.1

The recommended installation is the precompiled Docker image
`ghcr.io/g-haine/scrimp:1.3.1`, using the qualified GetFEM 5.5,
complex PETSc/SLEPc, MUMPS and MPI numerical stack retained from
v1.3.0. User simulations and output files live in a **separate
local project**, not in the Docker image or SCRIMP source tree.

**For version v1.3.1**, download
`scrimp-project-template-v1.3.1.zip` from the
[GitHub v1.3.1 Release](https://github.com/g-haine/scrimp/releases/tag/v1.3.1),
once published. It selects the matching image explicitly. Install
Docker and optionally VS Code with the **Dev Containers** extension,
then execute:

```bash
docker pull ghcr.io/g-haine/scrimp:1.3.1
```

Open the extracted project in VS Code with **Dev Containers: Reopen
in Container**, or launch it directly with Docker. In its terminal,
run the genuine oscillator and an independent MPI startup check:

```bash
python simulations/first_simulation.py
mpiexec -n 2 python simulations/mpi_check.py
```

The oscillator writes `outputs/oscillator.csv` **on the host**;
the second command tests MPI initialization, not PDE physical parity.
The v1.3.1 release qualification additionally includes native real
Saint-Venant BDF2 integrations in MPI1/MPI2.

**Previous v1.3.0 release (27 November 2026):** the unchanged
[GitHub Release](https://github.com/g-haine/scrimp/releases/tag/v1.3.0)
provides the public `ghcr.io/g-haine/scrimp:1.3.0` image
(immutable digest
`sha256:737f58f12475723c0924f25528a0794a767fe6051dbecbd80a194d3b15eb3f01`).
It is not the recommended version for models requiring selected nonlinear
time-mass derivatives, but remains available for reproducibility.

For volume permissions, independent project setup and further options,
see the [installation guide](docs/source/install.rst),
[VS Code first-project guide](docs/source/vscode.rst) and
[v1.3.1 release qualification](docs/V131_NONLINEAR_DT_RELEASE_GATE.md).
Linux/Ubuntu AMD64 is the qualified platform; Windows, macOS and ARM64
remain best effort.

## Alternative: native Conda (existing installations and advanced users)

Conda remains supported as an **alternative**, especially for development and
users with a working existing native environment; it is not the v1.3.0 default.

1. Install [Conda](https://docs.conda.io/) or Micromamba.
2. Clone the repository: `git clone https://github.com/g-haine/scrimp`.
3. Enter it: `cd scrimp`.
4. Create the environment: `conda env create -f scrimp.yml`.
5. Activate: `conda activate scrimp`.
6. Install the package: `python -m pip install -e .`.

The historical `scrimp.yml` remains separate from the GetFEM 5.5/NumPy 2
Docker candidate; this change does not silently upgrade host dependencies.

## v1.3.0: conforming interfaces and MPI ParaView

In **v1.3.0**, SCRIMP automatically detects conforming internal
interfaces and, in MPI runs with complete identical mesh/FE-state
replicas, uses **rank 0 as the single writer** of shared ParaView
`.pvd`/`.vtu` files. Both behaviors are enabled by default.

An ambiguous/nonconforming interface or a ParaView model with
incomplete or inconsistent per-rank states **fails explicitly**,
rather than silently guessing orientation or exporting partial data.
The documented native qualification covers the 2D concentric
Heat-Wave model in both subdomain orientations at MPI 1 and 2;
other elements, geometries and truly distributed-only VTK data
are not implied.

To temporarily restore the previous behavior:

```bash
export SCRIMP_AUTO_INTERFACE=0
export SCRIMP_PV_EXPORT_MODE=legacy
```

**Warning:** the historical MPI `legacy` export may let
several ranks write the same file concurrently. For complete
per-rank replicas the new default is safer.

See the [dated production-path decision, successful native evidence,
corrected failures and explicit scope limitations](
docs/V130_INTERFACE_PV_PRODUCTION_DECISION_20261124.md).
The native **default-path smoke has PASSED**, without experimental
feature flags, at commit `241f58fb` in the pinned v1.3.0 RC3 image:
71 source tests, four MPI1/MPI2 genuine Heat-Wave DAE/CN runs,
energy/port-power balances and complete shared ParaView output.
The reproducible check is `scripts/run-v130-production-defaults.sh`;
evidence is `v130-auto-interface-MPI-CN-241f58fb-YEJXJhSK.zip`.
This proves the documented Heat-Wave test scope only, not all
geometries or MPI configurations.

## v1.3.0 examples, energy/power and output files

The eight canonical Python examples now produce **their own real
GetFEM/PETSc plots and numerical data**, rather than requiring users
to invoke sandbox acceptance probes to render figures. The v1.3
user output convention is

```text
working_directory/
└── outputs/
    └── system_name/
        ├── png/     svg/     gif/
        ├── mesh/    log/
        └── npz/     json/
```

There is **one `outputs/` root per working directory**; examples
do not create generic `outputs/log`, `outputs/mesh`,
`outputs/png` or `outputs/pv` siblings. All eight canonical examples (eight MPI1 configurations and
Heat--Wave MPI2 as a ninth case) completed the **revised clean-layout**
native smoke on 27 November 2026, source `20d79d0d`:
`PASS_V130_ALL_NINE_REAL_USER_EXAMPLE_OUTPUT_CASES`, with
exactly one `outputs/` root, no legacy sibling folders,
genuine PVD/VTU time data and valid ZIP CRC. This
closes the canonical example output-layout gate.

`DPHS.plot_Hamiltonian()` exports actual total/partial energies
and raw port powers in PNG/SVG/NPZ. The helper
`compute_powers()` uses genuine CN step powers only when
**every accepted CN state is saved**; for decimated CN, BDF,
BDF2 and ARKIMEX it reports true saved-state nodal powers and an
**approximate trapezoidal work**, not hidden solver-stage work.
A generic plotted balance is not proof of energy conservation or
passivity for an arbitrary model.

See the [energy and time integration guide](docs/source/energy_and_power.rst),
[example output contract](docs/V130_EXAMPLES_OUTPUT_CONTRACT.md), and
[release-readiness status](docs/V130_RELEASE_READINESS_2026-11-27.md).
The documentation workflow builds HTML, LaTeX and PDF on pushes;
a maintained local reproducer is
`bash scripts/run-v130-docs-build.sh` (requires Sphinx and LaTeX).

## v1.3.0: start your own SCRIMP project in VS Code

The v1.3.0 user workflow separates **installation** from
**simulations**. The goal is to choose a precompiled Docker image,
compile Docker locally, or use native Conda — and then work in the
**same independent VS Code project**. Your scripts, geometries and
results stay on your computer; they are never baked into Docker.

A reusable starter lives in [project-template](project-template/).
The official release ZIP already selects the stable image. To create
an independent project from a source checkout, select it explicitly:

```bash
python3 scripts/create-scrimp-project.py "$HOME/MySCRIMPProject" \
    --image ghcr.io/g-haine/scrimp:1.3.0
```

Open that new directory with VS Code and use **Dev Containers:
Reopen in Container** when using Docker. The template provides
serial Python debugging, an MPI startup task and a genuine short
mass–spring–damper simulation that saves
`outputs/oscillator.csv` locally. For native Conda, select the
native interpreter instead of reopening in a container.

See the [complete first-project / Dev Containers tutorial](docs/source/vscode.rst).
The public precompiled image is qualified on Linux/AMD64. Users of
the official release ZIP need **no SCRIMP source checkout**.
Older source-tree templates may still default to local development
images; the official ZIP pins the stable GHCR tag.

## GetFEM 5.5 / NumPy 2 native MPI environment (v1.3.0)

For a from-source **parallel GetFEM 5.5** build (Conda or Docker),
MPI dependency checks, actual wave scaling experiments and
an opt-in GHCR image publication workflow, see
[installation and MPI build instructions](docs/source/install.rst).

The released image contains SCRIMP's five maintained GetFEM 5.5
patches, complex PETSc/SLEPc and distributed MUMPS. Its independent
fresh-host Ubuntu/AMD64 acceptance is **not** a validation of
Windows/macOS, ARM64 or native Conda. The historical `scrimp.yml`
remains unchanged.

## v1.3.0 PETSc/MUMPS performance

SCRIMP v1.3.0 uses an exact `on_change` MUMPS reuse policy
by default: the symbolic factor is retained while the sparse graph stays
unchanged, and the numerical factor is retained only when the actual PETSc
coefficients have not changed. On MPI runs, MUMPS parallel symbolic
analysis is enabled by default, subject to explicit solver options.

The v1.3.0 qualification compares the
original v1.2.0 wave example in serial with the current code in serial
and on 2/4/6 ranks, including actual full vectors and per-stage timings:

```bash
bash sandbox/run_v130_wave_benchmark.sh 0.04 3
```

See [solver reuse and benchmark methodology](docs/source/performance.rst)
and [v1.3.0 release plan and acceptance gates](docs/V130_RELEASE_PLAN.md),
with technical investigations and known limitations in the
[development history](docs/V130_DEVELOPMENT_ROADMAP.md).
