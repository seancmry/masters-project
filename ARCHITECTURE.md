# Architecture — masters project

```text
  maps / CLI flags          PSO settings
        │                         │
        ▼                         ▼
   path.c (grid, cost) ◄──── pso.c / pso_mpi.c / pso_omp.c
        │                         │
        └──────────► main.c ──────┘
                       │
                       ▼
                    prog (+ timers in utils.c)
```

## Two trees

| Tree | Binary | Parallelism | When to use |
| --- | --- | --- | --- |
| Repo root | `./prog` | None (serial) | Laptop demos, path planning, benchmark functions |
| `mpi-omp/` | `./prog` | MPI ranks; OpenMP inside ranks when linked with `-fopenmp` | Cluster / multi-core scaling runs |

Shared ideas (fitness functions, path cost, CLI) appear in both trees. They drifted during the project — treat `mpi-omp/` as the parallel variant, not a git submodule of the serial tree.

## Historical Trinity modules (optional)

On the college cluster (post March 2021 tooling):

```text
module load gcc/9.3.0
module load gsl/2.5
module load openmpi/3.1.6
# instrumented runs:
module load scorep/6.0
```

The root and `mpi-omp` Makefiles resolve GSL via `gsl-config` or Homebrew. On the Trinity cluster, the module loads above supplied the same libraries through absolute paths under `/home/support/...`.

## Inputs → process → outputs

1. **Inputs:** map file, start/end, waypoints, PSO coefficients (CLI in `utils.c`).
2. **Process:** initialise swarm → evaluate fitness (benchmark or path cost) → update velocities/positions → stop on steps / convergence.
3. **Outputs:** console fitness / path; report plots and PDF under `report/`.
