# M.Sc. project — particle swarm path planning (HPC)

**Sean Murray** · M.Sc. High Performance Computing · Trinity College Dublin (2018–2020)

Serial and parallel **Particle Swarm Optimisation (PSO)** for 2D waypoint path planning on occupancy-grid maps, plus classic PSO benchmark functions (Ackley, Griewank, Rosenbrock, Sphere). Parallel builds use **MPI** and **OpenMP** (hybrid optional).

## Written in 2021

This is **M.Sc. project work from 2021** (Trinity College Dublin, High Performance Computing), completed before mainstream coding LLMs. The C sources, MPI/OpenMP variants, sample maps, plots, and report are that project. The Makefiles also build on a normal laptop (Homebrew or apt GSL); cluster `module load` lines from the Trinity era are in `ARCHITECTURE.md`.

Large SCORE-P traces, literature PDFs, and raw Excel dumps from the cluster runs are not kept in this tree; ask if you need those artefacts.

![Parallel run screen output](report/plots/screenoutput.PNG)

## What’s in here

| Path | Role |
| --- | --- |
| `main.c`, `pso.c`, `path.c`, `utils.c` | Serial / demo binary (`prog`) |
| `mpi-omp/` | MPI (+ OpenMP) parallel build |
| `scripts/` | Example run scripts from the cluster era |
| `sample_map_*.txt` | Occupancy grids used in the path demos |
| `report/final report.pdf` | Written project report |
| `report/plots/` | Figures from the report |
| `ARCHITECTURE.md` | Serial vs parallel layout |

## Build (portable)

Needs a C99 compiler and [GSL](https://www.gnu.org/software/gsl/).

```bash
# macOS (Homebrew)
brew install gsl
make

# Linux (example)
# sudo apt install libgsl-dev
make
```

Parallel build (needs `mpicc` and OpenMP):

```bash
cd mpi-omp
make
```

## Run

**Benchmark demos** (first argument is the function name):

```bash
./prog sphere
./prog ackley
./prog griewank
./prog rosenbrock
```

**Path planning** on the sample occupancy grid (default map if `-m` is omitted):

```bash
./prog -m sample_map_OpenRooms.txt -n 5
# or simply:
./prog -n 5
```

Useful flags: `-m map.txt`, `-n waypoints`, `-c/-d` start x/y, `-e/-f` end x/y, `-a/-b` world size (must match the map), `-v` verbose.

Laptop defaults use a few hundred PSO steps so a run finishes in seconds. The original cluster experiments in the report used ~10k steps.

**Parallel** (from `mpi-omp/` after `make`):

```bash
mpirun -n 4 ./prog -m sample_map_OpenRooms.txt -n 5
```

## Results at a glance

- Serial PSO on standard test functions, with timing in the report.
- MPI / hybrid variants for larger swarms; speed-up figures under `report/plots/`.
- Path application: waypoints on indoor-style grids (`sample_map_Doorways.txt`, `sample_map_OpenRooms.txt`).

Read `report/final report.pdf` for method, experiments, and discussion.

## License

MIT. See `LICENSE`.
