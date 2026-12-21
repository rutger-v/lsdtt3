# Benchmarking the LEM algorithms

This page explains how to benchmark the process solvers used by the landscape
evolution model on your own machine. It covers the **hillslope** solvers. A
**fluvial** suite may be added [later](#fluvial-algorithms).

To compare flow routing and surface metrics with RichDEM, TopoToolbox and Whitebox, see
[Running benchmarks on your own system](../what_is_lsdtt3/running_benchmarks.md).
The two suites are independent: this one is C++ only, downloads nothing, and needs neither
pixi nor Python (except for the optional [plots](#6-plot-the-results)). CTest does not run it.

## What is measured

`lsdtt-hillslope-benchmark` measures **compute time against error** for two ways of solving the
Roering nonlinear hillslope law:

| arm | method | setting swept |
|---|---|---|
| `rkl2` | explicit finite volumes, RKL2 integrator (adaptive, error controlled) | error tolerance, 1 to 1e-5 m |
| `ftcs` | the same, forward Euler (grids up to 150) | CFL factor |
| `qimp_jacobi` | Q-imp ([Perron, 2011](#references)), BiCGSTAB with a Jacobi preconditioner | number of steps, 1 to 4096 (1024 above grid 150) |
| `qimp_ilut` | Q-imp, BiCGSTAB with an incomplete-LU preconditioner | the same |
| `qimp_direct` | Q-imp, sparse direct solver (grids up to 150) | the same |

Q-imp is written for speed (`tests/cpp/perron_qimp_fast.hpp`): evolving cells only, sparsity pattern kept between
steps, rows computed inline. The benchmark checks that one step agrees with the library's Q-imp. Which of its three linear solvers is
fastest depends on the step, so compare RKL2 with the best of them.

The **problems** are those of Appendix B of Perron (2011): a `strip` five rows wide (effectively 1-D) and
a `disc`. The **cases** are:

| case | start | forcing | interval |
|---|---|---|---|
| `T` | flat | uplift U | 250 kyr |
| `S` | steady at U | uplift 2U | 25 kyr |
| `R` | steady at U plus 0.1 m of noise | uplift 2U | 25 kyr |
| `N95` | steady at 0.4 U | uplift U, chosen so that its steady state has steepest slope 0.95 S_c | 10 kyr |
| `N97` | the same, for 0.97 S_c | | 5 kyr |

For `N95` and `N97`, U is the uplift whose steady state has steepest slope 0.95 or 0.97 S_c at the fixed edge, found from the flux law. Each run starts steady at 0.4 U and then runs with uplift U for the interval shown. The run does not hold that slope exactly: on the 150-cell disc the steepest slope at the end of the run was 0.957 S_c (`N95`) and 0.981 S_c (`N97`).

**How error is measured.** The two methods discretise space differently, so they converge to different
answers. Each is scored on its *time* error, against its own converged answer. How far each one's steady state is from
the analytical one is reported separately, in the references table.

**Checks made by every job.** The RKL2 answer that errors are measured from must agree with a tighter one, with forward Euler
extrapolated to zero step (grids up to 100) and with fully implicit Newton extrapolated to zero step (grids up to 50).
A failed check makes the job exit with an error.

**What limits the run time.** No timed run is longer than `--cap` (60 s). After each RKL2 setting the driver sets a limit of 30 times that run's time, and an arm stops once one of its runs takes more than half that limit, that is more than about 15 times the time RKL2 took at the same setting. An error that an arm had not reached when it stopped is `not_reached`, and no ratio is given for it at that error.

### What it does not cover

- **Rivers.** The hillslopes run alone. A coupled model adds an error of its own, set by its timestep.
- **Newton's speed.** Newton is run only as a check. Q-imp is one Newton iteration per step.
- **Error on grids above 300**, and threads: the [scaling run](#thread-and-grid-scaling) times single steps and measures no error.

## Running on a server

### 1. Build

You need a C++17 compiler, the usual [build dependencies](building_from_source.md)
and **Eigen 3**; without Eigen the benchmark is not built.

```sh
cd /path/to/lsdtt3
git status --short           # (before building) should be empty: results are labelled by commit
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DLSDTT_EIGEN=ON -DBUILD_TESTING=ON \
    > /tmp/lsdtt3_configure.log || tail /tmp/lsdtt3_configure.log
grep "Eigen3 *:" /tmp/lsdtt3_configure.log        # must say ON
grep CMAKE_BUILD_TYPE build/CMakeCache.txt        # must be Release
cmake --build build -j 8 --target lsdtt-hillslope-benchmark \
    lsdtt-test-explicit-fv-rkl2 lsdtt-test-explicit-fv-hillslope-solver
```

Rebuild after every `git pull`; the benchmark cannot tell that a binary is stale.

### 2. Check

```sh
export LSDTT3=$PWD
export RESULTS=/path/to/results/$(date +%Y%m%d)_$(git rev-parse --short HEAD)
mkdir -p "$RESULTS"
for t in explicit-fv-rkl2 explicit-fv-hillslope-solver; do      # both must say exit 0
    ./build/tests/lsdtt-test-$t > "$RESULTS/test_$t.log"; echo "$t exit $?"
done
for p in strip disc; do                                         # under a minute each
    ./build/tests/lsdtt-hillslope-benchmark "$RESULTS/quick_$p" --problem $p --grid 25 --quick | tail -1
done
```

Both quick runs must end with `hillslope benchmark finished`.

### 3. The jobs

There are 9 jobs, one per problem and grid. Save this as `$RESULTS/run_hillslope_benchmark.sh`. It runs one job by
number, or all of them in order, smallest grids first.

```bash
#!/bin/bash
# usage: run_hillslope_benchmark.sh <job 0-8 | all> [extra options]
set -u
: "${LSDTT3:?set LSDTT3 to the lsdtt3 checkout}"
: "${RESULTS:?set RESULTS to the output directory}"
which=${1:?job number or all}; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
jobs=()
for n in 25 50 100 150; do for p in strip disc; do jobs+=("$p $n"); done; done
jobs+=("disc 300")
fail=0
run_one() {
    local p n rc; read -r p n <<< "$1"; shift
    local out="$RESULTS/${p}_n${n}"
    if [ -e "$out" ]; then echo "SKIP $out already exists"; return 0; fi
    mkdir -p "$out"
    { date; hostname; lscpu; echo "affinity: $(taskset -cp $$)"
      git -C "$LSDTT3" rev-parse HEAD; git -C "$LSDTT3" status --short
      uptime; } > "$out/provenance.txt"
    "$LSDTT3/build/tests/lsdtt-hillslope-benchmark" "$out" --problem "$p" --grid "$n" "$@" > "$out/run.log" 2>&1
    rc=$?
    echo "$rc" > "$out/exit_code"
    echo "$p n=$n exit $rc"
    [ "$rc" -eq 0 ] || fail=1
}
if [ "$which" = all ]; then
    for j in "${jobs[@]}"; do run_one "$j" "$@"; done
else
    run_one "${jobs[$which]}" "$@"
fi
exit $fail
```

Expect **about two hours** in total, half of it the 300 disc. This is extrapolated from a laptop (thermally limited, so indicative only),
where the 50 disc took 3 minutes, one case of the 150 disc 3 minutes, and one case of the 300 disc
over 10 minutes. Each job prints its progress to `run.log`, so a slow one can be seen and
stopped. The results of the cases it has finished are kept.

!!! danger "A new results directory for every build"
    The script skips a job whose directory exists, finished or not. Delete a killed job's directory to
    run it again. Do not mix builds in one directory.

### 4a. Run from a shell

Pin to one physical core, inside `tmux` or `nohup` so that it survives logout:

```sh
nproc; taskset -cp $$               # the CPUs you are allowed to use
CPU=2                               # choose one of them
nohup taskset -c $CPU bash "$RESULTS/run_hillslope_benchmark.sh" all > "$RESULTS/all.log" 2>&1 &
```

Use an otherwise idle machine: other processes, including other benchmark jobs, share memory
bandwidth, cache and turbo headroom. To watch it:

```sh
cat "$RESULTS/all.log"; tail -n 3 "$RESULTS"/*_n*/run.log
```

### 4b. Run under Slurm

Submit an array. `%1` runs one job at a time, so jobs do not compete.
Save as `$RESULTS/hillslope_benchmark.sbatch`:

```bash
#!/bin/bash
#SBATCH --job-name=hillslope-bench
#SBATCH --array=0-8%1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --mem=8G
#SBATCH --time=06:00:00
# Activate whatever environment you built in here (modules, conda).
srun --cpu-bind=cores bash "$RESULTS/run_hillslope_benchmark.sh" "$SLURM_ARRAY_TASK_ID"
```

```sh
cd "$RESULTS" && sbatch --export=ALL,LSDTT3,RESULTS hillslope_benchmark.sbatch
```

Keep all jobs on the same node type (`--constraint` or `--nodelist`), or times are not comparable.

### 5. Check the results

```sh
cd "$RESULTS"
grep -L '^0$' *_n*/exit_code                     # failed jobs: should print nothing
ls -d *_n* | wc -l; ls *_n*/exit_code | wc -l    # both should be 9
grep -h "FAIL" *_n*/run.log *_n*/hb_references.csv   # failed checks: should print nothing
grep -h "^cpu\|^elapsed" *_n*/hb_manifest.txt
for k in runs references time_to_error; do       # one table per kind
    awk 'FNR==1 && NR!=1 {next} {print}' *_n*/hb_$k.csv > all_$k.csv
done
```

`FAILED_TO_RUN` in the references means that Q-imp had no converged answer for that case: a slope reached
S_c, or its reference took too long. That is a result, not an error, and the case then has no Q-imp times.
(The `grep` above finds it too.)

### 6. Plot the results

The plot script is `examples/hillslope_benchmark.py` in
[lsdviztools3](https://github.com/LSDtopotools/lsdviztools3). It needs only NumPy,
pandas and matplotlib, so it runs on the server or on a copy of the results elsewhere:

```sh
python /path/to/lsdviztools3/examples/hillslope_benchmark.py --results "$RESULTS" --out "$RESULTS/plots"
```

| figure | shows |
|---|---|
| `time_against_error_<problem>` | time against error for each arm, by case and grid |
| `time_to_error_<problem>` | time to reach each error against grid size |
| `scaling` | time of one step against threads, if the scaling run is there |

Directories with `quick` in their name are ignored.

## Reading the results

| file | contents |
|---|---|
| `hb_runs.csv` | one row per timed run: error, time, steps, work (flux evaluations, or linear iterations) |
| `hb_time_to_error.csv` | the least time in which each arm reaches each error |
| `hb_references.csv` | the checks, and how far each method's steady state is from the analytical one |
| `hb_manifest.txt` | CPU, compiler, settings, elapsed time |

- **`flag`.** `interpolated` is a time between two settings that were run. `at_cheapest` is an upper bound: the cheapest
  setting already meets the error. `not_reached`: no setting that was run meets it.
- **Always quote the error with a ratio.** RKL2's time depends little on the error asked for, and Q-imp's falls in
  proportion to it, so their order depends on the error, the case and the grid.
- **Look at the repeats and the canary.** `canary_s` is a fixed piece of work timed through the job.
- **Errors are fractions of relief**, over the evolving cells. `rms_m` is in metres.

## Thread and grid scaling

Times one 100 yr step of RKL2, forward Euler and Q-imp on grids of 500², 1000² and 2000² cells, without measuring error. Run it
on a whole node, separately from the jobs above, with the cores you intend to use:

```sh
export OMP_PROC_BIND=close OMP_PLACES=cores
taskset -c 0-15 ./build/tests/lsdtt-hillslope-benchmark "$RESULTS/scaling" --scaling --threads 1,2,4,8,16
```

Check that the CPUs are distinct physical cores (`lscpu -e`). In Q-imp the matrix assembly is threaded, and Eigen threads the matrix products of BiCGSTAB;
the rest of that solver is serial.

## Related verification drivers

These use the same Perron fixtures and check accuracy and robustness rather than
speed. They also run the modular implicit solver of
[Ren et al. (2026)](#references), hence `perron-ren` in their names. They are not needed for the benchmark above.

`lsdtt-perron-p7` is the earlier benchmark of the Newton, explicit finite-volume and Picard solvers
against each other (`--help` lists its options). It takes most of a day and is not part of this one.

| target (in `build/tests/`) | measures | arguments |
|---|---|---|
| `lsdtt-perron-ren-p1-p2` | equilibrium against the analytical solutions | `<out_dir> [p1\|p2\|all]` |
| `lsdtt-perron-ren-p3` | equilibrium timestep independence | `<out.csv>` |
| `lsdtt-perron-ren-p4` | transient timestep convergence | `<out.csv> [full-p2]` (`full-p2` takes hours) |
| `lsdtt-perron-ren-p5` | stability and robustness envelope | `<out.csv>` |
| `lsdtt-perron-ren-p6` | spatial refinement and anisotropy | `<out.csv>` |

## Fluvial algorithms

There is no fluvial benchmark suite yet. When one is written it belongs on this
page.

## References

- Perron, J. T. (2011). Numerical methods for nonlinear hillslope transport laws.
  *Journal of Geophysical Research*, 116, F02021.
  [doi:10.1029/2010JF001801](https://doi.org/10.1029/2010JF001801). Source of the
  benchmark problems and analytical solutions, and of the Q-imp solver.
- Ren, Y., Zhang, Y., Yuan, X., Pan, B., Zhang, Q., & Geng, H. (2026). A modular
  implicit numerical method for hillslope sediment transport laws. *Journal of
  Geophysical Research: Earth Surface*, 131, e2025JF008675.
  [doi:10.1029/2025JF008675](https://doi.org/10.1029/2025JF008675). Also uses the
  Perron test. Its solver is run only by the related verification drivers.
