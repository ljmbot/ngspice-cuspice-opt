# Engine optimisation (measured on a switching-converter reference deck)

Date: 2026-12-25. Machine: i7-3770K (4 cores / 8 threads, AVX, no AVX2), gcc 13.3.
Everything below was measured on one pinned core. The GPU was not used.

## Result

| run | original engine | optimised engine | speedup |
|---|---|---|---|
| full deck, `.tran 0.5u 0.60` | 1095.36 s | 285.04 s | 3.84x |
| 30 ms with load step (`runs/t30ld_*`) | 29.35 s | 7.47 s | 3.93x |
| 30 ms (`runs/t30ms_*`) | 16.12 s | 4.02 s | 4.01x |

- Per Newton iteration: 42.1 us before, 11.6 us after (user time, 24,189,367 iterations).
- The rawfile of the full run is bit-for-bit identical to the one of the original
  engine (6,126,964 points x 43 variables, 2,107,676,714 bytes), and the iteration
  and timepoint counts are the same (8,694,892 timepoints, 2,567,928 rejected).
- The full run was timed while a compile job ran on the other cores, so it is a
  slightly pessimistic number.

"Original engine" is the development head `...` (branch
`CUSPICE+6-untested` @3b9f40a plus its uncommitted changes), CPU build, Sparse 1.3,
`-O2`. It is the commit just before the optimisation series here and the binary `bin/ngspice-ref`.

The deck (the reference deck (netlist + model library, not included in this repo)) was no longer on
disk. It was reconstructed from the session records of the earlier investigation
(`...`, scripts in `recover/`). With the original engine it produces
the 6,126,964 output points that `...` reports for
the original deck.

## Where things are

- Source: `...`, branch `boost-opt`, head of this branch.
  `...` has not been touched.
- Final binary: `...` (profile-guided build,
  same file as `build-pgo2/src/ngspice`).
- Plain `-O2` build of the same source: `build-opt-cpu/src/ngspice` (about 4% slower).
- Reference binary: `bin/ngspice-ref`. Reference outputs: `runs/*_ref/out.raw`.
- KLU variant: `build-opt-klu/src/ngspice`. CUDA variant (compiled, never run):
  `build-opt-cuda/src/ngspice`.

Run it like the original: `...`.

The first run of a new circuit compiles the B-source expressions with the system C
compiler (`cc`, about a second) and caches the result in `...`.
Without a compiler it falls back to the built-in virtual machine (slower, same results).

### Building

```
cd <repo-root>
./tools/build.sh build-opt-cpu --disable-debug          # plain build
./tools/build-pgo.sh build-pgo --disable-debug          # profile-guided build
```

`build-pgo.sh` builds with instrumentation, trains on the two 30 ms reference decks and
on the regression decks, and builds again with the profile. Rerun it after every
source change. Never run plain `make` in a build directory (the default CFLAGS of the
Makefile strip the binary and drop `-O2 -g`); use `tools/build.sh`.

## What was changed

Timings of the 30 ms load-step deck with the binary of each stage (`bin/`):

| stage | commits | time | speedup |
|---|---|---|---|
| original | (pre-optimisation commit) | 29.35 s | 1.00 |
| per-iteration overhead removed, B-source expressions compiled (VM, then native code) | (see git log) | 12.77 s | 2.30 |
| Sparse: value pool, flat in-place factor and solve | (see git log) | 10.58 s | 2.77 |
| B sources: compact records, results reused for identical inputs | (see git log) | 9.94 s | 2.95 |
| resistors: compact records | (see git log) | 9.78 s | 3.00 |
| convergence test and truncation error | (see git log) | 8.87 s | 3.31 |
| frontend per-timepoint work, ASRC convergence test, diode sidewall, dispatch | (see git log) | 7.96 s | 3.69 |
| charge integration inline, capacitor loop | (see git log) | 7.79 s | 3.77 |
| profile-guided build | (tools/build-pgo.sh) | 7.47 s | 3.93 |

In words:

1. The original spent half its time interpreting the parse trees of the 66 B sources
   and a tenth in a `getrusage` system call per load. The expressions are now compiled
   to straight-line programs and then to native code; timing syscalls, allocations and
   a redundant second evaluation per iteration are gone.
2. The Sparse factorisation and solve replay a recorded operation sequence on a
   contiguous pool of matrix values instead of chasing element pointers.
3. B sources and resistors are loaded from compact per-instance records. A B source
   whose inputs are bit-identical to the last evaluation reuses the last result (69%
   of the evaluations on this deck).
4. The node convergence test uses a table of node types; the truncation error of
   capacitors, inductors, diodes, MOSFETs and the BJT is computed two charges at a time.
5. Small things: no more allocations per timepoint in the frontend, the progress
   display asks the clock less often, the diode sidewall capacitance is skipped when
   it is zero, the integration formula is inline in the device loads.

Every step performs the same floating point operations on the same operands in the
same order as the original. That is why the output is bit-identical and not merely
"within tolerance".

## Switches

All new paths are on by default. Each one can be turned off, and each one has a
self-check mode which runs the original code next to the new code and aborts on the
first differing bit.

| variable | values |
|---|---|
| `NGSPICE_PTCOMP` | `off`, `vm`, `check`, `jit` (default) |
| `NGSPICE_SPFLAT` | `0`/`off`, `check` |
| `NGSPICE_ASRC_FLAT` | `0`/`off`, `nomemo`, `check` |
| `NGSPICE_RES_FLAT` | `0`/`off`, `check` |
| `NGSPICE_TERR` | `0`/`off`, `check` |

## Validation

- Full deck: rawfile bit-identical to the reference (see above).
- Three shorter decks (2 ms, 30 ms, 30 ms with load step): bit-identical after every
  commit and for the final binary (`tools/rawcmp`).
- Regression decks of the source tree (`tests/`, 107 decks), final binary against the
  reference binary, stdout and stderr compared: 107 identical, both in normal mode and
  with all self-check modes on (`tools/regress.py`).
- Example decks (`examples/`, 299 decks, 120 s limit per deck), same comparison: 277
  identical, 9 give different numbers from run to run with the reference binary itself
  (Monte Carlo and similar), 13 hit the time limit and were not compared. Same outcome
  in normal mode and with all self-check modes on. Reports: `notes/regress/`.
- KLU variant at the final source: bit-identical to the KLU reference on the load-step
  deck, 12.19 s against 31.37 s.
- CUDA variant at the final source: compiles and links (sm_86), contains the GPU
  kernels and the new code. Not run.

## Things that were tried and did not pay

All measured on this machine, all bit-identical, all dropped.

Measured against the final source:

- Machine code generated at run time for the factorisation and solve (one instruction
  sequence per operation, no loops): 61 KB of code, about 7% slower in total. The
  processor cannot fetch that much straight-line code as fast as it can run the small
  replay loop.
- Software prefetch of the next device instance in the load loops; allocating the
  instances of a device type contiguously: no measurable change.
- `-O3` together with the profile: within noise of `-O2` with the profile.
- KLU instead of Sparse: slower on this 262 x 262 matrix (12.2 s against 7.8 s on the
  load-step deck).

Measured at earlier stages of the work and not repeated:

- A branch-free variant of the solver; partial refactorisation (would cover about a
  third of the factor work); caching diode evaluations (their inputs rarely repeat).
- `-O3` and `-march=native` without profile: within noise of `-O2`.
- Gear order above 2: the deck already uses `method=gear`; this ngspice never goes
  above order 2, so `maxord` has no effect.

## CUDA

Not benchmarked: the GPU was not available. What is known:

- After the optimisation one complete Newton iteration (all device evaluations, the
  factorisation, the solve, the convergence test) takes 11.6 us on the CPU. The matrix
  has 262 unknowns and 867 elements.
- The earlier investigation on this machine (`...`,
  `cuda_engine_offload_plan.md`, `WP_H_VERDICT.md`; the card was an RTX 2080 then, it
  is an RTX 3060 now) measured the CUDA engine at 9.51 s
  for 68,540 iterations, 139 us per iteration, with about 9 kernel launches, 5
  host/device copies and one blocking synchronisation per iteration; a single kernel
  launch at 2.7 us; KLU refactor and solve at 17 us against 130 us to 27 ms for the
  GPU solvers.
- So one kernel launch plus one copy back already costs about as much as the whole
  CPU iteration now, and the existing CUDA path is roughly ten times slower per
  iteration than the optimised CPU path. CUSPICE only has GPU kernels for R, C, L,
  mutual L, V, I and BSIM4; the devices that dominate here (B sources, diodes, level 1
  MOSFETs, switches, the BJT) and the solver stay on the host in any case.
- The GPU starts to pay for circuits with tens of thousands of identical devices, or
  for many independent simulations run side by side (parameter sweeps, Monte Carlo).
  This deck is neither.

To put a measured number next to this, the CUDA variant (`build-opt-cuda`) needs to be
run on the GPU against `bin/ngspice-opt` on one of the 30 ms decks.

## What is left

Profile of the final plain build (share of run time): factorisation 16%, solve 14%,
diodes 12%, B sources 11%, MOSFETs 7%, resistors 4%, truncation error 4%, capacitors
3%, BJT 3%, switches 3%.

- The solver is one third of the time. Two thirds of its instructions are loop
  bookkeeping. Trimming the replay loops (merging the permutation copies into the
  solve, special-casing steps without operations) could give 2 to 4%.
- More cores do not help a single run: one iteration is 11 us of work, far below the
  cost of handing work to another thread. Several runs (a sweep) can use the four
  cores side by side.
- Larger gains need changes that alter the results within tolerance: device bypass,
  looser `reltol`/`trtol`, a larger maximum step than the 0.5 us of the `.tran` line.
  These are deck decisions, not engine work, and were not touched.

## Tools

- `tools/build.sh <builddir> [configure args]`, `tools/build-pgo.sh <builddir> [configure args]`
- `tools/mkrun.sh <rundir> <T_STOP>`, `tools/runit.sh <rundir> <binary> <cpu>`
- `tools/rawcmp a.raw b.raw` (bit-for-bit comparison of binary rawfiles)
- `tools/ab.sh <rundir> <reps> <cpu> [ENV=v,..:]binary ...` (interleaved timing)
- `tools/regress.py <ref> <new> <workdir> [--jobs N] [--timeout S] [--env K=V] [--examples]`
- `tools/libsprof.so`, `tools/sprof_report.py`, `tools/sprof_lines.py` (sampling profiler)

## Correction of 2026-12-27 (also wrong in the original engine)

`{expr}` inside a larger B source expression lost its brackets: `a*{b-c}` was `a*b-c`. Fixed in `inp_modify_exp`
(`src/frontend/inpcom.c`), together with the closing brace of E/G TABLE expressions. `bin/ngspice-ref` still has the
fault. Test: `python3 tools/brace-test.py bin/ngspice-opt` (29 cases against hand-calculated values).
