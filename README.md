# ngspice / CUSPICE optimised

Fork of ngspice (CUSPICE+6-untested base) with CPU hot-loop optimisations
on branch `boost-opt`, plus a simulation server and build/verify tools.

The engine optimisations are bit-for-bit neutral against the pre-optimisation
build on the reference decks used for measurement: see `notes/optimisation.md`
and `notes/baseline.md`. Build with `tools/build.sh <builddir> --disable-debug`
(plain) or `tools/build-pgo.sh <builddir> --disable-debug` (profile-guided).
Never run plain `make` in a build directory.

The reference switching-converter deck used for the measurements is **not**
included in this repository. Point `tools/verify.sh` / `tools/mkrun.sh` at
your own decks via `runs/` layout and `DECK_NET` / `DECK_LIB`.

`server/` is a small HTTP simulation server (source only; it creates its
own runtime data and access token on first run — do not commit `server/data*`).

CUSPICE CUDA work: `tools/build-cuda.sh`. The GPU path is not benchmarked
in the optimisation notes.
