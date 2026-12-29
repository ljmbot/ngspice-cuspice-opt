# Baseline (unmodified engine, the pre-optimisation commit, Sparse 1.3, -O2 -g)

Full deck (.tran 0.5u 0.60 0 0.5u), pinned to one core, 2026-12-25:

| run | wall s | user s | sys s |
|---|---|---|---|
| full_ref (cpu 3) | 1095.36 | 1019.38 | 74.30 |
| full_ref_prof (cpu 2, SIGPROF sampler 500 Hz) | 1100.01 | 1021.37 | 77.18 |

Both runs produce bit-identical rawfiles (6,126,964 points x 43 vars, 2,107,676,714 bytes).

Stats (rusage all):
- Total iterations 24,189,367; accepted points 6,126,964; rejected 2,567,928; transient timepoints 8,694,892
- load 586.2 s, factor 98.6 s, solve 57.8 s, trunc 35.7 s, total analysis 1019.4 s
- 42.1 us user per Newton iteration (+3 us sys)

Profile (549,301 samples):
- PTeval 38.2% (incl libm), PT* helpers ~5.3%, IFeval 1.4%, ASRCload 4.1%, ASRCconvTest 0.9%  => B-source evaluation ~50%
- seconds() (getrusage syscall) 10.2%
- spFactor 8.1%, spSolve 4.2%, spClear 2.7%
- DIOload 4.0%, RESload 2.7%, CKTterr 2.5%, MOS1load 2.1%, NIconvTest 1.9%, NIintegrate 1.1%, BJTload 1.1%, CAPload 1.05%, SWload 0.9%, VSRCload 0.75%
- OUTpData ~1%, CKTtypelook 0.85%, tmalloc 0.67%
