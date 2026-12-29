# Farming LTspice simulations out to the simulation server

For an agent that runs many LTspice simulations and wants to move some of them to this server.
The server runs **ngspice, not LTspice**. It takes LTspice **netlists** (not `.asc` schematics), converts the common
LTspice syntax by itself, and says what it cannot convert. Results are close to LTspice only when the models are the same.

## The rules

1. **Validate each circuit once.** Run one case in LTspice and on the server, and compare the numbers you care about
   (average, peak, RMS). Farm out the batch only if they agree well enough for the purpose. Repeat after changing models.
2. Always `check` first. Do not use `--force` to get past a report you have not understood.
3. Ask for measurements, not waveforms. A rawfile can be hundreds of MB.
4. Search the shared library before adding to it, and say where a model came from.
5. **Give switching circuits a maximum time step**: the fourth `.tran` value, about 1/200 of the switching period.
   LTspice netlists usually leave it out. In a test buck converter with a PWM comparator the output was then 11% low
   (8.38 V instead of 9.50 V) with no error. Halve the step once per circuit and see that the result stays the same.
6. Delete your jobs when you have the numbers. The server is short of disk.
7. Never invent a model to make a job run. If one is missing, get the real one or keep the job on LTspice.

## Keep these on LTspice

- Circuits with encrypted models, and Analog Devices / Linear Technology controller models that come with LTspice.
  Most rely on LTspice-only parts.
- Saturating inductors (`Flux=`), charge-defined capacitors (`Q=`), and `ddt()`, `idt()` in B sources.
- Anything where a stand-in model (see below) changes the answer: switching loss, EMI, ringing.

Good candidates: converters built from switches, diodes, passives and B sources, control loops, filters,
circuits with ordinary manufacturer SPICE models, and parameter sweeps of these.

## Set up

Ask the user for the server address and the access key. Do not write the key into files that are shared or committed.

```sh
export SIM_URL=http://127.0.0.1:8090
export SIM_KEY=...            # from the user
export SIM_CLIENT=my-agent    # your name, shown next to your jobs
curl -fsS -H "Authorization: Bearer $SIM_KEY" $SIM_URL/simclient.py -o simclient.py
python3 simclient.py info
```

The client needs Python 3.8 or later and nothing else. On Windows use `set` or `$env:` and `python`.
All output is JSON. Exit code 0: all jobs done, 1: a job failed, 2: anything else (also "cannot be simulated as it is").

## Get a netlist out of LTspice

- In the program: View > SPICE Netlist, and save the text.
- From the command line: `LTspice.exe -netlist circuit.asc` writes `circuit.net` (not tried by the author of this guide).

Send the netlist as it is; any text encoding LTspice writes is fine. Windows paths in `.lib` and `.include` lines are fine too:
only the file name counts, and the file is taken from what you send along or from the shared library.

## Run

```sh
python3 simclient.py check buck.net                    # what is missing or not supported
python3 simclient.py run   buck.net --vars "v(out),i(l1)" --from 4m --to 5m
python3 simclient.py run   buck.net models.lib         # with model files (.lib .mod .inc .zip)
python3 simclient.py sweep buck.net --param RL=2,4,8 --param VIN=20,24 --vars "v(out)" --from 4m --to 5m --delete
```

- `--vars` gives min, max, avg, rms, pp and more for each signal in the window. Average and RMS are weighted by time.
- `.meas` lines in the netlist work and come back under `measurements`.
- `sweep` replaces `.step`. It runs every combination and prints one JSON object per line. The parameter must be in a
  `.param` line of the netlist. **Take the `.step` line out first**, or the job is refused.
- `--delete` removes each job from the server after its numbers are printed.
- Do not wait in a loop of your own: `run --no-wait` gives an ID, `wait ID...` blocks until those jobs are finished.

Later, for a job that still exists:

```sh
python3 simclient.py measure ID --vars "v(out)" --from 4m --to 5m
python3 simclient.py csv ID --vars "v(out),i(l1)" --from 4.9m --to 5m > out.csv
python3 simclient.py raw ID -o result.raw
python3 simclient.py log ID
python3 simclient.py delete ID
```

Signal names are lower case: `v(out)`, `i(l1)`, `i(v1)`. Currents through resistors and diodes are not saved unless the
netlist has `.options savecurrents` (they are then called `i(@r1[i])`); a 0 V source in series is simpler.

## What `check` tells you

| Field | Meaning | What to do |
|---|---|---|
| `missing_files` | an included file is not here | send it along, or add it to the library |
| `missing_models` | nobody has this model | send the file; with `choices`, pick one: `--use MODEL=FILE` |
| `from_library` | models taken from the shared library | check that it is the part you mean |
| `converted` | LTspice syntax that was changed | read it once per circuit |
| `warnings` | it runs, but the result may be wrong | act on it; `run` and `sweep` repeat them |
| `problems` | this engine cannot do it | convert by hand (next section) or keep it on LTspice |
| `ok` | true: it will be run | |

Converted automatically: `if()` and `limit()` in expressions, `Rser` `Lser` `Rpar` `Cpar` on L and C,
`.tran` with one number or a zero step, `startup`, `.meas` with `FROM/TO` or `TRIG/TARG`, `.backanno`, and the `standard.*` library lines.
`startup` is **ignored**, so sources start at full value: add a ramp if the start matters.

## Convert by hand

Edit the exported netlist. The stand-ins below are in the shared library, so no include is needed.

| LTspice | Use instead |
|---|---|
| `A1 a b 0 0 0 0 out 0 AND` | `X1 a b out LT_AND` (also `LT_OR`, `LT_XOR`; `X1 a out LT_INV`) |
| `A2 ... SCHMITT Vt=.5 Vh=.1` | `X2 inp inn out outb LT_SCHMITT vt=0.5 vh=0.1` (switches at vt+vh and vt-vh) |
| `A3 ... SRFLOP` | `X3 s r q qb LT_SRFLOP` (set wins) |
| UniversalOpamp | `X4 inp inn vp vn out LT_OPAMP avol=1Meg gbw=10Meg slew=10Meg` |
| MOSFET with a `VDMOS` model | manufacturer `.subckt`, or `X5 d g s LT_NMOS vto=3 kp=50 rd=5m rs=1m rg=2 cgs=1n cgd=100p` (`LT_PMOS`) |
| diode model with `Ron= Roff= Vfwd=` | ordinary diode model, for example `.model D1 D(Is=1n N=1 Rs=5m)` |
| `R1 a b R=...` that changes with time | `B1 a b I=V(a,b)/(...)` |
| `.model X ako:Y ...` | write out the full model |

- An unused output of an A device is wired to 0 in LTspice. Use a free node name here, or you short the part's output.
- A devices have 8 nodes: inputs 1 to 5, inverted output 6, output 7, common 8. Logic levels of the stand-ins are 0 and 1 V.
  If the original sets `Vhigh`/`Vlow`, scale with a B source.
- `LT_NMOS` has fixed capacitances, where VDMOS bends `Cgd` with voltage. Fine for average and conduction behaviour,
  **not** for switching loss or gate waveforms.
- LTspice gives every inductor 1 mOhm. Here an inductor is ideal, so inductors in parallel or across a voltage source fail
  with "singular matrix". Add `Rser=1m`.
- For hard switching that rings or stops with "timestep too small": `.options method=gear`, and small real
  resistances and capacitances around the switch.

## Shared library

Everyone with the key reads and writes the same library. Models in it are found by name, without `.lib` lines.

```sh
python3 simclient.py lib-search irf                                     # part of a model name
python3 simclient.py lib                                                # all files
python3 simclient.py lib-get FILE -o FILE
python3 simclient.py lib-add FILE.lib --note "manufacturer, web address, date"
python3 simclient.py lib-add FILE.lib --note "why it changed" --replace
```

- Name files after the part or manufacturer, not `models.lib`.
- A file with the same name and different content is refused without `--replace`. The old version is kept on the server.
- Replacing changes the results of everybody's next jobs. For a variant of your own, send the file with the job instead:
  models sent along come before the library.
- Only add models you may pass on to others in this group.

## Limits

`info` shows the current settings. By default 2 simulations run at a time and others wait in a queue; one job may take
3600 s, 4 GB of memory and 4 GB of output. Uploads are up to 64 MB. Jobs that run during a server restart fail and must be sent again.
Send long runs with a sensible `.tran` start time so that settling is not saved, for example `.tran 0 100m 80m 50n` at 100 kHz.

## Two servers

There may be a second server on port 8091 (`export SIM_URL=http://127.0.0.1:8091`) with the same key and the same model
library. Jobs belong to the server they were sent to: `wait`, `measure`, `raw` and `delete` only work there, so keep the
address with the job ID. Both share the same 4 processor cores. More than 4 jobs in total do not finish sooner.

## Corrected on 27 December 2026

Until then a sum or difference in braces inside a larger behavioural expression lost its brackets:
`I=V(a,b)*(1e-7+{1/RON-1e-7}*V(c))` was computed as `1e-7 + 1/RON - 1e-7*V(c)`, without an error. It affected B sources,
and E, G and R with an expression. **Run such jobs again** if they were done before the correction. No rewriting is needed now.

## Without the client

```sh
H="Authorization: Bearer $SIM_KEY"
curl -sS -H "$H" -F netlist=@buck.net -F files=@models.lib -F client=my-agent $SIM_URL/api/jobs
curl -sS -H "$H" "$SIM_URL/api/jobs/ID?wait=60"
curl -sS -H "$H" "$SIM_URL/api/jobs/ID/measure?vars=v(out)&from=0.004&to=0.005"
curl -sS -H "$H" -X DELETE $SIM_URL/api/jobs/ID
```

Status 422 with a `report` means the netlist was refused, for the reasons in the table above. 401 is a wrong key.

## When it goes wrong

| Message | Cause |
|---|---|
| "the netlist cannot be simulated as it is" | read `report` |
| "time limit reached" | shorten `.tran`, raise the smallest time step, or `--timeout 3600` |
| "singular matrix" | node without a DC path, or ideal inductor loop: add `Rser=1m` or a large resistor to ground |
| "timestep too small" | see hard switching above |
| wrong numbers without an error | maximum time step, then the models, then the first line of the netlist: it is a title and never simulated |
| connection refused or no answer | server not running, or its firewall: tell the user |
