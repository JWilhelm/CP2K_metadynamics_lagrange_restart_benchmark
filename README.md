# CP2K: the restart of metadynamics with extended Lagrangian does not continue the run

## What is wrong

Metadynamics with `&METADYN` / `LAGRANGE T` gives every collective variable s(R) of the atoms an extended variable
s₀ with its own mass and velocity. s₀ is tied to s(R) by the spring λ(s − s₀)²/2; the hills and the walls act on
s₀. In every MD step CP2K (`metadyn_forces` in `src/metadynamics.F`)

1. computes s(R) at the new positions, the hills and walls at s₀ and the spring force λ(s − s₀), which is added to
   the forces on the atoms,
2. updates the velocity of s₀ with these forces and then s₀ itself by one time step.

The restart file is written at the end of the step. It holds the positions of that step and s₀ and its velocity
**after** the update of point 2 (`EXT_LAGRANGE_SS0`, `EXT_LAGRANGE_VVP`).

A run continued with `EXT_RESTART` starts with a force calculation at the positions of the restart file and calls
the same routine. With the current CP2K master this call

- computes the spring force on the atoms with the s₀ of the *next* step,
- updates the velocity of s₀ and s₀ a second time at the same positions.

The restarted run therefore leaves the trajectory of the run without interruption in its first step: atoms, s₀, hills
positions and the conserved quantity all differ. No warning is printed. Metadynamics without `LAGRANGE` (also
well-tempered) is not affected, its restart reproduces the continuous run to all printed digits.

A second, smaller error of the same restart: the average temperature of the extended variables, printed in the output
as `COLVARS INSTANTANEOUS/AVERAGE TEMPERATURE`, loses the steps before the restart, because `EXT_RESTART` does not copy
`COLVAR_AVG_TEMPERATURE_RESTART` from the restart file, and the temperature of the restart step would be counted twice.

## The fix

- `metadyn_forces`: when s₀ and its velocity are given in the input of an MD run (from a restart file), the first call
  takes s₀ back by one step (s₀ − Δt · velocity). Spring force, hills and walls are then those of the restart step.
  The velocity is not changed again in this call (no force update, no rescaling to the temperature, no reflection at
  a wall); s₀ is advanced by one step as always and has the value of the restart file again.
- `metadyn_write_colvar`: the average temperature read from a restart file already contains the restart step and
  is not updated in the first call of an MD run.
- `handle_ext_restart` (`src/input_cp2k_check.F`): `COLVAR_AVG_TEMPERATURE_RESTART` is copied from the restart file,
  together with the number of metadynamics steps it belongs to.

The format of the restart file is unchanged. A restart file written by the current CP2K master is continued correctly
by the fixed version (tested, see below).

## The test

Every test case is run twice (all inputs are in `inputs/<case>/`, the runs of a folder in the order of `order.txt`):

- `continuous/full.inp`: N MD steps in one run. Step N of this run is the reference.
- `restarted/part1.inp`: the first R steps; `restarted/part2.inp`: `EXT_RESTART` from the restart file of part 1,
  N − R more steps.

The restarted run "agrees" when every printed number of step N agrees with the continuous run within two units of its
last printed digit: kinetic energy, potential energy and conserved quantity of the `.ener` file (9 decimals, Hartree),
all columns of the last line of the metadynamics log (`-COLVAR.metadynLog`: s₀, s, the forces on s₀, its velocity and
energies) and, with `LAGRANGE`, the last line `COLVARS INSTANTANEOUS/AVERAGE TEMPERATURE` of the output. One
exception, set after the first runs with the fix and written down in `make_table.py`: the last column of the
metadynamics log, the temperature of s₀ printed with 11 digits, is compared to 1e-6 K, because the GFN1-xTB runs are
not reproduced to more digits by a restart also without `LAGRANGE` (with two units of the last digit the two xTB
cases with `LAGRANGE` would count as different by 3e-8 K).

The list of test cases is written by `make_inputs.py` (`cases.txt`); no case was ever taken out. 80 cases were fixed
before the first run. Added later, each time for all builds: restarts exactly at the step where a reflective wall
acts (8 cases) and the Langevin thermostat on s₀ (2 cases), after the first runs of the current CP2K master; three
collective variables, a restart after step 1, a reflective wall together with `TEMP_TOL`, two restarts in a row, the
restart file itself as input, and `ENSEMBLE REFTRAJ` (12 cases), after a review of the fix.

System: 32 flexible water molecules in a cubic box of 9.865 Å, time step 0.5 fs, 300 K; with a force field
(FIST; N = 40) and with GFN1-xTB (Quickstep; N = 20, EPS_SCF 1e-10). Hills of 0.001 Hartree every 5 steps unless said
otherwise. Every case with 1 and with 2 MPI ranks.

**72 cases with `LAGRANGE T`** (36 set-ups, each with 1 and 2 MPI ranks):

- one collective variable: distance O1–O4, coordination number of O1 with all H, angle O1–O4–O7, torsion
  O1–O4–O7–O10 (a periodic variable); two variables: distance + angle, distance + coordination; three variables:
  distance + angle + torsion;
- restart step R = 20 (a step at which a hill is added) for all; for the distance also R = 1, 7 and 33 (no hill),
  10 (hill), 11 and 21 (one step after a hill); for distance + angle also R = 10 and 11;
- hills: every 5 steps; every 30 steps (no hill before the restart); no hills at all (`DO_HILLS F`); `SLOW_GROWTH`;
  hills placed by `MIN_DISP`;
- walls on the distance: quadratic, quartic, Gaussian, reflective; the reflective wall also with a restart at the step
  where it turns the atoms back (R = 18) and where it turns s₀ back (R = 19), and together with `TEMP_TOL` (R = 21);
- temperature of the extended variables rescaled (`TEMPERATURE 300`, `TEMP_TOL 20`), one and two variables, R = 20
  and 11;
- MD ensembles NVE, NVT (Nose-Hoover), NPT_I and LANGEVIN (for the atoms);
- multiple walkers: walker 1 of 2 (walker 2 has run its 40 steps before, its hills are read from its files);
- two restarts in a row (after step 10 and after step 20);
- the restart file of part 1 used directly as the input of part 2 (no `EXT_RESTART`);
- GFN1-xTB with the distance.

**26 controls without `LAGRANGE`** (13 set-ups, each with 1 and 2 MPI ranks): distance (R = 20 and 11), distance + angle,
well-tempered, quadratic wall, reflective wall (R = 20, 23 = the step of the reflection, 24), NVT, NPT_I, LANGEVIN
ensemble, two walkers, GFN1-xTB.

**Counted on their own:** `LAGRANGE T` with `LANGEVIN T` on s₀ (2 cases) and `LAGRANGE T` with `ENSEMBLE REFTRAJ`
(2 cases); the fix does not change these runs, see below.

Well-tempered metadynamics cannot be combined with `LAGRANGE` (CP2K stops with "Well-Tempered metadynamics not
possible with extended-lagrangian formulation"), so there is no such case.

## Result

| group | current CP2K master | with the fix | with the fix, restart file written by the current CP2K master (1 MPI rank only) |
|---|---|---|---|
| `LAGRANGE T` | differs in **72 of 72** | differs in **2 of 72** | differs in 1 of 36 |
| control without `LAGRANGE` | differs in 2 of 26 | differs in 2 of 26 | differs in 1 of 13 |
| `LAGRANGE T` with `LANGEVIN T` (counted on its own) | differs in 2 of 2 | differs in 2 of 2 | differs in 1 of 1 |
| `LAGRANGE T` with `ENSEMBLE REFTRAJ` (counted on its own) | differs in 2 of 2 | differs in 2 of 2 | differs in 1 of 1 |

- Current CP2K master: every restart with `LAGRANGE T` differs from the continuous run. At the last step the
  conserved quantity is off by 0.0004 to 1.1 meV (median 0.34 meV), and the metadynamics log and the temperature of
  the extended variables differ in all 72 cases.
- With the fix 70 of the 72 cases agree: all printed digits in the 68 force-field cases; in the two GFN1-xTB cases the
  conserved quantity agrees to 1e-9 Hartree and the temperature of s₀ to 3e-8 K (the xTB control without `LAGRANGE`
  shows the same size of difference in the temperature of the atoms).
- The 2 cases that still differ (`fist_lagrange_distance_wall_reflective_restart18_n1`, `..._n2`) restart exactly at
  the step in which the reflective wall turns the atoms back. This restart differs in the same way without `LAGRANGE`
  (control `fist_plain_distance_wall_reflective_restart23_n1`, `..._n2`, before and after the fix): see "Not solved".
  A restart one step later, or at the step where the wall turns s₀ back (R = 19), agrees.
- The continuous runs are the same with both builds in all 102 cases (`.ener` and metadynamics log identical), so
  runs without restart are not changed by the fix.
- A restart file written by the current CP2K master and continued with the fixed build gives the same result as a
  restart file written by the fixed build.

The table of all test cases is `table_all_cases.md` (made by `make_table.py` from `outputs/`).

Example (`fist_lagrange_distance_restart20_n1`), values at step 40:

| | conserved quantity (Hartree) | s₀ (bohr) | average temperature of s₀ (K) |
|---|---|---|---|
| one run of 40 steps (reference) | −0.332954502 | 9.29559540 | 366.21 |
| 20 steps + restart + 20 steps, current CP2K master | −0.332967756 | 9.29768772 | 247.88 |
| 20 steps + restart + 20 steps, with the fix | −0.332954502 | 9.29559540 | 366.21 |

### Not solved: restart at the step of a reflection by a reflective wall

When the collective variable is beyond a reflective wall and the atoms move outwards, CP2K turns the velocities of the
atoms back and removes the force along the collective variable for this step. A restart file written in exactly this
step holds the turned velocities; the restarted run computes the force again, sees atoms that already move inwards
and does not remove the force. The first half step of the restarted run then uses another force than the continuous
run. This happens with and without `LAGRANGE` (4 cases of the table, same before and after the fix); it is not part
of this fix.

### Not changed: Langevin thermostat on the extended variables (`LANGEVIN T`)

The two cases of the group "LAGRANGE with LANGEVIN" differ from the continuous run before and after the fix. With
`LANGEVIN T` the extended variables are moved by another integrator, which the fix does not touch, and the state of
the random number generator of this thermostat is not written to the restart file: the restarted run draws other
random numbers than the continuous run.

### Not changed: `ENSEMBLE REFTRAJ`

A REFTRAJ run has no force calculation at its start; a restarted run begins with the frame after the restart
(`FIRST_SNAPSHOT 21` in `part2.inp`), where s₀ of the restart file is the right value. The fix leaves these runs as
they are: `.ener` file and metadynamics log of the restarted runs are identical with both builds. They differ from
the continuous run before and after the fix (the first frame of a restarted run adds no hill and is not counted as a
metadynamics step). Only the printed average temperature of s₀ changes with the fix, because `EXT_RESTART` now
copies it from the restart file (continuous 220.94 K; restarted 109.77 K with the current CP2K master, 220.37 K with
the fix).

### Limit of the fix

s₀ of the restart step is computed from the restart file with the time step of the continued run. If the time step is
changed at the restart, this s₀ is off by (old − new time step) · velocity for the first force calculation.

## How to rerun

```
python3 make_inputs.py                       # writes inputs/ and cases.txt
export CP2K_DATA_DIR=<cp2k tree>/data        # and the MPI environment of the binaries
./run_all.sh outputs/current_master <cp2k.psmp of the current CP2K master>
./run_all.sh outputs/fix <cp2k.psmp with the fix>
./run_all.sh outputs/fix_restart_file_from_current_master <cp2k.psmp with the fix> <cp2k.psmp of the current CP2K master> 1
python3 make_table.py                        # writes table_all_cases.md
```

`run_all.sh` uses 6 cores (6 one-rank cases or 3 two-rank cases at a time); all runs of one build take about 5
minutes. `outputs/` holds the `.ener` files, the metadynamics logs and the CP2K outputs (compressed, `.out.gz`; folder
and user names replaced by `<work>`, `<user>`, `<host>`); restart files are not kept.

One run of the fixed build (`fist_lagrange_distance_wall_quadratic_restart20_n2`, part 2) did not start: both MPI
ranks waited in the broadcast of the input file (shared-memory transport of OpenMPI). It was stopped and run again;
no case was left out.

## Versions

- current CP2K master: commit a959cb8435a57cd933224d723919b4f541d5311a (22 Dec 2026), `cp2k.psmp`, GCC 14.3,
  OpenMPI 5.0.8, login node of a cluster.
- fix: one commit on top of this commit.
