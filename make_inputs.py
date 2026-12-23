#!/usr/bin/env python3
"""Inputs of the restart test of metadynamics with extended Lagrangian (&METADYN LAGRANGE T).

Every test case is one MD run of NSTEPS steps ("continuous") against the same run stopped after R steps and
continued from its restart file with EXT_RESTART for the other NSTEPS - R steps ("restarted"). The reference
is the continuous run. The list of test cases below was fixed before the runs; nothing is taken out later.

Writes inputs/<case>/continuous/{order.txt,full.inp}, inputs/<case>/restarted/{order.txt,part1.inp,part2.inp},
cases.txt (name, group, MPI ranks, description).
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
FIST = open(os.path.join(HERE, "templates", "force_eval_fist_water32.inp")).read()
XTB = open(os.path.join(HERE, "templates", "force_eval_xtb_water32.inp")).read()

# collective variables of the 32 water molecules (atom 1, 4, 7, 10 = O of molecule 1, 2, 3, 4)
COLVAR = {
    "distance": "      &DISTANCE\n        ATOMS 1 4\n      &END DISTANCE\n",
    "coordination": "      &COORDINATION\n        ATOMS_FROM 1\n        KINDS_TO H\n        R_0 [angstrom] 2.0\n      &END COORDINATION\n",
    "angle": "      &ANGLE\n        ATOMS 1 4 7\n      &END ANGLE\n",
    "torsion": "      &TORSION\n        ATOMS 1 4 7 10\n      &END TORSION\n",
}
# width of the hills (SCALE) in the unit of the collective variable (bohr, 1, rad, rad)
SCALE = {"distance": 0.2, "coordination": 0.1, "angle": 0.1, "torsion": 0.1}

WALL = {  # walls on the distance O1-O4 (9.20 bohr at the start, growing)
    "quadratic": "          POSITION 9.22\n          TYPE QUADRATIC\n          &QUADRATIC\n            DIRECTION WALL_PLUS\n            K 0.1\n          &END QUADRATIC\n",
    "quartic": "          POSITION 9.22\n          TYPE QUARTIC\n          &QUARTIC\n            DIRECTION WALL_PLUS\n            K 10.0\n          &END QUARTIC\n",
    "gaussian": "          POSITION 9.26\n          TYPE GAUSSIAN\n          &GAUSSIAN\n            SIGMA 0.05\n            WW 2.0E-3\n          &END GAUSSIAN\n",
    "reflective": "          POSITION 9.24\n          TYPE REFLECTIVE\n          &REFLECTIVE\n            DIRECTION WALL_PLUS\n          &END REFLECTIVE\n",
}

ENSEMBLE = {
    "nve": "    ENSEMBLE NVE\n",
    "nvt_nose": "    ENSEMBLE NVT\n    &THERMOSTAT\n      TYPE NOSE\n      &NOSE\n        TIMECON 50.0\n      &END NOSE\n    &END THERMOSTAT\n",
    "npt_i": "    ENSEMBLE NPT_I\n    &BAROSTAT\n      PRESSURE 1.0\n      TIMECON 200.0\n    &END BAROSTAT\n"
             "    &THERMOSTAT\n      TYPE NOSE\n      &NOSE\n        TIMECON 50.0\n      &END NOSE\n    &END THERMOSTAT\n",
    "langevin_ensemble": "    ENSEMBLE LANGEVIN\n    &LANGEVIN\n      GAMMA 0.01\n    &END LANGEVIN\n",
}


def metadyn(variables, lagrange, keywords="", wall=None, walker=None):
    """&FREE_ENERGY section; keywords = extra lines of &METADYN; walker = (id, number of walkers)"""
    s = "  &FREE_ENERGY\n    &METADYN\n      WW 1.0E-3\n" + keywords
    if "DO_HILLS" not in keywords:
        s += "      DO_HILLS T\n"
    if "NT_HILLS" not in keywords:
        s += "      NT_HILLS 5\n"
    if lagrange:
        s += "      LAGRANGE T\n"
        if "TEMPERATURE" not in keywords:
            s += "      TEMPERATURE 300.0\n"
    for i, v in enumerate(variables):
        s += "      &METAVAR\n        COLVAR %d\n        SCALE %s\n" % (i + 1, SCALE[v])
        if lagrange:
            s += "        LAMBDA 0.5\n        MASS 50.0\n"
        if "LANGEVIN" in keywords:
            s += "        GAMMA 0.01\n"
        if wall and i == 0:
            s += "        &WALL\n" + WALL[wall] + "        &END WALL\n"
        s += "      &END METAVAR\n"
    if walker:
        s += ("      &MULTIPLE_WALKERS\n        NUMBER_OF_WALKERS %d\n        WALKER_ID %d\n        WALKER_COMM_FREQUENCY 1\n"
              "        &WALKERS_FILE_NAME\n" % (walker[1], walker[0]))
        s += "".join("          ./WALKER_%d.data\n" % (i + 1) for i in range(walker[1]))
        s += "        &END WALKERS_FILE_NAME\n      &END MULTIPLE_WALKERS\n"
    s += ("      &PRINT\n        &COLVAR\n          COMMON_ITERATION_LEVELS 3\n          &EACH\n            MD 1\n          &END EACH\n"
          "        &END COLVAR\n      &END PRINT\n    &END METADYN\n  &END FREE_ENERGY\n")
    return s


def cp2k_input(project, steps, free_energy, variables, ensemble="nve", force_eval=FIST, restart_from=None,
               first_frame=None, write_trajectory=False):
    """first_frame: the run follows the trajectory traj-pos-1.xyz (ENSEMBLE REFTRAJ) from this frame on"""
    s = "&GLOBAL\n  PROJECT %s\n  RUN_TYPE MD\n  PRINT_LEVEL LOW\n&END GLOBAL\n" % project
    if restart_from:
        s += "&EXT_RESTART\n  RESTART_FILE_NAME %s-1.restart\n&END EXT_RESTART\n" % restart_from
    s += "&MOTION\n" + free_energy
    if first_frame:
        md = ("    ENSEMBLE REFTRAJ\n    &REFTRAJ\n      EVAL ENERGY_FORCES\n      FIRST_SNAPSHOT %d\n"
              "      TRAJ_FILE_NAME traj-pos-1.xyz\n    &END REFTRAJ\n" % first_frame)
    else:
        md = ENSEMBLE[ensemble]
    s += "  &MD\n%s    STEPS %d\n    TEMPERATURE 300.0\n    TIMESTEP 0.5\n  &END MD\n" % (md, steps)
    s += "  &PRINT\n    &RESTART_HISTORY OFF\n    &END RESTART_HISTORY\n%s  &END PRINT\n&END MOTION\n" % (
        "" if write_trajectory else "    &TRAJECTORY OFF\n    &END TRAJECTORY\n")
    colvars = "".join("    &COLVAR\n%s    &END COLVAR\n" % COLVAR[v] for v in variables)
    return s + force_eval.replace("@COLVARS@", colvars)


CASES = []  # (name, group, ranks, description, dict of arguments)


def add(name, group, description, variables, lagrange, restart_step=20, nsteps=40, ranks=(1, 2), **kw):
    for n in ranks:
        CASES.append(("%s_restart%d_n%d" % (name, restart_step, n), group, n,
                      "%s; restart after step %d of %d" % (description, restart_step, nsteps),
                      dict(variables=variables, lagrange=lagrange, restart_step=restart_step, nsteps=nsteps, **kw)))


L = "LAGRANGE"       # the cases the bug is about
C = "control"        # metadynamics without LAGRANGE (same before and after)

# --- force field (FIST), 32 flexible water molecules, hills every 5 steps unless said otherwise ------------------
for v in ("distance", "coordination", "angle", "torsion"):
    add("fist_lagrange_" + v, L, "extended Lagrangian, 1 variable (%s)" % v, [v], True)
add("fist_lagrange_distance_angle", L, "extended Lagrangian, 2 variables (distance, angle)", ["distance", "angle"], True)
add("fist_lagrange_distance_coordination", L, "extended Lagrangian, 2 variables (distance, coordination)", ["distance", "coordination"], True)
# restart step: odd without hill (7, 33), at a hill step (10), one step after a hill (11, 21)
for r in (7, 10, 11, 21, 33):
    add("fist_lagrange_distance", L, "extended Lagrangian, 1 variable (distance)", ["distance"], True, restart_step=r)
for r in (10, 11):
    add("fist_lagrange_distance_angle", L, "extended Lagrangian, 2 variables (distance, angle)", ["distance", "angle"], True, restart_step=r)
add("fist_lagrange_distance_first_hill_after_restart", L, "extended Lagrangian, distance, hills every 30 steps (none before the restart)",
    ["distance"], True, keywords="      NT_HILLS 30\n")
add("fist_lagrange_distance_no_hills", L, "extended Lagrangian, distance, no hills (DO_HILLS F)", ["distance"], True,
    keywords="      DO_HILLS F\n")
add("fist_lagrange_distance_slow_growth", L, "extended Lagrangian, distance, hills grown slowly (SLOW_GROWTH)", ["distance"], True,
    keywords="      SLOW_GROWTH T\n")
add("fist_lagrange_distance_min_disp", L, "extended Lagrangian, distance, hill when the variable moved by MIN_DISP", ["distance"], True,
    keywords="      NT_HILLS 15\n      MIN_NT_HILLS 2\n      MIN_DISP 0.01\n")
for w in ("quadratic", "quartic", "gaussian", "reflective"):
    add("fist_lagrange_distance_wall_" + w, L, "extended Lagrangian, distance, %s wall" % w, ["distance"], True, wall=w)
# the reflective wall turns the atoms back at step 18 and the extended variable at step 19: restart at these steps
for r in (18, 19):
    add("fist_lagrange_distance_wall_reflective", L, "extended Lagrangian, distance, reflective wall", ["distance"], True,
        wall="reflective", restart_step=r)
add("fist_lagrange_distance_temp_tol", L, "extended Lagrangian, distance, temperature of the extended variable rescaled (TEMP_TOL 20)",
    ["distance"], True, keywords="      TEMPERATURE 300.0\n      TEMP_TOL 20.0\n")
add("fist_lagrange_distance_temp_tol", L, "extended Lagrangian, distance, temperature of the extended variable rescaled (TEMP_TOL 20)",
    ["distance"], True, keywords="      TEMPERATURE 300.0\n      TEMP_TOL 20.0\n", restart_step=11)
add("fist_lagrange_distance_angle_temp_tol", L, "extended Lagrangian, distance and angle, temperature of the extended variables rescaled (TEMP_TOL 20)",
    ["distance", "angle"], True, keywords="      TEMPERATURE 300.0\n      TEMP_TOL 20.0\n")
for e in ("nvt_nose", "npt_i", "langevin_ensemble"):
    add("fist_lagrange_distance_" + e, L, "extended Lagrangian, distance, MD ensemble %s" % e, ["distance"], True, ensemble=e)
add("fist_lagrange_distance_two_walkers", L, "extended Lagrangian, distance, walker 1 of 2 (walker 2 has finished its 40 steps before)",
    ["distance"], True, walkers=True)

add("fist_plain_distance", C, "metadynamics without LAGRANGE, distance", ["distance"], False)
add("fist_plain_distance", C, "metadynamics without LAGRANGE, distance", ["distance"], False, restart_step=11)
add("fist_plain_distance_angle", C, "metadynamics without LAGRANGE, distance and angle", ["distance", "angle"], False)
add("fist_well_tempered_distance", C, "well-tempered metadynamics without LAGRANGE, distance", ["distance"], False,
    keywords="      WELL_TEMPERED T\n      DELTA_T 1500.0\n      TEMPERATURE 300.0\n")
for w in ("quadratic", "reflective"):
    add("fist_plain_distance_wall_" + w, C, "metadynamics without LAGRANGE, distance, %s wall" % w, ["distance"], False, wall=w)
# without LAGRANGE the reflective wall turns the atoms back at step 23
for r in (23, 24):
    add("fist_plain_distance_wall_reflective", C, "metadynamics without LAGRANGE, distance, reflective wall", ["distance"], False,
        wall="reflective", restart_step=r)
for e in ("nvt_nose", "npt_i", "langevin_ensemble"):
    add("fist_plain_distance_" + e, C, "metadynamics without LAGRANGE, distance, MD ensemble %s" % e, ["distance"], False, ensemble=e)
add("fist_plain_distance_two_walkers", C, "metadynamics without LAGRANGE, distance, walker 1 of 2", ["distance"], False, walkers=True)

# --- added after the runs above, outside the count: Langevin thermostat on the extended variable (LANGEVIN T). The state of
# its random number generator is not on the restart file, so a restarted run cannot repeat the continuous run.
add("fist_lagrange_distance_langevin_extended_variable", "LAGRANGE with LANGEVIN",
    "extended Lagrangian, distance, Langevin thermostat on the extended variable (LANGEVIN T), MD ensemble nvt_nose",
    ["distance"], True, keywords="      LANGEVIN T\n      TEMPERATURE 300.0\n", ensemble="nvt_nose")

# --- Quickstep, GFN1-xTB, the same 32 water molecules, 10 + 10 steps ------------------------------------------------
add("xtb_lagrange_distance", L, "GFN1-xTB, extended Lagrangian, distance", ["distance"], True, restart_step=10, nsteps=20, force_eval=XTB)
add("xtb_plain_distance", C, "GFN1-xTB, metadynamics without LAGRANGE, distance", ["distance"], False, restart_step=10, nsteps=20, force_eval=XTB)


# --- added on 22 Dec 2026 after the 90 cases above had been run with both builds (suggested by a review of the fix) ------
add("fist_lagrange_distance_angle_torsion", L, "extended Lagrangian, 3 variables (distance, angle, torsion)",
    ["distance", "angle", "torsion"], True)
add("fist_lagrange_distance", L, "extended Lagrangian, 1 variable (distance)", ["distance"], True, restart_step=1)
add("fist_lagrange_distance_wall_reflective_temp_tol", L,
    "extended Lagrangian, distance, reflective wall and temperature of the extended variable rescaled (TEMP_TOL 20)",
    ["distance"], True, wall="reflective", keywords="      TEMPERATURE 300.0\n      TEMP_TOL 20.0\n", restart_step=21)
add("fist_lagrange_distance_two_restarts", L, "extended Lagrangian, distance, a second restart after step 10", ["distance"], True,
    first_restart_step=10)
add("fist_lagrange_distance_restart_file_as_input", L,
    "extended Lagrangian, distance, the restart file itself is the input of the second part (no EXT_RESTART)", ["distance"], True,
    restart_file_as_input=True)
# REFTRAJ: the run follows the trajectory of an MD run without metadynamics; the restarted run starts with the frame after
# the restart, so its first call is a new step (counted on its own, the fix does not change these runs)
add("fist_lagrange_distance_reftraj", "LAGRANGE with REFTRAJ",
    "extended Lagrangian, distance, along a given trajectory (ENSEMBLE REFTRAJ)", ["distance"], True, reftraj=True)


def write(folder, order):
    os.makedirs(folder, exist_ok=True)
    for name, text in order:
        open(os.path.join(folder, name + (".sh" if text.startswith("#!") else ".inp")), "w").write(text)
    open(os.path.join(folder, "order.txt"), "w").write("".join(name + "\n" for name, _ in order))


with open(os.path.join(HERE, "cases.txt"), "w") as f:
    for name, group, ranks, description, a in CASES:
        kw = dict(variables=a["variables"], ensemble=a.get("ensemble", "nve"), force_eval=a.get("force_eval", FIST))
        walkers = a.get("walkers", False)

        def fe(walker_id=1):
            return metadyn(a["variables"], a["lagrange"], a.get("keywords", ""), a.get("wall"), (walker_id, 2) if walkers else None)

        first = [("walker2", cp2k_input("walker2", a["nsteps"], fe(2), **kw))] if walkers else []
        n, r = a["nsteps"], a["restart_step"]
        if a.get("reftraj"):
            first = [("traj", cp2k_input("traj", n, "", write_trajectory=True, **kw))]
            full = cp2k_input("full", n, fe(), first_frame=1, **kw)
            parts = [("part1", cp2k_input("part1", r, fe(), first_frame=1, **kw)),
                     ("part2", cp2k_input("part2", n - r, fe(), restart_from="part1", first_frame=r + 1, **kw))]
        elif a.get("restart_file_as_input"):
            full = cp2k_input("full", n, fe(), **kw)
            parts = [("part1", cp2k_input("part1", r, fe(), **kw)),
                     ("part2", "#!/bin/bash\n# the restart file of part 1 is the input of part 2 (%d more steps)\n"
                               "sed -e 's/PROJECT_NAME \"part1\"/PROJECT_NAME \"part2\"/' -e 's/^\\( *STEPS\\) .*/\\1 %d/' "
                               "part1-1.restart > part2.inp\n" % (n - r, n - r))]
        else:
            full = cp2k_input("full", n, fe(), **kw)
            r1 = a.get("first_restart_step")
            parts = [("part1", cp2k_input("part1", r1 or r, fe(), **kw))]
            if r1:
                parts.append(("part1b", cp2k_input("part1b", r - r1, fe(), restart_from="part1", **kw)))
            parts.append(("part2", cp2k_input("part2", n - r, fe(), restart_from="part1b" if r1 else "part1", **kw)))
        write(os.path.join(HERE, "inputs", name, "continuous"), first + [("full", full)])
        write(os.path.join(HERE, "inputs", name, "restarted"), first + parts)
        f.write("%s | %s | %d | %s\n" % (name, group, ranks, description))
print(len(CASES), "test cases:", ", ".join("%d %s" % (sum(c[1] == g for c in CASES), g) for g in dict.fromkeys(c[1] for c in CASES)))
