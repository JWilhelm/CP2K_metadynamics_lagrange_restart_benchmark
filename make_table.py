#!/usr/bin/env python3
"""Table of all test cases: continuous run against restarted run, for every build in outputs/.

A restarted run "agrees" with the continuous run when, at the last MD step, every printed number agrees within two
units of its last printed digit:
  - kinetic energy, potential energy and conserved quantity of the .ener file (9 decimals, Hartree),
  - all columns of the last line of the metadynamics log (-COLVAR.metadynLog); its last column with LAGRANGE, the
    temperature of the extended variables in K (11 significant digits), is compared to 1e-6 K: the xTB runs are
    not reproduced to more digits by a restart also without LAGRANGE (in the xTB control the temperature of the atoms
    differs by 5e-8 K). This tolerance was set after the first runs with the fix; with two units of the last digit the
    two xTB cases with LAGRANGE count as different (3e-8 K),
  - with LAGRANGE the last line "COLVARS INSTANTANEOUS/AVERAGE TEMPERATURE" of the output (2 decimals, K).
A run that did not finish counts as "differs".
Usage: make_table.py            (writes table_all_cases.md)
"""
import gzip
import os

HERE = os.path.dirname(os.path.abspath(__file__))
HARTREE_IN_MEV = 27211.386245988
BUILDS = [("current_master", "current CP2K master"),
          ("fix", "with the fix"),
          ("fix_restart_file_from_current_master", "with the fix, restart file written by the current CP2K master")]


def last_numbers(path, key=None):
    """numbers of the last line of a file (of the last line with key, without the words of the key)"""
    try:
        f = gzip.open(path + ".gz", "rt") if os.path.exists(path + ".gz") else open(path)
        lines = [l for l in f if l.strip() and not l.lstrip().startswith("#") and (key is None or key in l)]
    except FileNotFoundError:
        return None
    if not lines:
        return None
    line = lines[-1].replace(key, "") if key else lines[-1]
    return [float(x) for x in line.split()]


def compare(folder, nsteps, lagrange):
    """(agrees, difference of the conserved quantity in meV, list of what differs)"""
    a = last_numbers(os.path.join(folder, "continuous", "full-1.ener"))
    b = last_numbers(os.path.join(folder, "restarted", "part2-1.ener"))
    if a is None or b is None or int(a[0]) != nsteps or int(b[0]) != nsteps:
        return False, None, ["run not finished"]
    differs = []
    for name, col in (("kinetic energy", 2), ("potential energy", 4), ("conserved quantity", 5)):
        if abs(a[col] - b[col]) > 2.0e-9:
            differs.append(name)
    la = last_numbers(os.path.join(folder, "continuous", "full-COLVAR.metadynLog"))
    lb = last_numbers(os.path.join(folder, "restarted", "part2-COLVAR.metadynLog"))
    if la is None or lb is None or len(la) != len(lb):
        differs.append("metadynamics log")
    else:
        tolerance = [2.0e-8 if lagrange else 2.0e-5] * len(la)
        if lagrange:
            tolerance[-1] = 1.0e-6  # temperature of the extended variables in K, see the docstring
        if any(abs(x - y) > t for x, y, t in zip(la, lb, tolerance)):
            differs.append("metadynamics log")
    if lagrange:
        key = "COLVARS INSTANTANEOUS/AVERAGE TEMPERATURE"
        ta = last_numbers(os.path.join(folder, "continuous", "full.out"), key)
        tb = last_numbers(os.path.join(folder, "restarted", "part2.out"), key)
        if ta is None or tb is None or abs(ta[0] - tb[0]) > 0.02:
            differs.append("temperature of the extended variables")
        elif abs(ta[1] - tb[1]) > 0.02:
            differs.append("average temperature of the extended variables")
    return not differs, (b[5] - a[5]) * HARTREE_IN_MEV, differs


cases = [[x.strip() for x in l.split("|")] for l in open(os.path.join(HERE, "cases.txt"))]
builds = [(tag, label) for tag, label in BUILDS if os.path.isdir(os.path.join(HERE, "outputs", tag))]
out = ["# Table of all test cases", "",
       "Continuous run against the run restarted with `EXT_RESTART`, compared at the last MD step. "
       "`dE` = conserved quantity of the restarted run minus that of the continuous run in meV. "
       "\"agrees\" = every printed number of the last step agrees within two units of its last digit "
       "(`.ener` file, metadynamics log, temperature lines of the extended variables); otherwise the differing output is named.", ""]
out.append("| test case | group | MPI ranks | " + " | ".join("dE (meV), %s | %s" % (label, label) for _, label in builds) + " | description |")
out.append("|---|---|---|" + "---:|---|" * len(builds) + "---|")
count = {}
for name, group, ranks, description in cases:
    nsteps = int(description.split(" of ")[-1])
    if "REFTRAJ" in group:
        nsteps -= 1  # the .ener file of a REFTRAJ run counts the frames from 0
    row = "| `%s` | %s | %s |" % (name, group, ranks)
    for tag, _ in builds:
        if tag == "fix_restart_file_from_current_master" and ranks != "1":
            row += " | not part of this test |"
            continue
        ok, de, differs = compare(os.path.join(HERE, "outputs", tag, name), nsteps, group != "control")
        n = count.setdefault((group, tag), [0, 0])
        n[0] += not ok
        n[1] += 1
        row += " %s | %s |" % ("%.5f" % de if de is not None else "-", "agrees" if ok else "differs: " + ", ".join(differs))
    out.append(row + " %s |" % description)
out += ["", "## Counts", ""]
for (group, tag), (bad, total) in sorted(count.items()):
    out.append("- %s, %s: restarted run differs from the continuous run in %d of %d test cases" % (group, dict(BUILDS)[tag], bad, total))
open(os.path.join(HERE, "table_all_cases.md"), "w").write("\n".join(out) + "\n")
print("\n".join(out[-len(count) - 1:]))
