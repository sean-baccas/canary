#!/usr/bin/env python3
"""Compare the TEAM Problem 13 convergence runs on the tetrahedral and hexahedral meshes.

Reads OutputData/convergence/<mesh>_p<order>_r<refinements>.csv, written by
team13_convergence.sh, and reports:

  1. the flux density at every measured section for every run, beside the
     measured value;
  2. for every order and refinement level run on both meshes, how far the hex
     result is from the tet one, which should shrink as both converge to the
     same answer, since the two meshes represent the steel and the gaps exactly;
  3. for every mesh and order, the change from one refinement level to the next
     and, where three levels exist, the observed order of convergence and the
     Richardson extrapolated value.

The tet runs at level 0 are the test's gold files, which are used when the run
itself is missing.  Run from the problem_13 directory.
"""
import argparse
import csv
import math
import os
import re

# Table 1 of the problem statement: postprocessor, part, position along the part
# (mm), and the flux density (T) measured at 1000 AT on the specimens with gaps of
# 0.52 mm and 0.47 mm.  Taken from plot_team13_flux.py.
POSITIONS = [
    ("PlateB000", "plate", 0.0, 1.333, 1.354),
    ("PlateB010", "plate", 10.0, 1.329, 1.339),
    ("PlateB020", "plate", 20.0, 1.286, 1.304),
    ("PlateB030", "plate", 30.0, 1.225, 1.245),
    ("PlateB040", "plate", 40.0, 1.129, 1.138),
    ("PlateB050", "plate", 50.0, 0.985, 0.982),
    ("PlateB060", "plate", 60.0, 0.655, 0.674),
    ("FlangeB002", "flange", 2.1, 0.259, 0.263),
    ("FlangeB010", "flange", 10.0, 0.453, 0.451),
    ("FlangeB020", "flange", 20.0, 0.554, 0.563),
    ("FlangeB030", "flange", 30.0, 0.637, 0.641),
    ("FlangeB040", "flange", 40.0, 0.698, 0.706),
    ("FlangeB050", "flange", 50.0, 0.755, 0.763),
    ("FlangeB060", "flange", 60.0, 0.809, 0.819),
    ("FlangeB080", "flange", 80.0, 0.901, 0.907),
    ("FlangeB100", "flange", 100.0, 0.945, 0.958),
    ("FlangeB110", "flange", 110.0, 0.954, 0.968),
    ("FlangeB122", "flange", 122.1, 0.956, 0.968),
    ("WebB060", "web", 60.0, 0.960, 0.971),
    ("WebB050", "web", 50.0, 0.965, 0.973),
    ("WebB040", "web", 40.0, 0.970, 0.982),
    ("WebB030", "web", 30.0, 0.974, 0.985),
    ("WebB020", "web", 20.0, 0.981, 0.991),
    ("WebB010", "web", 10.0, 0.984, 0.995),
    ("WebB000", "web", 0.0, 0.985, 0.995),
]
NAMES = [p[0] for p in POSITIONS]
MEASURED = {p[0]: 0.5 * (p[3] + p[4]) for p in POSITIONS}

# The section at the end of the flange, beside the gap, is left out of the
# summary norms: the field there is steep and every model, at any resolution, is
# 10 to 30 percent away from the measurement, so it would dominate them.
SUMMARY = [n for n in NAMES if n != "FlangeB002"]

GOLD = {("tet", 1, 0): "TEAM13CSV.csv", ("tet", 2, 0): "TEAM13CSV_SECOND.csv"}
RUN = re.compile(r"^(tet|hex)_p(\d)_r(\d)\.csv$")


def last_row(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {n: float(rows[-1][n]) for n in NAMES}


def load(run_dir, gold_dir):
    runs, sources = {}, {}
    for f in sorted(os.listdir(run_dir)) if os.path.isdir(run_dir) else []:
        m = RUN.match(f)
        if m:
            key = (m.group(1), int(m.group(2)), int(m.group(3)))
            runs[key] = last_row(os.path.join(run_dir, f))
            sources[key] = "run"
    for key, f in GOLD.items():
        path = os.path.join(gold_dir, f)
        if key not in runs and os.path.isfile(path):
            runs[key] = last_row(path)
            sources[key] = "gold"
    return runs, sources


def label(key):
    return "%s p%d r%d" % key


def rms(values):
    return math.sqrt(sum(v * v for v in values) / len(values))


def print_values(runs, sources, keys):
    print("Flux density (T) at each section; level-0 tet runs marked * come from gold.")
    head = "%-11s %8s" % ("section", "measured")
    for k in keys:
        head += " %12s" % (label(k) + ("*" if sources[k] == "gold" else ""))
    print(head)
    for n in NAMES:
        line = "%-11s %8.3f" % (n, MEASURED[n])
        for k in keys:
            line += " %12.4f" % runs[k][n]
        print(line)
    line = "%-11s %8s" % ("rms err %", "")
    for k in keys:
        line += " %12.2f" % (100 * rms([runs[k][n] / MEASURED[n] - 1 for n in SUMMARY]))
    print(line)
    print("(rms err: departure from the measured mean over all sections but FlangeB002)\n")


def print_consistency(runs):
    rungs = sorted({(p, r) for (_, p, r) in runs if ("tet", p, r) in runs and ("hex", p, r) in runs})
    if not rungs:
        print("No order and level has been run on both meshes yet.\n")
        return
    print("Hex relative to tet, hex/tet - 1 in percent, at each order and level run on both.")
    print("These should shrink with refinement if the two meshes converge to the same answer.")
    print("%-11s" % "section" + "".join(" %10s" % ("p%d r%d" % pr) for pr in rungs))
    for n in NAMES:
        print("%-11s" % n + "".join(
            " %+10.2f" % (100 * (runs[("hex",) + pr][n] / runs[("tet",) + pr][n] - 1)) for pr in rungs))
    for name, f in (("rms", rms), ("max |.|", lambda v: max(abs(x) for x in v))):
        print("%-11s" % name + "".join(
            " %10.2f" % (100 * f([runs[("hex",) + pr][n] / runs[("tet",) + pr][n] - 1 for n in SUMMARY]))
            for pr in rungs))
    print("(rms and max over all sections but FlangeB002)\n")


def print_refinement(runs):
    for mesh in ("tet", "hex"):
        for p in sorted({p for (m, p, _) in runs if m == mesh}):
            levels = sorted(r for (m, q, r) in runs if m == mesh and q == p)
            if len(levels) < 2 or levels != list(range(levels[0], levels[0] + len(levels))):
                continue
            f = [runs[(mesh, p, r)] for r in levels]
            print("%s p%d: change from each refinement level to the next, in percent" % (mesh, p))
            cols = ["r%d->r%d" % (a, a + 1) for a in levels[:-1]]
            three = len(levels) >= 3
            if three:
                cols += ["order", "extrap", "vs meas %"]
            print("%-11s" % "section" + "".join(" %10s" % c for c in cols))
            for n in NAMES:
                d = [f[i + 1][n] - f[i][n] for i in range(len(f) - 1)]
                line = "%-11s" % n + "".join(" %+10.2f" % (100 * d[i] / f[i][n]) for i in range(len(d)))
                if three:
                    # Richardson on the last three levels, h halving each time.
                    d1, d2 = d[-2], d[-1]
                    if d1 != 0 and d2 != 0 and d1 * d2 > 0 and abs(d2) < abs(d1):
                        q = math.log2(d1 / d2)
                        ext = f[-1][n] + d2 / (2 ** q - 1)
                        line += " %10.2f %10.4f %+10.2f" % (q, ext, 100 * (ext / MEASURED[n] - 1))
                    else:
                        line += " %10s %10s %10s" % ("-", "-", "-")
                print(line)
            print("%-11s" % "rms" + "".join(
                " %10.2f" % (100 * rms([(f[i + 1][n] - f[i][n]) / f[i][n] for n in SUMMARY]))
                for i in range(len(f) - 1)))
            print("(order is not shown where the changes are not monotone and shrinking)\n")


def plot(runs, keys, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    parts = [("plate", "height z (mm)"), ("flange", "distance x (mm)"), ("web", "height z (mm)")]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    cmap = plt.get_cmap("viridis")
    rungs = sorted({(p, r) for (_, p, r) in keys})
    colour = {pr: cmap(i / max(1, len(rungs) - 1)) for i, pr in enumerate(rungs)}
    for ax, (part, xlabel) in zip(axes, parts):
        rows = [p for p in POSITIONS if p[1] == part]
        xs = [p[2] for p in rows]
        ax.fill_between(xs, [p[3] for p in rows], [p[4] for p in rows], color="#e8710a",
                        alpha=0.25, linewidth=0)
        ax.plot(xs, [MEASURED[p[0]] for p in rows], color="#e8710a", lw=2, label="measured")
        for k in keys:
            ax.plot(xs, [runs[k][p[0]] for p in rows], color=colour[k[1:]],
                    ls="-" if k[0] == "tet" else "--", marker="o" if k[0] == "tet" else "s",
                    ms=3, lw=1.2, label=label(k))
        ax.set_title(part)
        ax.set_xlabel(xlabel)
        ax.set_ylabel("B (T)")
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=8)
    fig.suptitle("TEAM 13 convergence: tet solid, hex dashed, colour by order and level")
    fig.savefig(path, dpi=150)
    print("wrote", path)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dir", default="OutputData/convergence", help="directory of the run CSVs")
    ap.add_argument("--gold", default="gold/OutputData", help="directory of the gold CSVs")
    ap.add_argument("--plot", default="OutputData/convergence/team13_convergence.png",
                    help="figure to write; empty to skip")
    args = ap.parse_args()

    runs, sources = load(args.dir, args.gold)
    if not runs:
        raise SystemExit("no runs found in %s" % args.dir)
    keys = sorted(runs, key=lambda k: (k[1], k[2], k[0]))
    print_values(runs, sources, keys)
    print_consistency(runs)
    print_refinement(runs)
    if args.plot:
        plot(runs, keys, args.plot)


if __name__ == "__main__":
    main()
