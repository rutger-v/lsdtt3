#!/usr/bin/env python3
# Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
#
# Copyright (C) 2026 Simon M. Mudd
# SPDX-License-Identifier: AGPL-3.0-or-later
"""OCN branching statistics against the energy exponent gamma, and seed spread.

The driver behind the gamma table in docs/design_and_algorithms/synthetic_networks.md.
Not a CTest (about 12 minutes on 4 processes at the defaults).

For every (gamma, seed):
  1. lsdtt-synthetic-networks makes a square single-outlet OCN at temperature 0
     with the default anneal length, writing the DEM, the drainage-area raster
     and the OCN's own receivers as an ArcMap D8 raster
     (write_arcmap_d8_flowdirection_raster).
  2. lsdtt-channel-network-analysis routes on that raster
     (arcmap_d8_flowdirection_fname, boundary_conditions nnnn, so the network is
     the OCN graph itself, untruncated) and writes the Tokunaga summary and the
     junction area-ratio summary.
Then:
  3. per network: highest Strahler order, number of channels of that order,
     Tokunaga c and a (OLS and Poisson), T_1..T_3 (mean over receiving orders
     and pooled), the bifurcation ratio R_B (exp of minus the least-squares
     slope of ln N_j on j, over orders 1 .. highest - 1), the area-ratio
     c_equivalent and median ratio, the routing fidelity of the DEM;
  4. per gamma: mean and sample standard deviation over seeds; Spearman rank
     correlation of each statistic with gamma over all networks (average ranks
     for ties);
  5. seed spread: for each gamma, the fraction of cells whose receiver in seed
     s equals the receiver in seed 1 (all land cells except the outlet, and
     channel cells, i.e. cells with at least `threshold` contributing cells in
     both networks), mean and range over s = 2..n.
  6. start-tree distance: one extra run with n_iter 1 (named "start") writes
     the starting tree, which does not depend on gamma or the seed (one
     proposed flip at most changes one receiver). Its Tokunaga statistics are
     reported, and for every network the fraction of cells whose receiver
     equals the starting tree's.

Outputs in --work-dir: per_network.csv, seed_agreement.csv, start_agreement.csv,
summary.md.

Run from the repository root (numpy and rasterio, e.g. the pixi default
environment; the CLIs are launched without the environment's GDAL/PROJ
variables, see tests/scripts/lsdtt_test_env.py):

  pixi run python tests/scripts/run_ocn_gamma_sweep.py --bin-dir build \\
      --work-dir /tmp/ocn_gamma_sweep
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import math
import pathlib
import statistics
import subprocess
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import lsdtt_test_env  # noqa: E402


def write_params(work: pathlib.Path, name: str, gamma: float, seed: int, args,
                 n_iter: int = 0) -> tuple[pathlib.Path, pathlib.Path]:
    gen = work / f"{name}.generate.param"
    gen.write_text(
        f"""# lsdtt-synthetic-networks: square single-outlet OCN (run_ocn_gamma_sweep.py)
read_path: {work}
write_path: {work}
write_fname: {name}
n_rows: {args.size}
n_cols: {args.size}
cell_size_metres: {args.cell_size}
domain_type: rectangle
outlet_mode: single
energy_exponent_gamma: {gamma}
temperature_scale: 0.0
random_seed: {seed}
n_iter: {n_iter}
write_arcmap_d8_flowdirection_raster: true
write_drainage_area_raster: true
write_output_format: gtiff
""")
    cna = work / f"{name}.analyse.param"
    cna.write_text(
        f"""# lsdtt-channel-network-analysis on the OCN's own graph (run_ocn_gamma_sweep.py)
read_path: {work}
read_fname: {name}_ocn_dem.tif
write_path: {work}
write_fname: {name}_graph
write_output_format: gtiff
n_threads: 1
boundary_conditions: nnnn
threshold_contributing_pixels: {args.threshold}
arcmap_d8_flowdirection_fname: {name}_ocn_d8_flow_direction.tif
write_tokunaga_summary_data: true
write_junction_area_ratio_summary: true
""")
    return gen, cna


def run_one(job) -> str:
    gamma, seed, args, n_iter = job
    work = pathlib.Path(args.work_dir)
    name = "start" if n_iter == 1 else f"g{gamma}_s{seed}"
    gen, cna = write_params(work, name, gamma, seed, args, n_iter)
    env = lsdtt_test_env.system_env()
    bindir = pathlib.Path(args.bin_dir).resolve()
    for exe, param, log in ((bindir / "lsdtt-synthetic-networks", gen, "generate"),
                            (bindir / "lsdtt-channel-network-analysis", cna, "analyse")):
        with open(work / f"{name}.{log}.log", "w") as fh:
            r = lsdtt_test_env.run([str(exe), str(param)], stdout=fh, stderr=subprocess.STDOUT,
                                   env=env, check=False)
        if r.returncode != 0:
            raise RuntimeError(f"{exe.name} failed for {name}; see {name}.{log}.log")
    return name


def rows(path: pathlib.Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def network_stats(work: pathlib.Path, gamma: float, seed: int) -> dict:
    return dict(gamma=gamma, seed=seed, **network_stats_named(work, f"g{gamma}_s{seed}"))


def network_stats_named(work: pathlib.Path, n: str) -> dict:
    fit = {r["method"]: r for r in rows(work / f"{n}_graph_tokunaga_summary_fit.csv")}
    N = {int(r["order"]): int(r["n_used"]) for r in rows(work / f"{n}_graph_tokunaga_summary_order_counts.csv")}
    off = {int(r["offset"]): r for r in rows(work / f"{n}_graph_tokunaga_summary_offset_stats.csv")}
    ar = rows(work / f"{n}_graph_junction_area_ratio_summary.csv")[0]
    summ = rows(work / f"{n}_ocn_summary.csv")[0]
    om = max(N)
    js = [j for j in range(1, om) if N.get(j, 0) > 0]
    ys = [math.log(N[j]) for j in js]
    mj, my = sum(js) / len(js), sum(ys) / len(ys)
    slope = sum((j - mj) * (y - my) for j, y in zip(js, ys)) / sum((j - mj) ** 2 for j in js)

    def t(k, col):
        return float(off[k][col]) if k in off else float("nan")

    return dict(max_order=om, n_top_order=N[om],
                c_poisson=float(fit["poisson"]["c"]), c_ols=float(fit["ols"]["c"]),
                a_poisson=float(fit["poisson"]["a"]), a_ols=float(fit["ols"]["a"]),
                T1=t(1, "mean_t"), T2=t(2, "mean_t"), T3=t(3, "mean_t"),
                T1_pooled=t(1, "pooled_t"), T2_pooled=t(2, "pooled_t"),
                R_B=math.exp(-slope), c_equivalent=float(ar["c_equivalent"]),
                median_area_ratio=float(ar["median_ratio"]),
                routing_fidelity=float(summ["routing_fidelity"]))


STATS = ["max_order", "n_top_order", "c_poisson", "c_ols", "a_poisson", "a_ols", "T1", "T2", "T3",
         "T1_pooled", "T2_pooled", "R_B", "c_equivalent", "median_area_ratio", "routing_fidelity"]


def ranks(v: list[float]) -> list[float]:
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(x: list[float], y: list[float]) -> float:
    pairs = [(a, b) for a, b in zip(x, y) if not math.isnan(b)]
    rx, ry = ranks([a for a, _ in pairs]), ranks([b for _, b in pairs])
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den > 0 else float("nan")


def seed_agreement(work: pathlib.Path, gammas, seeds, threshold: int) -> list[dict]:
    import numpy as np
    import rasterio

    def read(path):
        with rasterio.open(path) as src:
            a = src.read(1, masked=True)
        return np.ma.filled(a.astype("float64"), np.nan)

    out = []
    for g in gammas:
        d1 = read(work / f"g{g}_s{seeds[0]}_ocn_d8_flow_direction.tif")
        a1 = read(work / f"g{g}_s{seeds[0]}_ocn_drainage_cells.tif")
        for s in seeds[1:]:
            d = read(work / f"g{g}_s{s}_ocn_d8_flow_direction.tif")
            a = read(work / f"g{g}_s{s}_ocn_drainage_cells.tif")
            cells = np.isfinite(d1) & np.isfinite(d) & (d1 != 0) & (d != 0)
            chan = cells & (a1 >= threshold) & (a >= threshold)
            out.append(dict(gamma=g, seed=s,
                            agree_all=float(np.mean(d1[cells] == d[cells])),
                            agree_channels=float(np.mean(d1[chan] == d[chan])),
                            n_channel_cells=int(chan.sum())))
    return out


def start_agreement(work: pathlib.Path, gammas, seeds, threshold: int) -> list[dict]:
    import numpy as np
    import rasterio

    def read(path):
        with rasterio.open(path) as src:
            a = src.read(1, masked=True)
        return np.ma.filled(a.astype("float64"), np.nan)

    d0 = read(work / "start_ocn_d8_flow_direction.tif")
    a0 = read(work / "start_ocn_drainage_cells.tif")
    out = []
    for g in gammas:
        for s in seeds:
            d = read(work / f"g{g}_s{s}_ocn_d8_flow_direction.tif")
            a = read(work / f"g{g}_s{s}_ocn_drainage_cells.tif")
            cells = np.isfinite(d0) & np.isfinite(d) & (d0 != 0) & (d != 0)
            chan = cells & (a0 >= threshold) & (a >= threshold)
            out.append(dict(gamma=g, seed=s,
                            agree_all=float(np.mean(d0[cells] == d[cells])),
                            agree_channels=float(np.mean(d0[chan] == d[chan])),
                            n_channel_cells=int(chan.sum())))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bin-dir", required=True, help="directory holding the lsdtt3 CLIs")
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--gammas", default="0.1,0.3,0.5,0.7,0.9")
    ap.add_argument("--seeds", type=int, default=10, help="seeds 1..n per gamma")
    ap.add_argument("--size", type=int, default=512, help="rows = columns")
    ap.add_argument("--cell-size", type=float, default=30.0)
    ap.add_argument("--threshold", type=int, default=20, help="channel threshold, contributing cells")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--keep-rasters", action="store_true")
    args = ap.parse_args()

    work = pathlib.Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)
    gammas = [float(g) for g in args.gammas.split(",")]
    seeds = list(range(1, args.seeds + 1))
    jobs = [(gammas[0], 1, args, 1)] + [(g, s, args, 0) for g in gammas for s in seeds]
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.jobs) as ex:
        for name in ex.map(run_one, jobs):
            print("done", name, flush=True)

    recs = [network_stats(work, g, s) for g in gammas for s in seeds]
    with open(work / "per_network.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gamma", "seed"] + STATS)
        w.writeheader()
        w.writerows(recs)

    agree = seed_agreement(work, gammas, seeds, args.threshold) if len(seeds) > 1 else []
    with open(work / "seed_agreement.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gamma", "seed", "agree_all", "agree_channels", "n_channel_cells"])
        w.writeheader()
        w.writerows(agree)

    start = start_agreement(work, gammas, seeds, args.threshold)
    with open(work / "start_agreement.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gamma", "seed", "agree_all", "agree_channels", "n_channel_cells"])
        w.writeheader()
        w.writerows(start)
    start_stats = network_stats_named(work, "start")

    lines = [f"{args.size} x {args.size} OCNs, cell {args.cell_size} m, temperature 0, default anneal, "
             f"threshold {args.threshold} contributing cells, seeds {seeds[0]}..{seeds[-1]}; "
             "mean ± sample sd over seeds; rho = Spearman rank correlation with gamma over all networks.",
             "",
             "| statistic | " + " | ".join(f"gamma {g}" for g in gammas) + " | rho |",
             "|---|" + "---|" * (len(gammas) + 1)]
    for k in STATS:
        cells = []
        for g in gammas:
            v = [r[k] for r in recs if r["gamma"] == g and not math.isnan(r[k])]
            cells.append(f"{statistics.mean(v):.3f} ± {statistics.stdev(v):.3f}" if len(v) > 1 else "")
        rho = spearman([r["gamma"] for r in recs], [r[k] for r in recs])
        lines.append(f"| {k} | " + " | ".join(cells) + f" | {rho:.2f} |")
    if agree:
        lines += ["", f"Receiver agreement with seed {seeds[0]} (mean, min-max over the other seeds):", "",
                  "| gamma | all cells | channel cells |", "|---|---|---|"]
        for g in gammas:
            a = [r for r in agree if r["gamma"] == g]
            fa = [r["agree_all"] for r in a]
            fc = [r["agree_channels"] for r in a]
            lines.append(f"| {g} | {statistics.mean(fa):.3f} ({min(fa):.3f}-{max(fa):.3f}) | "
                         f"{statistics.mean(fc):.3f} ({min(fc):.3f}-{max(fc):.3f}) |")
    lines += ["", "Starting tree (n_iter 1): " + ", ".join(
        f"{k} {start_stats[k]:.3f}" for k in STATS if not math.isnan(start_stats[k])),
        "", "Receiver agreement with the starting tree (mean, min-max over seeds):", "",
        "| gamma | all cells | channel cells |", "|---|---|---|"]
    for g in gammas:
        a = [r for r in start if r["gamma"] == g]
        fa = [r["agree_all"] for r in a]
        fc = [r["agree_channels"] for r in a]
        lines.append(f"| {g} | {statistics.mean(fa):.3f} ({min(fa):.3f}-{max(fa):.3f}) | "
                     f"{statistics.mean(fc):.3f} ({min(fc):.3f}-{max(fc):.3f}) |")
    (work / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    if not args.keep_rasters:
        for p in work.glob("*_ocn_*.tif"):
            p.unlink()
    return 0


if __name__ == "__main__":
    sys.exit(main())
