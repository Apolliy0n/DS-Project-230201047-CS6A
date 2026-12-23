# Makes the report figures from benchmarks/results/*.csv
#
# Usage (from the repo root):
#   python benchmarks/plot_results.py

import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

BENCHMARK_DIR = os.path.dirname(os.path.abspath(__file__))

STYLES = {
    "LinkedList": {"color": "#c0392b", "marker": "o"},
    "AVLTree": {"color": "#2471a3", "marker": "s"},
    "HashTable": {"color": "#1e8449", "marker": "^"},
    "PythonDict(ref)": {"color": "#7f8c8d", "marker": "x", "linestyle": "--"},
}

# (csv column, title, y axis label, log scale?)
METRICS = [
    ("lookup_us", "Exact site lookup", "time per lookup (µs)", True),
    ("range_us", "Range query (50-residue window)", "time per query (µs)", True),
    ("insert_us", "Insert new site", "time per insert (µs)", True),
    ("delete_us", "Delete site", "time per delete (µs)", True),
    ("build_ms", "Bulk load", "total time (ms)", True),
    ("mem_mb", "Memory held by structure", "memory (MB)", False),
]


def read_csv(path):
    with open(path, newline="") as file:
        return list(csv.DictReader(file))


def points_by_structure(rows, column):
    points = {}
    for row in rows:
        points.setdefault(row["structure"], []).append((int(row["N"]), float(row[column])))
    for name in points:
        points[name].sort()
    return points


def plot_metric(axis, rows, column, title, y_label, log_scale):
    for name, points in points_by_structure(rows, column).items():
        sizes = [point[0] for point in points]
        values = [point[1] for point in points]
        axis.plot(sizes, values, label=name, linewidth=2, markersize=6, **STYLES.get(name, {}))

    axis.set_title(title, fontsize=11)
    axis.set_xlabel("number of PTM sites (N)")
    axis.set_ylabel(y_label)
    if log_scale:
        axis.set_yscale("log")
    axis.grid(True, which="both", alpha=0.25)
    axis.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{int(x / 1000)}k"))


def plot_scaling(rows, out_dir):
    for column, title, y_label, log_scale in METRICS:
        figure, axis = plt.subplots(figsize=(6, 4))
        plot_metric(axis, rows, column, title, y_label, log_scale)
        axis.legend(fontsize=8)
        figure.tight_layout()
        file_name = f"scaling_{column.split('_')[0]}.png"
        figure.savefig(os.path.join(out_dir, file_name), dpi=150)
        plt.close(figure)

    # all six together, for the report
    figure, axes = plt.subplots(2, 3, figsize=(15, 8))
    for axis, (column, title, y_label, log_scale) in zip(axes.flat, METRICS):
        plot_metric(axis, rows, column, title, y_label, log_scale)
    axes.flat[0].legend(fontsize=8)
    figure.tight_layout()
    figure.savefig(os.path.join(out_dir, "summary_grid.png"), dpi=150)
    plt.close(figure)


def plot_mixed(rows, out_dir):
    sizes = sorted({int(row["N"]) for row in rows})
    names = [name for name in STYLES if any(row["structure"] == name for row in rows)]
    bar_width = 0.8 / len(names)

    figure, axis = plt.subplots(figsize=(7, 4))
    for i, name in enumerate(names):
        values = []
        for size in sizes:
            for row in rows:
                if row["structure"] == name and int(row["N"]) == size:
                    values.append(float(row["mixed_ms"]))
        positions = [j + i * bar_width for j in range(len(sizes))]
        axis.bar(positions, values, bar_width, label=name, color=STYLES[name]["color"])

    centre_offset = bar_width * (len(names) - 1) / 2
    axis.set_xticks([j + centre_offset for j in range(len(sizes))])
    axis.set_xticklabels([f"{size // 1000}k" for size in sizes])
    axis.set_yscale("log")
    axis.set_xlabel("number of PTM sites (N)")
    axis.set_ylabel("total time for mixed workload (ms)")
    axis.set_title("Mixed workload: 40% lookup, 30% range, 15% insert, 15% delete", fontsize=10)
    axis.grid(True, axis="y", which="both", alpha=0.25)
    axis.legend(fontsize=8)
    figure.tight_layout()
    figure.savefig(os.path.join(out_dir, "mixed_workload.png"), dpi=150)
    plt.close(figure)


def plot_sweep(sweep_rows, out_dir):
    n = int(sweep_rows[0]["N"])
    figure, axes = plt.subplots(1, 2, figsize=(12, 4.2), sharey=True)
    panels = [(axes[0], "any", "all PTM types in window"),
              (axes[1], "one", "one PTM type only")]

    for axis, label, title in panels:
        points = {}
        for row in sweep_rows:
            if row["ptm_filter"] == label:
                points.setdefault(row["structure"], []).append(
                    (int(row["window"]), float(row["range_us"])))

        for name, structure_points in points.items():
            structure_points.sort()
            widths = [point[0] for point in structure_points]
            times = [point[1] for point in structure_points]
            axis.plot(widths, times, label=name, linewidth=2, markersize=6, **STYLES.get(name, {}))

        axis.set_xscale("log")
        axis.set_yscale("log")
        axis.set_xlabel("range window width (residues)")
        axis.set_title(f"Range query cost vs window width, {title} (N = {n:,})", fontsize=10)
        axis.grid(True, which="both", alpha=0.25)

    axes[0].set_ylabel("time per query (µs)")
    axes[0].legend(fontsize=8)
    figure.tight_layout()
    figure.savefig(os.path.join(out_dir, "range_sweep.png"), dpi=150)
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", default=os.path.join(BENCHMARK_DIR, "results"))
    parser.add_argument("--out", default=os.path.join(BENCHMARK_DIR, "..", "report", "figures"))
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)

    scaling_rows = read_csv(os.path.join(args.results, "scaling.csv"))
    plot_scaling(scaling_rows, args.out)
    plot_mixed(scaling_rows, args.out)

    sweep_path = os.path.join(args.results, "range_sweep.csv")
    if os.path.exists(sweep_path):
        plot_sweep(read_csv(sweep_path), args.out)

    print(f"Figures saved to {os.path.abspath(args.out)}")


if __name__ == "__main__":
    main()
