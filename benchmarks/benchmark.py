# Benchmarks the three structures (and Python's dict as a reference) on the
# same data with the same queries.
#
# For each N it records build time, memory, average time per lookup, range
# query, insert and delete, and the total time of a 10,000 operation mixed
# workload (40% lookup, 30% range, 15% insert, 15% delete). At the largest
# N it also varies the range window width to find where the hash table
# stops being competitive with the AVL tree.
#
# Memory is measured in a separate run from the timings because tracemalloc
# slows Python down a lot.
#
# Usage (from the repo root):
#   python benchmarks/benchmark.py --data data/dbptm
#   python benchmarks/benchmark.py --data data/synthetic_ptm.tsv --quick

import argparse
import csv
import gc
import os
import platform
import random
import sys
import time
import tracemalloc

BENCHMARK_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(BENCHMARK_DIR, "..", "src"))

from ptm_record import PTMSite
from loader import load_path, shuffled
from linked_list import LinkedListIndex
from avl_tree import AVLIndex
from hash_table import HashTableIndex
from dict_baseline import DictBaseline

STRUCTURE_CLASSES = [LinkedListIndex, AVLIndex, HashTableIndex]
RANGE_WINDOW = 50
SWEEP_WINDOWS = [1, 10, 50, 100, 250, 500, 1000, 2500]


class Workload:
    """All the queries for one N, made once from a fixed seed so every
    structure is asked exactly the same things."""

    def __init__(self, base_records, operation_count, seed):
        rng = random.Random(seed)
        existing_keys = {record.key() for record in base_records}
        ptm_types = sorted({record.ptm_type for record in base_records})
        accessions = [record.accession for record in base_records]

        def missing_key():
            while True:
                key = (rng.choice(accessions), rng.randint(1, 5000), rng.choice(ptm_types))
                if key not in existing_keys:
                    return key

        def new_site():
            accession, position, ptm_type = missing_key()
            existing_keys.add((accession, position, ptm_type))
            return PTMSite(accession, "NEW_SITE", position, ptm_type)

        def random_window(width):
            record = rng.choice(base_records)
            low = max(1, record.position - width // 2)
            return (record.accession, low, low + width - 1)

        lookup_count = operation_count // 5
        range_count = operation_count // 10
        update_count = operation_count // 10

        # half the lookups are hits, half are misses
        self.lookups = []
        for i in range(lookup_count):
            if i % 2 == 0:
                self.lookups.append(rng.choice(base_records).key())
            else:
                self.lookups.append(missing_key())

        self.ranges = [random_window(RANGE_WINDOW) for _ in range(range_count)]
        self.inserts = [new_site() for _ in range(update_count)]
        self.deletes = [record.key() for record in rng.sample(base_records, update_count)]

        # mixed workload, run later on a freshly built structure
        live_records = list(base_records)
        self.mixed = []
        for _ in range(operation_count):
            choice = rng.random()
            if choice < 0.40:
                if rng.random() < 0.5:
                    key = rng.choice(live_records).key()
                else:
                    key = missing_key()
                self.mixed.append(("search", key))
            elif choice < 0.70:
                self.mixed.append(("range", random_window(RANGE_WINDOW)))
            elif choice < 0.85:
                site = new_site()
                live_records.append(site)
                self.mixed.append(("insert", site))
            else:
                index = rng.randrange(len(live_records))
                live_records[index], live_records[-1] = live_records[-1], live_records[index]
                self.mixed.append(("delete", live_records.pop().key()))

        queries_per_width = max(20, range_count // 5)
        self.sweep = {
            width: [random_window(width) for _ in range(queries_per_width)]
            for width in SWEEP_WINDOWS
        }


def time_it(function):
    gc.collect()
    gc.disable()
    start = time.perf_counter()
    function()
    elapsed = time.perf_counter() - start
    gc.enable()
    return elapsed


def measure_memory(structure_class, records):
    gc.collect()
    tracemalloc.start()
    structure = structure_class()
    structure.load(records)
    current_bytes, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return current_bytes / 2**20, peak_bytes / 2**20


def run_mixed(structure, operations):
    for operation, argument in operations:
        if operation == "search":
            structure.search(*argument)
        elif operation == "range":
            structure.range_query(*argument)
        elif operation == "insert":
            structure.insert(argument)
        else:
            structure.delete(*argument)


def check_answers_match(structures, workload):
    reference = structures[0]
    for key in workload.lookups[:300]:
        expected = reference.search(*key)
        for structure in structures[1:]:
            assert structure.search(*key) is expected, f"{structure.name} lookup mismatch {key}"

    for query in workload.ranges[:200]:
        expected = [record.key() for record in reference.range_query(*query)]
        for structure in structures[1:]:
            result = [record.key() for record in structure.range_query(*query)]
            assert result == expected, f"{structure.name} range mismatch {query}"


def machine_info():
    info = {
        "os": f"{platform.system()} {platform.release()}",
        "machine": platform.machine(),
        "processor": platform.processor() or "unknown",
        "cpu_count": os.cpu_count(),
        "python": platform.python_version(),
    }
    # these files only exist on Linux
    try:
        with open("/proc/meminfo") as file:
            kilobytes = int(file.readline().split()[1])
            info["ram_gb"] = round(kilobytes / 2**20, 1)
    except OSError:
        pass
    try:
        with open("/proc/cpuinfo") as file:
            for line in file:
                if line.startswith("model name"):
                    info["processor"] = line.split(":", 1)[1].strip()
                    break
    except OSError:
        pass
    return info


def write_csv(path, rows):
    with open(path, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def benchmark_structure(structure_class, base_records, workload):
    row = {"structure": structure_class.name, "N": len(base_records)}

    memory_mb, peak_mb = measure_memory(structure_class, base_records)
    row["mem_mb"] = round(memory_mb, 2)
    row["peak_mem_mb"] = round(peak_mb, 2)

    structure = structure_class()
    row["build_ms"] = round(time_it(lambda: structure.load(base_records)) * 1000, 2)

    elapsed = time_it(lambda: [structure.search(*key) for key in workload.lookups])
    row["lookup_us"] = round(elapsed / len(workload.lookups) * 1e6, 3)

    elapsed = time_it(lambda: [structure.range_query(*query) for query in workload.ranges])
    row["range_us"] = round(elapsed / len(workload.ranges) * 1e6, 3)

    elapsed = time_it(lambda: [structure.insert(record) for record in workload.inserts])
    row["insert_us"] = round(elapsed / len(workload.inserts) * 1e6, 3)

    elapsed = time_it(lambda: [structure.delete(*key) for key in workload.deletes])
    row["delete_us"] = round(elapsed / len(workload.deletes) * 1e6, 3)

    fresh = structure_class()
    fresh.load(base_records)
    elapsed = time_it(lambda: run_mixed(fresh, workload.mixed))
    row["mixed_ms"] = round(elapsed * 1000, 2)
    row["mixed_ops_per_s"] = round(len(workload.mixed) / elapsed)

    stats = fresh.stats()
    row["avl_height"] = stats.get("height", "")
    row["hash_load"] = stats.get("load_factor", "")
    row["hash_avg_probe"] = stats.get("avg_probe_distance", "")

    # the structure built for timing is returned so the sweep can reuse it
    return row, structure


def window_sweep(structures, base_records, workload):
    # "any" = all PTM types in the window, "one" = only the most common type.
    # With one type the hash table only probes one key per residue.
    type_counts = {}
    for record in base_records:
        type_counts[record.ptm_type] = type_counts.get(record.ptm_type, 0) + 1
    most_common_type = max(type_counts, key=type_counts.get)

    rows = []
    for structure in structures:
        for ptm_type, label in ((None, "any"), (most_common_type, "one")):
            for width, queries in workload.sweep.items():
                elapsed = time_it(lambda: [
                    structure.range_query(accession, low, high, ptm_type)
                    for accession, low, high in queries
                ])
                rows.append({
                    "structure": structure.name,
                    "N": len(base_records),
                    "ptm_filter": label,
                    "window": width,
                    "range_us": round(elapsed / len(queries) * 1e6, 3),
                })
            times = [f"{row['window']}: {row['range_us']:.0f} us" for row in rows
                     if row["structure"] == structure.name and row["ptm_filter"] == label]
            print(f"  {structure.name} ({label} type) " + ", ".join(times))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", default="data/synthetic_ptm.tsv",
                        help="dbPTM file, folder of dbPTM files, or synthetic file")
    parser.add_argument("--sizes", type=int, nargs="+", default=[10_000, 25_000, 50_000, 100_000])
    parser.add_argument("--ops", type=int, default=10_000, help="operations in the mixed workload")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--out", default=os.path.join(BENCHMARK_DIR, "results"))
    parser.add_argument("--quick", action="store_true", help="10x fewer operations, for testing")
    parser.add_argument("--no-dict", action="store_true", help="skip the Python dict reference")
    args = parser.parse_args()

    operation_count = args.ops // 10 if args.quick else args.ops
    classes = list(STRUCTURE_CLASSES)
    if not args.no_dict:
        classes.append(DictBaseline)

    print(f"Loading {args.data}...")
    records, bad_lines = load_path(args.data)
    records = shuffled(records, args.seed)
    print(f"{len(records)} unique sites ({bad_lines} bad lines skipped)")

    sizes = [n for n in args.sizes if n <= len(records)]
    if len(sizes) < len(args.sizes):
        print(f"Dataset is too small for some sizes, using {sizes}")
    if not sizes:
        sys.exit("No benchmark size fits the dataset.")

    os.makedirs(args.out, exist_ok=True)
    info = machine_info()
    with open(os.path.join(args.out, "machine.txt"), "w") as file:
        for name, value in info.items():
            file.write(f"{name}: {value}\n")
        file.write(f"dataset: {args.data} ({len(records)} sites)\n")
        file.write(f"mixed_ops: {operation_count}\n")
    print(f"Machine: {info}")

    scaling_rows = []
    sweep_rows = []

    for n in sizes:
        base_records = records[:n]
        workload = Workload(base_records, operation_count, args.seed + n)
        print(f"\nN = {n}")

        built_structures = []
        for structure_class in classes:
            row, structure = benchmark_structure(structure_class, base_records, workload)
            scaling_rows.append(row)
            built_structures.append(structure)
            print(f"  {row['structure']}: build {row['build_ms']} ms, mem {row['mem_mb']} MB, "
                  f"lookup {row['lookup_us']} us, range {row['range_us']} us, "
                  f"mixed {row['mixed_ms']} ms")

        if n == sizes[0]:
            check_answers_match(built_structures, workload)
            print("  All structures returned the same answers")

        if n == sizes[-1]:
            print(f"\nRange window sweep at N = {n}")
            sweep_rows = window_sweep(built_structures, base_records, workload)

    scaling_path = os.path.join(args.out, "scaling.csv")
    sweep_path = os.path.join(args.out, "range_sweep.csv")
    write_csv(scaling_path, scaling_rows)
    write_csv(sweep_path, sweep_rows)
    print(f"\nSaved {scaling_path}")
    print(f"Saved {sweep_path}")


if __name__ == "__main__":
    main()
