# PTM Site Range Finder

Semester project for Data Structures (209111), Fall 2026, Institute of Space Technology.

Muhammad Usman, 230201047, CS6A

## Problem

Post-translational modifications (PTMs) like phosphorylation, acetylation and ubiquitination change how a protein behaves. Databases such as dbPTM store hundreds of thousands of experimentally observed PTM sites. Each site is a protein, a residue position and a modification type.

A common question when looking at a protein is something like: which modifications are known on P31749 between residues 300 and 350? That window could be a domain, or the area around a mutation.

This project indexes PTM sites so these operations stay fast as the data grows:

| Operation | Example |
|---|---|
| Exact lookup | Is S473 of P31749 phosphorylated? |
| Range query | All PTMs on P31749 between residues 300 and 350 |
| Insert / delete | Add a newly reported site or remove one |

The same problem is solved with three data structures written from scratch, and all three are benchmarked on the same data with the same queries.

## Data structures

| Structure | How it works | Lookup | Range query | Insert / delete | Space |
|---|---|---|---|---|---|
| Singly linked list (baseline) | unsorted, scans everything | O(n) | O(n) | O(n) | O(n) |
| AVL tree | balanced BST on (accession, position, type) | O(log n) | O(log n + k) | O(log n) | O(n) |
| Hash table | open addressing, FNV-1a hash, linear probing, tombstones | O(1) average | O(w × T) | O(1) average | O(n / α) |

k is the number of results, w is the window width, T is the number of PTM types and α is the load factor (kept under 0.6).

Python's dict is also benchmarked, but only as an outside reference. The brief allows this, and it isn't one of the three structures.

## Repository layout

```
src/
  ptm_record.py         record class used by every structure
  loader.py             reads dbPTM files
  linked_list.py        structure 1
  avl_tree.py           structure 2
  hash_table.py         structure 3
  dict_baseline.py      Python dict, reference only
  main.py               command line program
data_scripts/
  generate_synthetic.py makes dbPTM-format test data
benchmarks/
  benchmark.py          timing and memory benchmark, writes CSV files
  plot_results.py       makes the figures from the CSV files
  results/              scaling.csv, range_sweep.csv, machine.txt
tests/
  test_structures.py    checks all structures give the same answers
report/
  figures/              plots used in the report
data/                   datasets (not in git apart from a small sample)
```

## Running it

Needs Python 3.9 or newer and matplotlib (`pip install -r requirements.txt`).

```bash
# make test data (or put dbPTM files in data/dbptm/)
python data_scripts/generate_synthetic.py --n 150000 --out data/synthetic_ptm.tsv

# check the three structures agree
python tests/test_structures.py

# interactive program
python src/main.py --data data/synthetic_ptm.tsv --limit 100000

# full benchmark at N = 10k, 25k, 50k and 100k, then the plots
python benchmarks/benchmark.py --data data/synthetic_ptm.tsv
python benchmarks/plot_results.py
```

The full benchmark takes several minutes. Nearly all of that is the linked list. Add `--quick` for a short test run.

## How the benchmark works

- Every structure gets the same records in the same order and answers the same queries, all generated from a fixed seed.
- Half the lookups are for sites that exist and half for sites that don't. Range queries use a 50-residue window on a random protein.
- The mixed workload is 10,000 operations: 40% lookups, 30% range queries, 15% inserts and 15% deletes.
- Times come from `time.perf_counter()` with garbage collection paused. Memory is measured in a separate run with `tracemalloc`, because tracing slows Python down a lot.
- Before timing anything, the benchmark checks that all structures return the same answers.

## Results

Measured with N = 100,000 sites on Intel64 Family 6 Model 158 Stepping 10, GenuineIntel, 12 cores, Windows 10, Python 3.11.9.

| Structure | Build (ms) | Memory (MB) | Lookup (µs) | Range (µs) | Insert (µs) | Delete (µs) | Mixed 10,000 ops (ms) |
|---|---|---|---|---|---|---|---|
| LinkedList | 28.5 | 4.6 | 17,773 | 25,717 | 23,617 | 11,680 | 198,805 |
| AVLTree | 1,550 | 13.0 | 3.7 | 5.2 | 16.4 | 15.6 | 90.1 |
| HashTable | 340 | 15.5 | 3.5 | 102 | 4.9 | 3.0 | 381 |
| PythonDict(ref) | 54.3 | 11.1 | 0.7 | 25,200 | 0.8 | 0.9 | 78,070 |

On the mixed workload the AVL tree was about 4 times faster than the hash table and about 2,207 times faster than the linked list. For exact lookups the hash table was about 1.1 times faster than the AVL tree.

All plots are in `report/figures/`, and the raw numbers are in `benchmarks/results/`.

The full write-up is in [`report/Technical_Report.pdf`](report/Technical_Report.pdf).

## Conclusion

The AVL tree is the best choice for this problem. It is the only structure that is fast at every operation, so it wins the mixed workload by a wide margin.

The hash table is the fastest for exact lookups, inserts and deletes. Because it keeps no order, a range query has to check every position and type in the window. It only beats the AVL tree on range queries when the window is a few residues wide and only one PTM type is asked for (see `report/figures/range_sweep.png`).

The linked list is the worst. Every operation scans the whole list, so the cost grows linearly with N. It only wins on build time and memory.
