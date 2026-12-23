# Runs the same random inserts, searches, range queries and deletes on all
# three structures and on Python's dict, and checks every answer matches.
# Also checks the AVL tree is still valid every 500 operations.
#
# Run from the repo root:  python tests/test_structures.py

import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from ptm_record import PTMSite
from linked_list import LinkedListIndex
from avl_tree import AVLIndex
from hash_table import HashTableIndex
from dict_baseline import DictBaseline

PTM_TYPES = ["Phosphorylation", "Acetylation", "Ubiquitination", "Methylation"]

# only 40 proteins, so the same keys come up often
PROTEINS = [f"P{number:05d}" for number in range(40)]


def random_site(rng):
    return PTMSite(rng.choice(PROTEINS), "X_HUMAN", rng.randint(1, 300), rng.choice(PTM_TYPES))


def random_key(rng):
    return rng.choice(PROTEINS), rng.randint(1, 300), rng.choice(PTM_TYPES)


def keys_of(records):
    return [record.key() for record in records]


def test_random_operations(operation_count=6000, seed=1):
    rng = random.Random(seed)
    structures = [LinkedListIndex(), AVLIndex(), HashTableIndex(capacity=8)]
    reference = DictBaseline()

    starting_sites = []
    seen_keys = set()
    while len(starting_sites) < 1500:
        site = random_site(rng)
        if site.key() not in seen_keys:
            seen_keys.add(site.key())
            starting_sites.append(site)

    for structure in structures + [reference]:
        structure.load(starting_sites)

    for step in range(operation_count):
        choice = rng.random()

        if choice < 0.30:
            site = random_site(rng)
            expected = reference.insert(site)
            for structure in structures:
                assert structure.insert(site) == expected, f"{structure.name} insert, step {step}"

        elif choice < 0.55:
            key = random_key(rng)
            expected = reference.search(*key)
            for structure in structures:
                assert structure.search(*key) is expected, f"{structure.name} search, step {step}"

        elif choice < 0.80:
            accession = rng.choice(PROTEINS)
            low = rng.randint(1, 300)
            high = low + rng.randint(0, 120)
            ptm_type = rng.choice(PTM_TYPES + [None])
            expected = keys_of(reference.range_query(accession, low, high, ptm_type))
            for structure in structures:
                result = keys_of(structure.range_query(accession, low, high, ptm_type))
                assert result == expected, f"{structure.name} range, step {step}"

        else:
            key = random_key(rng)
            expected = reference.delete(*key)
            for structure in structures:
                assert structure.delete(*key) == expected, f"{structure.name} delete, step {step}"

        if step % 500 == 0:
            structures[1].validate()
            for structure in structures:
                assert len(structure) == len(reference), f"{structure.name} size, step {step}"

    structures[1].validate()

    # edge cases
    for structure in structures:
        assert structure.search("MISSING", 1, "Phosphorylation") is None
        assert structure.search(PROTEINS[0], 1, "UnknownType") is None
        assert structure.delete("MISSING", 1, "Phosphorylation") is False
        assert structure.range_query("MISSING", 1, 10) == []
        assert structure.range_query(PROTEINS[0], 50, 10) == []  # low > high

    print(f"Passed: {operation_count} random operations, all structures agree "
          f"(size {len(reference)}, AVL height {structures[1].height()})")


def test_empty_structures():
    for structure in [LinkedListIndex(), AVLIndex(), HashTableIndex()]:
        assert len(structure) == 0
        assert structure.search("P1", 1, "Phosphorylation") is None
        assert structure.delete("P1", 1, "Phosphorylation") is False
        assert structure.range_query("P1", 1, 100) == []
    print("Passed: empty structure edge cases")


if __name__ == "__main__":
    test_empty_structures()
    test_random_operations(seed=1)
    test_random_operations(seed=99)
