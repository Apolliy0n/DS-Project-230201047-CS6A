# Command line program for the viva. Loads the PTM sites into all three
# structures and runs each query on all of them, printing the time each
# one took.
#
# Run from the repo root:
#   python src/main.py --data data/dbptm
#   python src/main.py --data data/synthetic_ptm.tsv --limit 100000

import argparse
import os
import subprocess
import sys
import time

from ptm_record import PTMSite
from loader import load_path
from linked_list import LinkedListIndex
from avl_tree import AVLIndex
from hash_table import HashTableIndex

REPO_ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")

MENU = """
1. Load dataset
2. Dataset summary
3. Look up a site
4. Range query
5. All sites of a protein
6. Insert a site
7. Delete a site
8. Structure stats
9. Run benchmark
0. Exit"""


def read_int(prompt):
    text = input(prompt).strip()
    if not text:
        return None
    try:
        return int(text)
    except ValueError:
        print("Please enter a number.")
        return None


def read_text(prompt, default=None):
    text = input(prompt).strip()
    return text if text else default


class App:
    def __init__(self):
        self.records = []
        self.data_path = None
        self.structures = []

    def load(self, path, limit=None):
        print(f"Reading {path}...")
        start = time.perf_counter()
        records, bad_lines = load_path(path, limit)
        elapsed = time.perf_counter() - start
        print(f"Read {len(records)} sites in {elapsed:.2f} s ({bad_lines} bad lines skipped)")

        if not records:
            print("Nothing was loaded.")
            return

        self.records = records
        self.data_path = path
        self.structures = []

        for structure_class in (LinkedListIndex, AVLIndex, HashTableIndex):
            structure = structure_class()
            start = time.perf_counter()
            structure.load(records)
            elapsed_ms = (time.perf_counter() - start) * 1000
            print(f"Built {structure.name} in {elapsed_ms:.1f} ms")
            self.structures.append(structure)

    def has_data(self):
        if not self.structures:
            print("Load a dataset first.")
            return False
        return True

    def run_on_all(self, operation):
        """Runs operation(structure) on each structure and prints the time.
        Returns the first structure's answer."""
        answers = []
        for structure in self.structures:
            start = time.perf_counter()
            answer = operation(structure)
            elapsed_us = (time.perf_counter() - start) * 1_000_000
            print(f"  {structure.name}: {elapsed_us:.1f} us")
            answers.append(answer)

        # all three should agree; warn if they don't
        def comparable(answer):
            if isinstance(answer, list):
                return [record.key() for record in answer]
            if isinstance(answer, PTMSite):
                return answer.key()
            return answer

        first = comparable(answers[0])
        if any(comparable(answer) != first for answer in answers[1:]):
            print("  Warning: the structures gave different answers")
        return answers[0]

    def show_summary(self):
        if not self.has_data():
            return

        sites_per_protein = {}
        sites_per_type = {}
        protein_names = {}
        for record in self.records:
            sites_per_protein[record.accession] = sites_per_protein.get(record.accession, 0) + 1
            sites_per_type[record.ptm_type] = sites_per_type.get(record.ptm_type, 0) + 1
            protein_names[record.accession] = record.entry_name

        print(f"\n{len(self.records)} sites on {len(sites_per_protein)} proteins")
        print("\nSites by PTM type:")
        for ptm_type, count in sorted(sites_per_type.items(), key=lambda item: -item[1]):
            print(f"  {ptm_type}: {count}")

        print("\nMost modified proteins:")
        top_proteins = sorted(sites_per_protein.items(), key=lambda item: -item[1])[:5]
        for accession, count in top_proteins:
            print(f"  {accession} ({protein_names[accession]}): {count} sites")

    def look_up_site(self):
        if not self.has_data():
            return
        accession = read_text("Accession: ")
        position = read_int("Position: ")
        ptm_type = read_text("PTM type (default Phosphorylation): ", "Phosphorylation")
        if not accession or position is None:
            return

        print()
        record = self.run_on_all(lambda s: s.search(accession, position, ptm_type))
        if record is None:
            print("Not found.")
        else:
            print(f"Found: {record}")
            print(f"Window: {record.window}  PMIDs: {record.pmids}")

    def range_query(self, whole_protein=False):
        if not self.has_data():
            return
        accession = read_text("Accession: ")
        if not accession:
            return

        if whole_protein:
            low, high, ptm_type = 1, 5000, None
        else:
            low = read_int("From residue: ")
            high = read_int("To residue: ")
            ptm_type = read_text("PTM type (leave blank for all): ")
            if low is None or high is None:
                return

        print()
        results = self.run_on_all(lambda s: s.range_query(accession, low, high, ptm_type))
        print(f"{len(results)} sites found")
        for record in results[:40]:
            print(f"  {record.residue()}{record.position} {record.ptm_type}")
        if len(results) > 40:
            print(f"  ...and {len(results) - 40} more")

    def insert_site(self):
        if not self.has_data():
            return
        accession = read_text("Accession: ")
        entry_name = read_text("Entry name (default NEW_HUMAN): ", "NEW_HUMAN")
        position = read_int("Position: ")
        ptm_type = read_text("PTM type (default Phosphorylation): ", "Phosphorylation")
        if not accession or position is None:
            return

        record = PTMSite(accession, entry_name, position, ptm_type)
        print()
        is_new = self.run_on_all(lambda s: s.insert(record))
        if is_new:
            print("Site added.")
            self.records.append(record)
        else:
            print("Site already existed, record replaced.")

    def delete_site(self):
        if not self.has_data():
            return
        accession = read_text("Accession: ")
        position = read_int("Position: ")
        ptm_type = read_text("PTM type (default Phosphorylation): ", "Phosphorylation")
        if not accession or position is None:
            return

        print()
        was_deleted = self.run_on_all(lambda s: s.delete(accession, position, ptm_type))
        if was_deleted:
            print("Site deleted.")
            key = (accession, position, ptm_type)
            self.records = [record for record in self.records if record.key() != key]
        else:
            print("Site not found.")

    def show_stats(self):
        if not self.has_data():
            return
        for structure in self.structures:
            print(f"{structure.name}: {structure.stats()}")

    def run_benchmark(self):
        if not self.data_path:
            print("Load a dataset first.")
            return
        answer = read_text("Quick run? (y/n, default y): ", "y")
        command = [
            sys.executable,
            os.path.join(REPO_ROOT, "benchmarks", "benchmark.py"),
            "--data", self.data_path,
        ]
        if answer.lower() != "n":
            command.append("--quick")
        subprocess.run(command)
        print("To make the plots: python benchmarks/plot_results.py")

    def run(self):
        actions = {
            "2": self.show_summary,
            "3": self.look_up_site,
            "4": self.range_query,
            "5": lambda: self.range_query(whole_protein=True),
            "6": self.insert_site,
            "7": self.delete_site,
            "8": self.show_stats,
            "9": self.run_benchmark,
        }

        while True:
            print(MENU)
            choice = input("Choice: ").strip()

            if choice == "0":
                break
            elif choice == "1":
                path = read_text("File or folder path: ")
                limit = read_int("Max sites to load (blank for all): ")
                if path:
                    self.load(path, limit)
            elif choice in actions:
                actions[choice]()
            else:
                print("Invalid choice.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", help="dataset file or folder to load at start")
    parser.add_argument("--limit", type=int, help="maximum number of sites to load")
    args = parser.parse_args()

    app = App()
    if args.data:
        app.load(args.data, args.limit)

    try:
        app.run()
    except (KeyboardInterrupt, EOFError):
        print()


if __name__ == "__main__":
    main()
