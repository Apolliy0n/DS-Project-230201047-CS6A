# Generates a synthetic PTM dataset in the same format as dbPTM, so the
# project can be tested at larger sizes than the real file.
#
# I tried to keep it close to real data:
#   - protein lengths are log-normal (median around 400 residues)
#   - a few proteins have lots of sites, most have only a few
#   - PTM types are weighted roughly like dbPTM, phosphorylation the most
#   - the residue matches the PTM type (S/T/Y for phospho, K for acetyl, etc.)
#
# Usage:
#   python data_scripts/generate_synthetic.py --n 150000 --out data/synthetic_ptm.tsv

import argparse
import math
import os
import random
import string

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"

# (ptm type, weight, residues it can occur on)
PTM_TYPES = [
    ("Phosphorylation", 0.55, "STY"),
    ("Ubiquitination", 0.15, "K"),
    ("Acetylation", 0.10, "K"),
    ("Succinylation", 0.05, "K"),
    ("Methylation", 0.04, "RK"),
    ("N-linked Glycosylation", 0.04, "N"),
    ("O-linked Glycosylation", 0.02, "ST"),
    ("Sumoylation", 0.02, "K"),
    ("Malonylation", 0.01, "K"),
    ("S-nitrosylation", 0.01, "C"),
    ("Palmitoylation", 0.01, "C"),
]

SPECIES = ["HUMAN", "MOUSE", "RAT", "YEAST", "ARATH", "DROME", "BOVIN"]


def make_accession(rng, used_accessions):
    # looks like a UniProt accession, e.g. P31749
    letters_and_digits = string.ascii_uppercase + string.digits
    while True:
        accession = (
            rng.choice("OPQ")
            + rng.choice(string.digits)
            + "".join(rng.choice(letters_and_digits) for _ in range(3))
            + rng.choice(string.digits)
        )
        if accession not in used_accessions:
            used_accessions.add(accession)
            return accession


def make_entry_name(rng):
    gene = "".join(rng.choice(string.ascii_uppercase) for _ in range(3))
    gene += str(rng.randint(1, 9))
    return f"{gene}_{rng.choice(SPECIES)}"


def make_window(rng, centre_residue):
    left = "".join(rng.choice(AMINO_ACIDS) for _ in range(10))
    right = "".join(rng.choice(AMINO_ACIDS) for _ in range(10))
    return left + centre_residue + right


def generate(n, seed=7):
    rng = random.Random(seed)
    type_names = [ptm[0] for ptm in PTM_TYPES]
    type_weights = [ptm[1] for ptm in PTM_TYPES]
    residues_for_type = {ptm[0]: ptm[2] for ptm in PTM_TYPES}

    used_accessions = set()
    seen_keys = set()
    rows = []

    while len(rows) < n:
        accession = make_accession(rng, used_accessions)
        entry_name = make_entry_name(rng)
        length = int(rng.lognormvariate(math.log(400), 0.6))
        length = max(50, min(5000, length))
        site_count = min(length, int(rng.paretovariate(1.3) * 3))

        for _ in range(site_count):
            ptm_type = rng.choices(type_names, type_weights)[0]
            position = rng.randint(1, length)
            key = (accession, position, ptm_type)
            if key in seen_keys:
                continue
            seen_keys.add(key)

            pmid = str(rng.randint(10_000_000, 39_000_000))
            window = make_window(rng, rng.choice(residues_for_type[ptm_type]))
            rows.append((entry_name, accession, position, ptm_type, pmid, window))

            if len(rows) >= n:
                break

    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=150_000)
    parser.add_argument("--out", default="data/synthetic_ptm.tsv")
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()

    rows = generate(args.n, args.seed)

    folder = os.path.dirname(args.out)
    if folder:
        os.makedirs(folder, exist_ok=True)

    with open(args.out, "w", encoding="utf-8") as file:
        for row in rows:
            file.write("\t".join(str(value) for value in row) + "\n")

    protein_count = len({row[1] for row in rows})
    print(f"Wrote {len(rows)} sites on {protein_count} proteins to {args.out}")


if __name__ == "__main__":
    main()
