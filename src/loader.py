# Reads dbPTM files. They are tab separated with no header:
# entry_name, accession, position, ptm_type, pmids, sequence_window
# The synthetic generator writes the same format.

import os
import random

from ptm_record import PTMSite


def parse_line(line):
    columns = line.rstrip("\r\n").split("\t")
    if len(columns) < 4:
        # some copies of the files use spaces instead of tabs; no column
        # contains a space, so splitting on whitespace is safe
        columns = line.split()
    if len(columns) < 4:
        return None

    try:
        position = int(columns[2])
    except ValueError:
        return None

    entry_name = columns[0].strip()
    accession = columns[1].strip()
    ptm_type = columns[3].strip()
    pmids = columns[4].strip() if len(columns) > 4 else ""
    window = columns[5].strip() if len(columns) > 5 else ""

    if not accession or not ptm_type or position <= 0:
        return None

    return PTMSite(accession, entry_name, position, ptm_type, pmids, window)


def load_file(path):
    records = []
    bad_lines = 0
    seen_keys = set()  # only used to skip duplicate lines while reading

    with open(path, "r", encoding="utf-8", errors="replace") as file:
        for line in file:
            if not line.strip() or line.startswith("#"):
                continue

            record = parse_line(line)
            if record is None:
                bad_lines += 1
                continue

            if record.key() in seen_keys:
                continue
            seen_keys.add(record.key())
            records.append(record)

    return records, bad_lines


def load_path(path, limit=None):
    """Load one file, or every data file in a folder. dbPTM's downloads
    have no extension (e.g. "Phosphorylation"), so those count too."""
    if os.path.isdir(path):
        files = []
        for name in sorted(os.listdir(path)):
            full_path = os.path.join(path, name)
            extension = os.path.splitext(name)[1].lower()
            if os.path.isfile(full_path) and extension in ("", ".txt", ".tsv"):
                files.append(full_path)
    else:
        files = [path]

    all_records = []
    total_bad = 0
    seen_keys = set()

    for file_path in files:
        records, bad_lines = load_file(file_path)
        total_bad += bad_lines
        for record in records:
            if record.key() not in seen_keys:
                seen_keys.add(record.key())
                all_records.append(record)

    if limit:
        all_records = all_records[:limit]
    return all_records, total_bad


def shuffled(records, seed=42):
    # fixed seed so every run uses the same order
    result = list(records)
    random.Random(seed).shuffle(result)
    return result
