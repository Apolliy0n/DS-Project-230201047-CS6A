# Python's built-in dict with the same interface as the other structures.
# This is only an external reference (the brief allows one), not one of
# the three structures being compared. The tests also use it as the
# "known correct" answer.

from ptm_record import PTMSite


class DictBaseline:
    name = "PythonDict(ref)"

    def __init__(self):
        self.table = {}

    def __len__(self):
        return len(self.table)

    def load(self, records):
        for record in records:
            self.table[record.key()] = record

    def insert(self, record):
        is_new = record.key() not in self.table
        self.table[record.key()] = record
        return is_new

    def search(self, accession, position, ptm_type):
        return self.table.get((accession, position, ptm_type))

    def range_query(self, accession, low, high, ptm_type=None):
        results = []
        for (record_accession, record_position, record_type), record in self.table.items():
            if (record_accession == accession
                    and low <= record_position <= high
                    and (ptm_type is None or record_type == ptm_type)):
                results.append(record)
        results.sort(key=PTMSite.key)
        return results

    def delete(self, accession, position, ptm_type):
        return self.table.pop((accession, position, ptm_type), None) is not None

    def stats(self):
        return {"size": len(self.table)}
