# Data structure 1: unsorted singly linked list (the baseline).
# Nothing is ordered, so search, range query and delete all walk the
# whole list: O(n). Bulk loading is O(1) per record since we just prepend.

from ptm_record import PTMSite


class Node:
    __slots__ = ("record", "next")

    def __init__(self, record, next_node=None):
        self.record = record
        self.next = next_node


class LinkedListIndex:
    name = "LinkedList"

    def __init__(self):
        self.head = None
        self.size = 0

    def __len__(self):
        return self.size

    def load(self, records):
        # input is already deduplicated, so no need to check for duplicates
        for record in records:
            self.head = Node(record, self.head)
            self.size += 1

    def insert(self, record):
        """Returns True if the site is new, False if it replaced an existing one."""
        current = self.head
        while current is not None:
            existing = current.record
            if (existing.position == record.position
                    and existing.accession == record.accession
                    and existing.ptm_type == record.ptm_type):
                current.record = record
                return False
            current = current.next

        self.head = Node(record, self.head)
        self.size += 1
        return True

    def search(self, accession, position, ptm_type):
        current = self.head
        while current is not None:
            record = current.record
            # position is checked first since it's the cheapest comparison
            if (record.position == position
                    and record.accession == accession
                    and record.ptm_type == ptm_type):
                return record
            current = current.next
        return None

    def range_query(self, accession, low, high, ptm_type=None):
        results = []
        current = self.head
        while current is not None:
            record = current.record
            if (low <= record.position <= high
                    and record.accession == accession
                    and (ptm_type is None or record.ptm_type == ptm_type)):
                results.append(record)
            current = current.next

        # sort so the output matches the AVL tree's order
        results.sort(key=PTMSite.key)
        return results

    def delete(self, accession, position, ptm_type):
        previous = None
        current = self.head
        while current is not None:
            record = current.record
            if (record.position == position
                    and record.accession == accession
                    and record.ptm_type == ptm_type):
                if previous is None:
                    self.head = current.next
                else:
                    previous.next = current.next
                self.size -= 1
                return True
            previous = current
            current = current.next
        return False

    def stats(self):
        return {"size": self.size}
