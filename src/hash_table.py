# Data structure 3: hash table with open addressing and linear probing.
#
# Three arrays of the same size: keys, records, and the stored hash of each
# key (so resizing doesn't have to hash everything again). Capacity is kept
# a power of 2 so the index is just hash & (capacity - 1).
#
# Deleted slots are marked with a tombstone instead of being emptied,
# otherwise searches for keys further along the probe chain would stop early.
#
# There is no ordering in a hash table, so a range query has to check every
# (position, ptm_type) pair in the window: O(window size * number of types).

FNV_OFFSET = 0xCBF29CE484222325
FNV_PRIME = 0x100000001B3
MASK_64 = 0xFFFFFFFFFFFFFFFF


class Tombstone:
    def __repr__(self):
        return "<deleted>"


DELETED = Tombstone()


def fnv1a_hash(accession, position, type_id):
    hash_value = FNV_OFFSET
    for char in accession:
        hash_value = ((hash_value ^ ord(char)) * FNV_PRIME) & MASK_64
    hash_value = ((hash_value ^ position) * FNV_PRIME) & MASK_64
    hash_value = ((hash_value ^ type_id) * FNV_PRIME) & MASK_64
    return hash_value


class HashTableIndex:
    name = "HashTable"
    max_load = 0.6

    def __init__(self, capacity=1024):
        size = 8
        while size < capacity:
            size *= 2
        self.allocate(size)

        self.size = 0
        self.tombstones = 0
        self.resizes = 0

        # PTM types are stored as small integer ids. There are only around
        # 10-20 of them, so a plain list is enough.
        self.type_names = []
        self.types_in_order = []

    def allocate(self, capacity):
        self.capacity = capacity
        self.keys = [None] * capacity
        self.records = [None] * capacity
        self.hashes = [0] * capacity

    def __len__(self):
        return self.size

    def get_type_id(self, ptm_type, add_if_missing=False):
        for type_id in range(len(self.type_names)):
            if self.type_names[type_id] == ptm_type:
                return type_id

        if not add_if_missing:
            return -1

        self.type_names.append(ptm_type)
        self.types_in_order = sorted(
            (name, type_id) for type_id, name in enumerate(self.type_names)
        )
        return len(self.type_names) - 1

    def find_slot(self, key, hash_value):
        """Returns the index holding key, or -1 if it isn't there."""
        mask = self.capacity - 1
        index = hash_value & mask
        while True:
            slot_key = self.keys[index]
            if slot_key is None:
                return -1
            if slot_key is not DELETED and slot_key == key:
                return index
            index = (index + 1) & mask

    def resize(self, new_capacity):
        old_keys = self.keys
        old_records = self.records
        old_hashes = self.hashes

        self.allocate(new_capacity)
        self.tombstones = 0
        mask = new_capacity - 1

        for old_index in range(len(old_keys)):
            key = old_keys[old_index]
            if key is None or key is DELETED:
                continue

            hash_value = old_hashes[old_index]
            index = hash_value & mask
            while self.keys[index] is not None:
                index = (index + 1) & mask

            self.keys[index] = key
            self.records[index] = old_records[old_index]
            self.hashes[index] = hash_value

        self.resizes += 1

    def grow_if_needed(self):
        used_slots = self.size + self.tombstones + 1
        if used_slots <= self.max_load * self.capacity:
            return

        if self.size + 1 > self.max_load * self.capacity / 2:
            self.resize(self.capacity * 2)
        else:
            # mostly tombstones, so rebuilding at the same size is enough
            self.resize(self.capacity)

    def load(self, records):
        # size the table once up front instead of resizing many times
        needed = int(len(records) / self.max_load) + 1
        if self.size == 0 and needed > self.capacity:
            new_capacity = self.capacity
            while new_capacity < needed:
                new_capacity *= 2
            self.allocate(new_capacity)

        for record in records:
            self.insert(record)

    def insert(self, record):
        """Returns True if the site is new, False if it replaced an existing one."""
        type_id = self.get_type_id(record.ptm_type, add_if_missing=True)
        key = (record.accession, record.position, type_id)
        hash_value = fnv1a_hash(record.accession, record.position, type_id)
        self.grow_if_needed()

        mask = self.capacity - 1
        index = hash_value & mask
        first_tombstone = -1

        while True:
            slot_key = self.keys[index]
            if slot_key is None:
                break
            if slot_key is DELETED:
                if first_tombstone == -1:
                    first_tombstone = index
            elif slot_key == key:
                self.records[index] = record
                return False
            index = (index + 1) & mask

        # reuse a tombstone if we passed one on the way
        if first_tombstone != -1:
            index = first_tombstone
            self.tombstones -= 1

        self.keys[index] = key
        self.records[index] = record
        self.hashes[index] = hash_value
        self.size += 1
        return True

    def search(self, accession, position, ptm_type):
        type_id = self.get_type_id(ptm_type)
        if type_id == -1:
            return None

        key = (accession, position, type_id)
        index = self.find_slot(key, fnv1a_hash(accession, position, type_id))
        if index == -1:
            return None
        return self.records[index]

    def range_query(self, accession, low, high, ptm_type=None):
        if ptm_type is None:
            types_to_check = self.types_in_order
        else:
            type_id = self.get_type_id(ptm_type)
            if type_id == -1:
                return []
            types_to_check = [(ptm_type, type_id)]

        results = []
        for position in range(low, high + 1):
            for _, type_id in types_to_check:
                key = (accession, position, type_id)
                index = self.find_slot(key, fnv1a_hash(accession, position, type_id))
                if index != -1:
                    results.append(self.records[index])
        return results

    def delete(self, accession, position, ptm_type):
        type_id = self.get_type_id(ptm_type)
        if type_id == -1:
            return False

        key = (accession, position, type_id)
        index = self.find_slot(key, fnv1a_hash(accession, position, type_id))
        if index == -1:
            return False

        self.keys[index] = DELETED
        self.records[index] = None
        self.size -= 1
        self.tombstones += 1
        return True

    def probe_stats(self):
        """Average and max distance of stored keys from their home slot."""
        mask = self.capacity - 1
        total_distance = 0
        max_distance = 0
        count = 0

        for index in range(self.capacity):
            key = self.keys[index]
            if key is None or key is DELETED:
                continue
            home = self.hashes[index] & mask
            distance = (index - home) & mask
            total_distance += distance
            max_distance = max(max_distance, distance)
            count += 1

        average = total_distance / count if count else 0.0
        return average, max_distance

    def stats(self):
        average_probe, max_probe = self.probe_stats()
        return {
            "size": self.size,
            "capacity": self.capacity,
            "load_factor": round(self.size / self.capacity, 3),
            "tombstones": self.tombstones,
            "avg_probe_distance": round(average_probe, 3),
            "max_probe_distance": max_probe,
            "resizes": self.resizes,
        }
