# A single PTM site: one modification on one residue of one protein.
# The key is (accession, position, ptm_type) because the same residue
# can have more than one modification on it.

# Used by the AVL range query to cover every PTM type at a position.
TYPE_MIN = ""
TYPE_MAX = "\uffff"


class PTMSite:
    __slots__ = ("accession", "entry_name", "position", "ptm_type", "pmids", "window")

    def __init__(self, accession, entry_name, position, ptm_type, pmids="", window=""):
        self.accession = accession
        self.entry_name = entry_name
        self.position = position
        self.ptm_type = ptm_type
        self.pmids = pmids
        self.window = window

    def key(self):
        return (self.accession, self.position, self.ptm_type)

    def residue(self):
        # the modified residue is the middle letter of the sequence window
        if self.window:
            return self.window[len(self.window) // 2]
        return "?"

    def __repr__(self):
        return f"{self.entry_name}({self.accession}) {self.residue()}{self.position} {self.ptm_type}"
