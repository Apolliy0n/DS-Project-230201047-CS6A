# Data structure 2: AVL tree keyed on (accession, position, ptm_type).
#
# Python compares tuples element by element, so all the sites of one
# protein end up next to each other, sorted by position. A range query for
# protein X from low to high is then just the key range
# (X, low, TYPE_MIN) .. (X, high, TYPE_MAX).
#
# Same conventions as class: leaf height = 1, empty = 0,
# balance factor = height(left) - height(right).

from ptm_record import TYPE_MIN, TYPE_MAX


class Node:
    __slots__ = ("key", "record", "left", "right", "height")

    def __init__(self, key, record):
        self.key = key
        self.record = record
        self.left = None
        self.right = None
        self.height = 1


def height(node):
    if node is None:
        return 0
    return node.height


def update_height(node):
    node.height = 1 + max(height(node.left), height(node.right))


def balance_factor(node):
    return height(node.left) - height(node.right)


def rotate_right(root):
    child = root.left
    child_right = child.right

    child.right = root
    root.left = child_right

    # root is now below child, so its height has to be fixed first
    update_height(root)
    update_height(child)
    return child


def rotate_left(root):
    child = root.right
    child_left = child.left

    child.left = root
    root.right = child_left

    update_height(root)
    update_height(child)
    return child


def rebalance(node):
    update_height(node)
    balance = balance_factor(node)

    if balance > 1:
        if balance_factor(node.left) < 0:  # LR case
            node.left = rotate_left(node.left)
        return rotate_right(node)  # LL case

    if balance < -1:
        if balance_factor(node.right) > 0:  # RL case
            node.right = rotate_right(node.right)
        return rotate_left(node)  # RR case

    return node


class AVLIndex:
    name = "AVLTree"

    def __init__(self):
        self.root = None
        self.size = 0

    def __len__(self):
        return self.size

    def load(self, records):
        for record in records:
            self.insert(record)

    def insert(self, record):
        """Returns True if the site is new, False if it replaced an existing one."""
        key = record.key()
        self.was_added = False
        self.root = self._insert(self.root, key, record)
        if self.was_added:
            self.size += 1
        return self.was_added

    def _insert(self, node, key, record):
        if node is None:
            self.was_added = True
            return Node(key, record)

        if key < node.key:
            node.left = self._insert(node.left, key, record)
        elif key > node.key:
            node.right = self._insert(node.right, key, record)
        else:
            node.record = record
            return node

        return rebalance(node)

    def search(self, accession, position, ptm_type):
        key = (accession, position, ptm_type)
        node = self.root
        while node is not None:
            if key < node.key:
                node = node.left
            elif key > node.key:
                node = node.right
            else:
                return node.record
        return None

    def range_query(self, accession, low, high, ptm_type=None):
        # Non-recursive inorder traversal with a stack, like in Assignment 4.
        # Two changes: nodes below the low key are skipped along with their
        # left subtree, and we stop as soon as we pass the high key.
        low_key = (accession, low, TYPE_MIN)
        high_key = (accession, high, TYPE_MAX)

        results = []
        stack = []
        current = self.root

        while stack or current is not None:
            while current is not None:
                if current.key < low_key:
                    current = current.right
                else:
                    stack.append(current)
                    current = current.left

            if not stack:
                break

            current = stack.pop()
            if current.key > high_key:
                break

            if ptm_type is None or current.record.ptm_type == ptm_type:
                results.append(current.record)
            current = current.right

        return results

    def delete(self, accession, position, ptm_type):
        key = (accession, position, ptm_type)
        self.was_removed = False
        self.root = self._delete(self.root, key)
        if self.was_removed:
            self.size -= 1
        return self.was_removed

    def _delete(self, node, key):
        if node is None:
            return None

        if key < node.key:
            node.left = self._delete(node.left, key)
        elif key > node.key:
            node.right = self._delete(node.right, key)
        else:
            self.was_removed = True

            # zero or one child
            if node.left is None:
                return node.right
            if node.right is None:
                return node.left

            # two children: copy the inorder successor, then remove it
            successor = node.right
            while successor.left is not None:
                successor = successor.left
            node.key = successor.key
            node.record = successor.record
            node.right = self._delete_min(node.right)

        return rebalance(node)

    def _delete_min(self, node):
        if node.left is None:
            return node.right
        node.left = self._delete_min(node.left)
        return rebalance(node)

    def height(self):
        return height(self.root)

    def stats(self):
        return {"size": self.size, "height": self.height()}

    def validate(self):
        """Checks BST order, heights and balance. Used by the tests."""
        def check(node, lower, upper):
            if node is None:
                return 0
            assert lower is None or node.key > lower, "BST order broken"
            assert upper is None or node.key < upper, "BST order broken"

            left_height = check(node.left, lower, node.key)
            right_height = check(node.right, node.key, upper)

            assert node.height == 1 + max(left_height, right_height), "wrong height"
            assert abs(left_height - right_height) <= 1, "tree not balanced"
            return node.height

        check(self.root, None, None)
        return True
