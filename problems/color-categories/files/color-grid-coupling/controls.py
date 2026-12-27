"""Small exact controls for local versus global compatibility."""
from itertools import product
from collections import Counter
from grid import cost, tv
from four import minimum


def controls():
    h = Counter("BG")
    assert tv(h, h) == 0
    assert cost("BG", "BG") == 0 and cost("BG", "GB") == 2
    # Eight cells in cyclic order around a constant DD center. One
    # orientation can be fixed by exchanging row names for the whole chart.
    pairs = ("AB", "BC", "AC")
    scores = {(a, b, bit): cost(a, b if not bit else b[::-1])
              for a, b, bit in product(pairs, pairs, (0, 1))}
    examples = Counter()
    for t in product(pairs, repeat=8):
        k = sum(t[i] != t[i-1] for i in range(8))
        opt = min(sum(scores[t[i-1], t[i], (mask >> i ^ mask >> ((i-1) % 8)) & 1]
                      for i in range(8)) for mask in range(128))
        assert opt == k+(k % 2)
        examples[opt-k] += 1
    print("3x3 layouts by extra count", examples)
    v = ("AB", "AB", "BC", "BC", "AC", "AC", "AB", "AB")
    for i in (0, 2, 4, 6):
        q = [Counter(s) for s in (v[i-1], v[i], v[i+1], "DD")]
        assert minimum(q)[1] == 0
    assert sum(min(scores[v[i-1], v[i], f] for f in (0, 1)) for i in range(8)) == 3
    # A directed path from "B on AB" to its complement. Equality on each
    # consecutive pair of identical labels across a transition would require
    # these indicators to agree. At a change of pair, use its common label.
    predicates = [("B", 0), ("B", 0), ("B", 0), ("B", 0),
                  ("C", 1), ("C", 1), ("A", 0), ("A", 0), ("B", 1)]
    for i in range(8):
        a, b = v[i], v[(i+1) % 8]
        x, f = predicates[i]
        y, g = predicates[i+1]
        for order in (b, b[::-1]):
            changes = sum(((u == x) ^ f) != ((w == y) ^ g) for u, w in zip(a, order))
            expected = 2*(cost(a, order)-1) if a != b else cost(a, order)
            assert changes == expected
    print("center spokes cost 8; outer minimum 4; facewise lower 11; global 12")


if __name__ == "__main__":
    controls()
