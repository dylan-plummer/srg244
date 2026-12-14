"""Independent graph6 decoder and exhaustive SRG check. Standard library only."""
from pathlib import Path
from collections import Counter
from hashlib import sha256
from sys import argv


def check(line):
    if line[:4] != b"~?Bs" or len(line) != 4 + 244*243//12:
        raise ValueError("Expected a headerless graph6 record of order 244")
    if not all(63 <= c <= 126 for c in line):
        raise ValueError("Invalid graph6 character")
    bits = (((c-63) >> k) & 1 for c in line[4:] for k in range(5, -1, -1))
    adj = [0] * 244
    for j in range(244):
        for i in range(j):
            if next(bits):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    if next(bits, None) is not None:
        raise ValueError("Trailing data")
    for i, row in enumerate(adj):
        if row.bit_count() != 108 or row & (1 << i):
            raise ValueError(f"Invalid neighborhood at {i}")
    counts = Counter()
    for i, row in enumerate(adj):
        for j in range(i):
            edge = (row >> j) & 1
            common = (row & adj[j]).bit_count()
            if common != (42 if edge else 52):
                raise ValueError(f"Pair {j},{i} has {common} common neighbors")
            counts[edge] += 1
    if counts != {1: 13176, 0: 16470}:
        raise ValueError(f"Unexpected edge counts {counts}")
    return adj


def local_cliques(adj):
    """Count triangles in each neighborhood in increasing vertex order."""
    counts = []
    for v, neighbours in enumerate(adj):
        # K4s at v correspond to triangles in its neighborhood.
        left = neighbours
        triangles = 0
        while left:
            bit = left & -left
            left ^= bit
            common = left & adj[bit.bit_length() - 1]
            while common:
                bit = common & -common
                common ^= bit
                triangles += (common & adj[bit.bit_length() - 1]).bit_count()
        counts.append(triangles)
    return tuple(sorted(counts))


def main():
    for filename in argv[1:] or [Path(__file__).resolve().parent.parent / "graphs" / "srg244_108_42_52.g6"]:
        raw = Path(filename).read_bytes()
        lines = raw.splitlines()
        if not lines:
            raise ValueError("Empty input")
        signatures = {local_cliques(check(line)) for line in lines}
        print(f"{Path(filename).name}   {sha256(raw).hexdigest()}")
        print(f"PASS   {len(lines)} graph(s) with parameters (244,108,42,52)")
        print("Per graph   244 degrees   13176 edges   16470 nonedges")
        print(f"Distinct K4 incidence multisets   {len(signatures)}")
        if Path(filename).name == "family.g6" and len(signatures) != 24:
            raise ValueError("Expected 24 different K4 incidence multisets")


if __name__ == "__main__":
    main()
