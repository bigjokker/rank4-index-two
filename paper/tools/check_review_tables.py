"""Check the printed D4 flat list and geometry of every stored tree using integers."""
import argparse
import csv
import gzip
import io
import json
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path


PAPER = Path(__file__).resolve().parents[1]
DATA = PAPER.parent / "edition" / "data"
ORDER = [(i, j) for i in range(4) for j in range(i, 4)]
PRINCIPAL = [subset for k in range(1, 5) for subset in combinations(range(4), k)]


def load(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def det(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j * value * det([row[:j] + row[j + 1:] for row in matrix[1:]])
               for j, value in enumerate(matrix[0]) if value)


def unpack(ray):
    assert len(ray) == 10 and all(type(x) is int for x in ray)
    matrix = [[0] * 4 for _ in range(4)]
    for (i, j), x in zip(ORDER, ray):
        matrix[i][j] = matrix[j][i] = x
    return matrix


@lru_cache(None)
def check_ray(ray):
    g = unpack(ray)
    assert any(ray) and all(det([[g[i][j] for j in ix] for i in ix]) >= 0 for ix in PRINCIPAL)


@lru_cache(None)
def check_interior(total):
    g = unpack(total)
    assert all(det([row[:k] for row in g[:k]]) > 0 for k in range(1, 5))


def check_node(node):
    assert node["status"] != "TIE" or node["children"], "mixed node without a child in this edition"
    assert node["rays"], "empty ray list"
    for ray in node["rays"]:
        check_ray(tuple(ray))
    check_interior(tuple(map(sum, zip(*node["rays"]))))


def flat_csv():
    entries = load(DATA / "strict_d4/18_levels.json.gz")["children"]
    output = io.StringIO(newline="")
    rows = csv.writer(output, lineterminator="\n")
    rows.writerow(["section", "first_profile_pairs", "basis_rows", "coefficient_map_rows"])
    counts = Counter()
    for i, entry in enumerate(entries):
        assert entry["child"] == i
        basis = entry["cancelled_basis"]
        action = entry["cancelling_isometries_on_basis"][0]
        counts[tuple(map(tuple, action))] += 1
        rows.writerow([i, *[json.dumps(v, separators=(",", ":")) for v in
                            (entry["first_pairs"], basis, action)]])
    assert counts == {((0,0,1),(-4,-1,-4),(1,0,0)):2, ((0,0,1),(-2,-1,-2),(1,0,0)):2,
                      ((0,0,-1),(0,-1,0),(-1,0,0)):4, ((0,-1),(-1,0)):40, ((-2,-3),(1,2)):8}
    return output.getvalue()


def run():
    counts = Counter()
    for path in sorted(DATA.glob("*/*.json.gz")):
        if "_" in path.stem and path.parent.name == "strict_d4":
            continue
        raw = load(path)
        if path.parent.name == "proper":
            trees = [raw]
        elif path.parent.name == "strict_a4":
            trees = raw["trees"]
        elif path.parent.name == "strict_d4":
            trees = raw
        else:
            raise ValueError(path)
        for tree in trees:
            for node in tree["nodes"]:
                check_node(node)
                counts[node["status"]] += 1
    assert sum(counts.values()) == 17399 and counts["TIE"] == 7145
    assert flat_csv().encode() == (PAPER / "tables/d4_flats.csv").read_bytes()
    return {"nodes": sum(counts.values()), "mixed_nodes_with_children": counts["TIE"], "flat_sections": 56}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-flat-table", type=Path, metavar="FILE",
                        help="also write the 56 verified bases and maps as a CSV file")
    args = parser.parse_args()
    print(json.dumps(run(), sort_keys=True))
    if args.write_flat_table:
        args.write_flat_table.write_bytes(flat_csv().encode())
