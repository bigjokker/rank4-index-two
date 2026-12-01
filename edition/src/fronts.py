"""Exact certificate arithmetic for signed profiles in a rank-four cone."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt

import numpy as np
from flint import fmpz_mat


UP = tuple((i, j) for i in range(4) for j in range(i, 4))
SIGNS = {(0, 0, 0, 1): 1, (1, 1, 1, 0): 1, (0, 0, 1, 0): -1, (1, 1, 0, 1): -1}


def array(rows):
    return np.asarray(rows, dtype=object)


def mat(data):
    return fmpz_mat(data.tolist())


@lru_cache(maxsize=4000)
def expand(ray):
    q = np.zeros((4, 4), dtype=object)
    for v, (i, j) in zip(ray, UP, strict=True):
        q[i, j] = q[j, i] = v
    return q


def adj(q):
    m = mat(q)
    d = int(m.det())
    assert d
    return array([[int(v) for v in row] for row in (m.inv() * d).tolist()]), d


def square_coordinates(x):
    return tuple(int(x[i]) * int(x[j]) * (1 if i == j else 2) for i, j in UP)


def form_key(q):
    return tuple(tuple(int(v) for v in row) for row in q)


@lru_cache(maxsize=5000)
def projections(key):
    """Integer numerators of all prefix Schur complements, with positive denominators."""
    q = array(key)
    result = []
    for k in range(1, len(q) + 1):
        if k == len(q):
            g, d = q, 1
        else:
            inverse, d = adj(q[k:, k:])
            g = d * q[:k, :k] - q[:k, k:] @ inverse @ q[k:, :k]
        assert d > 0 and g[-1, -1] > 0
        result.append((g.tolist(), d))
    return result


def vectors(key, limit, parity=None):
    """Enumerate a positive ellipsoid, optionally in one class modulo two."""
    levels = projections(key)
    step = 2 if parity is not None else 1

    def visit(prefix):
        j = len(prefix)
        if j == len(key):
            yield prefix
            return
        g, d = levels[j]
        a = g[j][j]
        b = sum(g[j][i] * x for i, x in enumerate(prefix))
        c = sum(x * y * g[i][k] for i, x in enumerate(prefix) for k, y in enumerate(prefix))
        disc = b * b + a * (limit * d - c)
        if disc < 0:
            return
        radius = isqrt(disc)
        lo, hi = -((b + radius) // a), (radius - b) // a
        if parity is not None:
            lo += (parity[j] - lo) % 2
        for z in range(lo, hi + 1, step):
            yield from visit((*prefix, z))

    yield from visit(())


@lru_cache(maxsize=4000)
def exclusive(key, limit):
    return tuple(x for parity in SIGNS for x in vectors(key, limit, parity))


@lru_cache(maxsize=2000)
def kernel_isometries(key):
    h = array(key)
    columns = []
    for i in range(len(h)):
        bound = key[i][i]
        columns.append([array(x) for x in vectors(key, bound) if array(x) @ h @ array(x) == bound])
    maps = []

    def extend(cols):
        j = len(cols)
        if j == len(h):
            u = array(cols).T
            assert abs(mat(u).det()) == 1
            maps.append(u)
            return
        for x in columns[j]:
            if all(y @ h @ x == h[i, j] for i, y in enumerate(cols)):
                extend([*cols, x])

    extend([])
    return maps


def transforms(k):
    """The entire kernel followed by its distinct index-two sublattices."""
    rank = k.shape[1]
    yield k, (np.zeros(4, dtype=object),)
    for bits in product(range(2), repeat=rank):
        if not any(bits):
            continue
        p = bits.index(1)
        t = np.eye(rank, dtype=object)
        t[p] = bits
        t[p, p] = 2
        yield k @ t, (np.zeros(4, dtype=object), k[:, p])


def pair_pieces(forms, k, plus, minus):
    """Prove joint cancellation by affine polynomial identities on the entire kernel."""
    if len(plus) != len(minus):
        return False
    if not plus:
        return True
    total = sum(forms)
    for step, shifts in transforms(k):
        restricted = step.T @ forms @ step
        h = sum(restricted)
        inverse, den = adj(h)
        choices = [u for u in kernel_isometries(form_key(h)) if np.array_equal(u.T @ restricted @ u, restricted)]
        remaining = [x + d for x in minus for d in shifts]
        for x in (v + d for v in plus for d in shifts):
            for i, y in enumerate(remaining):
                for u in choices:
                    # U maps coordinates at y into coordinates at x.
                    offset = inverse @ (u.T @ step.T @ total @ x - step.T @ total @ y)
                    if np.any(offset % den):
                        continue
                    moved = y + step @ (offset // den)
                    if (np.array_equal(x @ forms @ x, moved @ forms @ moved)
                        and np.array_equal(u.T @ step.T @ forms @ x, step.T @ forms @ moved)):
                        break
                else:
                    continue
                remaining.pop(i)
                break
            else:
                break
        if not remaining:
            return True
    return False


def cancel(forms, indices, lows, highs, stats):
    total = sum(forms[j] for j in indices)
    q = mat(total)
    h, u = q.hnf(transform=True)
    rank = q.rank()
    assert 0 < rank < 4 and abs(u.det()) == 1 and u * q == h
    basis = array([[int(v) for v in row] for row in u.transpose().tolist()])
    k = 2 * basis[:, rank:]
    assert all(not np.any(forms[j] @ k) for j in indices)
    restricted = form_key(basis[:, :rank].T @ total @ basis[:, :rank])
    inv = array([[int(v) for v in row] for row in u.transpose().inv().tolist()])
    chunks = defaultdict(lambda: {1: [], -1: []})
    for parity, sign in SIGNS.items():
        p = inv @ array(parity) % 2
        for y in vectors(restricted, sum(highs), tuple(p[:rank])):
            x = basis @ array([*y, *p[rank:]])
            levels = tuple(x @ forms[j] @ x for j in indices)
            if all(lo <= v <= hi for lo, v, hi in zip(lows, levels, highs)):
                chunks[levels][sign].append(x)
    for lev, sides in chunks.items():
        assert pair_pieces(forms, k, sides[1], sides[-1]), ("affine fibres", indices, lev)
        stats["nonempty_fibre_groups"] += 1
    stats["singular_slices"] += 1


def maximal_boxes(anchors, floor):
    # Each box excludes domination by the processed anchors on their singular coordinates.
    open_boxes = {()}
    for a in anchors:
        candidates = set()
        for j, low in floor.items():
            if low >= a[j]:
                continue
            for box in open_boxes:
                b = dict(box)
                b[j] = min(b.get(j, a[j] - 1), a[j] - 1)
                candidates.add(tuple(sorted(b.items())))
        open_boxes = {b for b in candidates if not any(
            t != b and all(dict(b).get(j, float("inf")) <= hi for j, hi in t) for t in candidates)}
    return [dict(x) for x in open_boxes]


def check_front(node, stats):
    rays = tuple(map(tuple, node["rays"]))
    forms = array([expand(r) for r in rays])
    ranks = [mat(q).rank() for q in forms]
    floor = {int(j): v for j, v in node["floors"].items()}
    assert set(floor) == {j for j, rank in enumerate(ranks) if rank < 4}
    for j, low in floor.items():
        assert low >= 0
        if low:
            cancel(forms, [j], [0], [low - 1], stats)
    anchors = {tuple(p): count for p, count in node["anchors"]}
    assert anchors and all(c and all(p[j] >= val for j, val in floor.items()) for p,c in anchors.items())
    boxes = [dict(b) for b in node["boxes"]]
    for bound in maximal_boxes(anchors, floor):
        assert any(all(j in bound and bound[j] <= hi for j,hi in b.items()) for b in boxes)
    points = set(exclusive(form_key(sum(forms)), max(map(sum, anchors))))
    for j, rank in enumerate(ranks):
        if rank == 4:
            points.update(exclusive(form_key(forms[j]), max(a[j] for a in anchors)))
    for box in boxes:
        assert box and set(box) <= floor.keys()
        ids = list(box)
        q = sum(forms[j] for j in ids)
        lows, highs = [floor[j] for j in ids], list(box.values())
        if mat(q).rank() < 4:
            cancel(forms, ids, lows, highs, stats)
            continue
        for x in exclusive(form_key(q), sum(highs)):
            z = array(x)
            if all(lo <= z @ forms[j] @ z <= hi for j,lo,hi in zip(ids,lows,highs)):
                points.add(x)
    counts = Counter()
    witnesses = {}
    ray_matrix = array(rays)
    for x in points:
        row = square_coordinates(x)
        profile = tuple(ray_matrix @ array(row))
        counts[profile] += SIGNS[tuple(v % 2 for v in x)]
        witnesses[profile] = row
    assert all(counts[p] == c for p,c in anchors.items())
    minimal = {}
    for p in sorted(p for p,c in counts.items() if c):
        if not any(all(a <= b for a,b in zip(other, p)) for other in minimal):
            minimal[p] = counts[p]
    assert minimal == {tuple(p): c for p,c in node["front"]}
    stats["signed_fronts"] += 1
    stats["finite_vectors"] += len(points)
    return {p: (c, witnesses[p]) for p,c in minimal.items()}
