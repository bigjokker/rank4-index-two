"""Verify all face transports, mark orbits and elementary first-shell decisions."""
from collections import Counter
from itertools import combinations, product

import numpy as np

from fronts import array, form_key, kernel_isometries, mat, square_coordinates, vectors
from sections import all_faces


PERFECT = {
    "A4": ((2,-1,0,0),(-1,2,-1,0),(0,-1,2,-1),(0,0,-1,2)),
    "D4": ((2,-1,0,0),(-1,2,-1,-1),(0,-1,2,0),(0,-1,0,2)),
}


def line(rows):
    v = tuple(int(t) for t in rows)
    return v if next(t for t in v if t)>0 else tuple(-t for t in v)


def rank_one(v):
    return tuple(a*v[j] for i,a in enumerate(v) for j in range(i,len(v)))


def square_box(lines, mark):
    """All vectors attaining the coordinatewise smallest possible ray norms."""
    bits = array([(mark >> i)&1 for i in range(4)])
    b = array(lines)
    low = b @ bits % 2
    basis = next(ix for ix in combinations(range(len(lines)),4) if mat(b[list(ix)]).det())
    block = mat(b[list(basis)]).inv()
    hits = 0
    for values in product(*[(-1,1) if low[j] else (0,) for j in basis]):
        x = block * mat(array(values).reshape(4,1))
        if any(t.denominator!=1 for t in x.entries()):
            continue
        z = array([int(t) for t in x.entries()])
        if np.array_equal(z%2,bits) and np.array_equal(abs(b@z),low):
            hits += 1
    assert hits > 0
    return tuple(low),hits


def covered(data, transports):
    cells = {c["native_cell"]:tuple(map(tuple,c["native_lines"])) for c in data["cells"]}
    assert len(cells)==18
    by_chart = Counter()
    for name, g in PERFECT.items():
        all_short = list(vectors(g,2))
        assert all(x==(0,0,0,0) or array(x)@array(g)@array(x)==2 for x in all_short)
        lines = sorted({line(x) for x in all_short if any(x)})
        rays = tuple(rank_one(v) for v in lines)
        lookup = {r:i for i,r in enumerate(rays)}
        sets = {tuple(sorted(lookup[r] for r in face)) for face in all_faces(rays)}
        positive = {s for s in sets if len(s)>=4 and mat(array([lines[j] for j in s])).rank()==4}
        actual = set()
        for n,idx,c,u in transports:
            if name!=n:
                continue
            key = tuple(idx)
            assert key not in actual and abs(mat(array(u)).det())==1
            assert set(lines[i] for i in idx)=={line(v) for v in array(cells[c])@array(u)}
            actual.add(key)
        assert actual==positive
        by_chart[name] = len(actual)
    assert by_chart=={"A4":728,"D4":2813}
    assert len(transports)==sum(by_chart.values())
    marks = data["marks"]
    assert len({v["name"] for v in marks})==len(marks)==293
    result = Counter()
    for record in data["cells"]:
        c = record["native_cell"]
        lines = cells[c]
        b = array(lines)
        autos = [u for u in kernel_isometries(form_key(b.T@b))
                 if {line(v) for v in b@u}==set(lines)]
        assert len(autos)==record["stabilizer_order"]
        actions = set()
        bitrows = array([[(n>>i)&1 for i in range(4)] for n in range(16)])
        for u in autos:
            actions.add(tuple(((bitrows@u.T)%2)@array([1,2,4,8])))
        trials = [r for r in marks if r["cell"]==c]
        seen = set()
        first = {n:square_box(lines,n) for n in range(1,16)} if record["proper"] else {}
        for r in trials:
            p,q = r["marks"]
            assert r["name"]==f"c{c:02}_{p:02}_{q:02}"
            orbit = {tuple(sorted((a[p],a[q]))) for a in actions}
            assert len(orbit)==r["orbit_size"] and not seen.intersection(orbit)
            seen.update(orbit)
            if first:
                (x,a),(y,b) = first[p],first[q]
                diff = [s-t for s,t in zip(x,y)]
                # No tie at a positive weight, or unequal signed counts whenever it ties.
                comparable = (min(diff)>=0 or max(diff)<=0) and any(diff)
                excluded = comparable or a!=b
                assert excluded==(r["outcome"]=="EXCLUDED_FIRST_SHELL")
                result["first_shell" if excluded else "tree_roots"] += 1
            else:
                assert r["outcome"]=="STRICT_CHART_THEOREM"
                result["strict_references"] += 1
        assert seen==set(combinations(range(1,16),2))
    return dict(positive_faces=by_chart, classes=len(cells), **result)
