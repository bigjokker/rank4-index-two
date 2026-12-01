"""Recover all necessary co-minimum sections directly in physical Gram space."""
from functools import lru_cache
from math import gcd, lcm

import cdd.gmp as cdd


def primitive(values):
    den = lcm(*(v.denominator for v in values))
    row = [int(v * den) for v in values]
    div = gcd(*row)
    return tuple(v // div for v in row)


def dot(x, y):
    return sum(a * b for a,b in zip(x,y))


@lru_cache(maxsize=2500)
def constraints(rays):
    gen = cdd.matrix_from_array([[0,*r] for r in rays], rep_type=cdd.RepType.GENERATOR)
    h = cdd.copy_inequalities(cdd.polyhedron_from_matrix(gen))
    assert all(row[0] == 0 for row in h.array)
    return tuple(primitive(row[1:]) for row in h.array), tuple(h.lin_set)


def intersect(parent, eq, inequalities):
    rows, linear = constraints(parent)
    data = [[0,*v] for v in (*rows, eq, *inequalities)]
    h = cdd.matrix_from_array(data, lin_set=set(linear) | {len(rows)}, rep_type=cdd.RepType.INEQUALITY)
    vertices = cdd.copy_generators(cdd.polyhedron_from_matrix(h))
    assert not vertices.lin_set
    return tuple(sorted(primitive(row[1:]) for row in vertices.array if row[0] == 0 and any(row[1:])))


def interior(rays, parent_facets):
    return bool(rays) and all(any(dot(normal, r) > 0 for r in rays) for normal in parent_facets)


def all_faces(rays):
    facets, equations = constraints(rays)
    faces = {frozenset(range(len(rays)))}
    for j,f in enumerate(facets):
        if j not in equations:
            cut = frozenset(i for i,r in enumerate(rays) if dot(f, r) == 0)
            faces |= {face & cut for face in faces}
    return {tuple(rays[i] for i in sorted(face)) for face in faces if face}


def children(rays, evidence, regions):
    rays = tuple(sorted(rays))
    if len({c > 0 for c,_ in evidence.values()}) < 2:
        return set()
    facets, linear = constraints(rays)
    exterior = [v for j,v in enumerate(facets) if j not in linear]
    sections = set()
    for c,p in evidence.values():
        if c <= 0:
            continue
        for d,q in evidence.values():
            if d >= 0:
                continue
            delta = tuple(a-b for a,b in zip(p,q))
            if regions=="all_sections":
                sections.add(intersect(rays, delta, []))
                continue
            inequalities = [tuple(a-b for a,b in zip(w,p)) for _,w in evidence.values() if w not in (p,q)]
            region = intersect(rays, delta, inequalities)
            if not interior(region, exterior):
                continue
            if regions:
                sections.update(f for f in all_faces(region) if interior(f, exterior))
            else:
                sections.add(intersect(rays, delta, []))
    return sections
