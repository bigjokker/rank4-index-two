"""Cover the open A4 chart by integer heights on the five-vertex complete graph."""
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd

import numpy as np
import sympy as sp

from fronts import UP
from cover import line
from leaves import roots
from sections import all_faces, intersect, primitive


E = tuple(combinations(range(5),2))
VERTICES = frozenset(range(5))
EDGE_FORMS = np.array([[int(i==a)-int(i==b) for i in range(4)] for a,b in E],dtype=np.int64)
MARKS = {"12":((0,), (0,1)), "13":((0,), (1,)), "14":((0,), (1,2)),
         "24":((0,1),(2,3)), "25":((0,1),(1,2))}


def cut(subset):
    return tuple(int(i in subset)-int(4 in subset) for i in range(4))


def small_side(s):
    s = frozenset(s)
    return s if len(s)<=2 else VERTICES-s


def edge_order(permutation):
    return tuple(E.index(tuple(sorted((permutation[i],permutation[j])))) for i,j in E)


def canonical(cone, actions):
    return min(tuple(sorted(tuple(r[i] for i in perm) for r in cone)) for perm in actions)


def mark_actions(tag):
    targets = {small_side(s) for s in MARKS[tag]}
    native = []
    for mask in map(int,tag):
        bits = [(mask>>j)&1 for j in range(4)]
        native.append(small_side(i for i in range(4) if sum(bits[i:])%2))
    equivalent = False
    moves = []
    for perm in permutations(range(5)):
        moved = lambda marks:{small_side(perm[j] for j in s) for s in marks}
        equivalent |= moved(native)==targets
        if moved(targets)==targets:
            moves.append(edge_order(perm))
    assert equivalent
    return moves


def next_front(parity, normal, wall):
    # Sorted-height gaps of any first vector off the deleted plane are at most
    # three. Two shortenings across a larger gap cannot both land on the plane.
    pts = np.array(list(product(*(range(-12+p,13,2) for p in parity))),dtype=np.int64)
    pts = pts[np.any(pts@normal.T!=0,axis=1)]
    edge = np.unique((pts@EDGE_FORMS.T)**2,axis=0)
    joint = edge@np.array(wall,dtype=np.int64).T
    vals, which = np.unique(joint,axis=0,return_index=True)
    keep=[]
    for j in np.argsort(vals.sum(axis=1),kind="stable"):
        if not any(np.all(vals[i]<=vals[j]) for i in keep):
            keep.append(j)
    return [tuple(map(int,edge[which[j]])) for j in keep]


def initial(tag):
    moves=mark_actions(tag)
    p,q=map(cut,MARKS[tag])
    pq=sp.Matrix([p,q])
    assert gcd(*(int(pq[:,cols].det()) for cols in combinations(range(4),2)))==1
    normal=np.array([list(primitive(tuple(v))) for v in pq.nullspace()],dtype=np.int64)
    delta=tuple(map(int,(EDGE_FORMS@p)**2-(EDGE_FORMS@q)**2))
    identity=tuple(tuple(int(i==j) for i in range(10)) for j in range(10))
    wall=intersect(identity,delta,[])
    a,b=(next_front(v,normal,wall) for v in (p,q))
    orbits={}
    for x,y in product(a,b):
        diff=tuple(i-j for i,j in zip(x,y))
        cond=[tuple(i-j for i,j in zip(v,x)) for v in (*a,*b) if v not in (x,y)]
        cone=intersect(wall,diff,cond)
        if cone and all(any(r[i]>0 for r in cone) for i in range(10)):
            orbits[canonical(cone,moves)]=cone
    face_keys=set()
    for cone in orbits.values():
        for face in all_faces(cone):
            if all(any(r[i]>0 for r in face) for i in range(10)):
                face_keys.add(canonical(face,moves))
    return (p,q),moves,len(orbits),face_keys


def run(tag, content, check_nodes, catalog):
    cell=next(c for c in catalog["cells"] if c["native_cell"]==16)
    native=next(v for v in catalog["marks"] if v["cell"]==16 and v["marks"]==list(map(int,tag)))
    change=np.array([[int(j>=i) for j in range(4)] for i in range(4)],dtype=np.int64)
    assert set(map(tuple,cell["native_lines"]))=={line(r) for r in EDGE_FORMS@change}
    marks,moves,sections,needed=initial(tag)
    assert native["orbit_size"]*len(moves)==120
    out=Counter()
    families=set()
    if tag=="12":
        assert not needed and not sections
        return dict(mark=tag,sections=0,physical_starts=0,covered_face_orbits=0,nodes=0)
    m=np.array(content["basis"],dtype=np.int64)
    assert tuple(map(tuple,content["parities"]))==marks
    codes=[sum(x<<i for i,x in enumerate(p)) for p in marks]
    roots(m.tolist(),codes,[])
    seen=set()
    for i,t in enumerate(content["trees"]):
        face=tuple(map(tuple,t["root"]))
        seen.add(canonical(face,moves))
        projected=[]
        for w in face:
            e=EDGE_FORMS@m
            g=e.T@(np.array(w,dtype=np.int64)[:,None]*e)
            projected.append(primitive(tuple(int(g[i,j]) for i,j in UP)))
        tree={"name":f"A4-{tag}-{i}", "nodes":t["nodes"], "regions":"all_sections"}
        report,fams=check_nodes(tree,tuple(sorted(projected)))
        families.update(fams)
        out.update({k:v for k,v in report.items() if k!="name"})
    assert seen==needed, ("strict-A4 face union",len(needed-seen),len(seen-needed))
    return dict(mark=tag,sections=sections,physical_starts=len(content["trees"]),covered_face_orbits=len(seen),
                identified_families=sorted(families),**out)
