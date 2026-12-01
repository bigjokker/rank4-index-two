"""Verify the two D4 mark types with a single deleted plane per first tie."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd

import numpy as np
import sympy as sp

from cover import line, rank_one
from fronts import UP, form_key, kernel_isometries, expand, SIGNS, square_coordinates
from sections import constraints, intersect, interior, primitive, all_faces


SIMPLE=sp.Matrix([[1,-1,0,0],[0,1,-1,0],[0,0,1,-1],[0,0,1,1]])
PAIRS={36:((0,0,0,1),(0,0,1,1)), 3:((0,0,1,1),(0,1,0,1)),
       18:((0,0,0,1),(0,0,1,0)), 48:((0,0,0,1),(sp.Rational(1,2),)*4)}
ROOTS=tuple(sorted(tuple(1 if k==i else s if k==j else 0 for k in range(4))
                   for i,j in combinations(range(4),2) for s in (-1,1)))
ORIGINAL=tuple(sorted(rank_one(v) for v in ROOTS))
FACETS=constraints(ORIGINAL)[0]


def parity(x):
    p=tuple(int(v)%2 for v in x)
    return min(p,tuple(1-v for v in p))


def code(x):
    return sum((int(v)%2)<<i for i,v in enumerate(x))


def group(size,cell):
    b=np.array(cell["native_lines"])
    native={line(sp.Matrix([v])*SIMPLE.inv()) for v in ROOTS}
    assert native==set(map(tuple,cell["native_lines"]))
    marked=frozenset(code(SIMPLE*sp.Matrix(x)) for x in PAIRS[size])
    orbit=set()
    allowed=[]
    for u in kernel_isometries(form_key(b.T@b)):
        if {line(v) for v in b@u}!=native:
            continue
        image=frozenset(code(u@np.array([(n>>i)&1 for i in range(4)])) for n in marked)
        orbit.add(image)
        if image==marked:
            g=2*SIMPLE.inv()*sp.Matrix(u.tolist())*SIMPLE
            assert all(v.q==1 for v in g) and g.T*g==4*sp.eye(4)
            allowed.append(np.array(g.tolist(),dtype=np.int64))
    assert len(orbit)==size
    return allowed,orbit


def packed(g):
    return tuple(int(g[i,j]) for i,j in UP)


def transforms(group):
    mats=[]
    for u in group:
        rows=[packed(u.T@expand(tuple(int(j==i) for j in range(10)))@u) for i in range(10)]
        mats.append(tuple(rows))
    return np.array(sorted(set(mats)),dtype=np.int64)


def canonical(cone,actions):
    points=np.asarray(cone,dtype=np.int64)
    assert int(abs(points).max())*int(abs(actions).max())*10 < 2**62
    gs=points@actions
    gs//=np.gcd.reduce(abs(gs),axis=2)[:,:,None]
    return min(tuple(sorted(map(tuple,v.tolist()))) for v in gs)


def profile(x):
    return tuple(int(x[i])*int(x[j])*(1 if i==j else 2) for i,j in UP)


@lru_cache(maxsize=30)
def box(p,bound):
    xs=[]
    for par in (p,tuple(1-j for j in p)):
        axes=[range(-bound+((x+bound)%2),bound+1,2) for x in par]
        xs.extend(x for x in product(*axes) if line(x)==x)
    pts=np.array(xs,dtype=np.int64)
    return pts,np.array([profile(x) for x in pts],dtype=np.int64)


def front(p,cone,plane=None):
    pts,x=box(p,10 if plane else 3)
    if plane:
        normals=np.array([list(primitive(tuple(v))) for v in sp.Matrix(plane).nullspace()],dtype=np.int64)
        keep=np.any(pts@normals.T!=0,axis=1)
        pts,x=pts[keep],x[keep]
    vals,idx=np.unique(x@np.array(cone,dtype=np.int64).T,axis=0,return_index=True)
    kept=[]
    for j in np.argsort(vals.sum(axis=1),kind="stable"):
        if not any(np.all(vals[i]<=vals[j]) for i in kept):
            kept.append(j)
    return [tuple(map(int,pts[idx[j]])) for j in kept]


def tied(cone,chosen,options):
    a,b=map(profile,chosen)
    other=[profile(v) for side in options for v in side if v not in chosen]
    return intersect(cone,tuple(x-y for x,y in zip(a,b)),[tuple(x-y for x,y in zip(v,a)) for v in other])


def first_orbit(chosen,group,p):
    out=set()
    for g in group:
        image=[g@v for v in chosen]
        assert all(not np.any(x%2) for x in image)
        x,y=(line(v//2) for v in image)
        out.add((x,y) if parity(x)==p else (y,x))
    return out


def initial(size,g,actions):
    marks=PAIRS[size]
    first=[front(p,ORIGINAL) for p in marks]
    pairs=set(product(*first))
    cases={}
    root_orbits=0
    while pairs:
        chosen=min(pairs)
        co=first_orbit(chosen,g,marks[0])
        assert co<=pairs
        pairs-=co
        cone=tied(ORIGINAL,chosen,first)
        if not interior(cone,FACETS):
            continue
        root_orbits+=1
        plane=sp.Matrix(chosen)
        assert gcd(*(int(plane[:,c].det()) for c in combinations(range(4),2)))==1
        signs={p:s for p,s in zip(marks,(1,-1))}
        for i,j in product(range(2),repeat=2):
            x,y=np.array(chosen)
            assert signs.get(parity(i*x+j*y),0)==-signs.get(parity(j*x+i*y),0)
        options=[front(p,cone,chosen) for p in marks]
        for picks in product(*options):
            sub=tied(cone,picks,options)
            if interior(sub,FACETS):
                cases[canonical(sub,actions)]=sub
    heads=set()
    for sub in cases.values():
        for face in all_faces(sub):
            if interior(face,FACETS):
                heads.add(canonical(face,actions))
    return root_orbits,len(cases),heads


def run(size,data,catalog,check_nodes):
    cell=next(c for c in catalog["cells"] if c["native_cell"]==17)
    g,orbit=group(size,cell)
    target=next(r for r in catalog["marks"] if r["cell"]==17 and r["orbit_size"]==size)
    assert frozenset(target["marks"]) in orbit
    actions=transforms(g)
    first,nsections,needed=initial(size,g,actions)
    seen=set()
    out=Counter()
    family=set()
    for i,t in enumerate(data):
        m=np.array(t["basis"],dtype=np.int64)
        assert abs(sp.Matrix(m.tolist()).det())==1
        labels={p:s for p,s in zip(PAIRS[size],(1,-1))}
        assert all(labels.get(parity(m@x),0)==SIGNS.get(x,0) for x in product(range(2),repeat=4))
        starts={}
        for node,raw in t["heads"]:
            face=tuple(map(tuple,raw))
            seen.add(canonical(face,actions))
            starts[node]=tuple(sorted(primitive(packed(m.T@expand(r)@m)) for r in face))
        tree=dict(name=f"D4-{size}-{i}",nodes=t["nodes"],regions="all_sections")
        row,fams=check_nodes(tree,None,starts)
        out.update({k:v for k,v in row.items() if k!="name"})
        family.update(fams)
    assert seen==needed,("strict-D4 faces",len(needed-seen),len(seen-needed))
    return dict(size=size,first_orbits=first,second_sections=nsections,covered_face_orbits=len(seen),
                families=sorted(family),**out)


def run18(data, levels, choices, physical, catalog, check_nodes):
    import d4_sectors
    certificate=d4_sectors.run(levels,choices,physical)
    cell=next(c for c in catalog["cells"] if c["native_cell"]==17)
    g,orbit=group(18,cell)
    target=next(r for r in catalog["marks"] if r["cell"]==17 and r["orbit_size"]==18)
    assert frozenset(target["marks"]) in orbit
    t=transforms(g)
    want=set()
    for sector in physical["sectors"]:
        for face in all_faces(tuple(sorted(map(tuple,sector["rays"])))):
            if interior(face,FACETS):
                want.add(canonical(face,t))
    found=set()
    counts=Counter()
    kinds=set()
    for i,tree in enumerate(data):
        r=tuple(sorted(map(tuple,tree["head"])))
        key=canonical(r,t)
        assert key not in found
        found.add(key)
        row,fams=check_nodes(dict(name=f"D4-18-{i}",regions="all_sections",nodes=tree["nodes"]),r)
        counts.update({k:v for k,v in row.items() if k!="name"})
        kinds.update(fams)
    assert found==want
    return dict(size=18,covered_face_orbits=len(found),sector_coverage=certificate,
                families=sorted(kinds),**counts)
