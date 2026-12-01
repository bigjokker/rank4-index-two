"""Verify the e4 versus half-diagonal mark of the strict D4 chart in z=4m units."""
from collections import Counter
from itertools import product

import numpy as np
import sympy as sp

from cover import line
from fronts import SIGNS, expand
from sections import all_faces, dot, interior, intersect, primitive
from strict_d4 import FACETS, ORIGINAL, ROOTS, canonical, group, packed, profile, tied, transforms


P=(0,0,0,2)
Q=(1,1,1,1)
RESIDUES=({P,(2,2,2,0)}, {Q,(3,3,3,3)})
J2=np.array([[3,0,1,0],[1,2,1,0],[-1,0,1,0],[1,0,1,2]],dtype=np.int64)


def sign(z):
    p=tuple(int(x)%4 for x in z)
    return int(p in RESIDUES[0])-int(p in RESIDUES[1])


def after_plane(cosets,wall):
    # In y=z/2 coordinates the three successive absolute-height gaps and
    # twice the smallest absolute height are integral chamber coefficients.
    # After removing one flat each is at most 3 for a remaining minimum.
    bound=21
    points=[]
    for p in cosets:
        axes=[range(-bound+((a+bound)%4),bound+1,4) for a in p]
        points.extend(v for v in product(*axes) if line(v)==v and not(v[0]==v[1]==v[2]))
    values=np.array([profile(v) for v in points],dtype=np.int64)@np.array(wall,dtype=np.int64).T
    assert 10*2*bound**2*max(abs(c) for r in wall for c in r)<2**62
    vals,idx=np.unique(values,axis=0,return_index=True)
    kept=[]
    for j in np.argsort(vals.sum(axis=1),kind="stable"):
        if not any(np.all(vals[i]<=vals[j]) for i in kept):
            kept.append(j)
    return [points[idx[j]] for j in kept]


def run(trees,catalog,check_nodes):
    cell=next(c for c in catalog["cells"] if c["native_cell"]==17)
    g,orbit=group(48,cell)
    target=next(r for r in catalog["marks"] if r["cell"]==17 and r["orbit_size"]==48)
    assert frozenset(target["marks"]) in orbit
    actions=transforms(g)
    assert abs(sp.Matrix(J2.tolist()).det())==16
    for x in product(range(4),repeat=4):
        assert sign(J2@x)==SIGNS.get(tuple(z%2 for z in x),0)
    assert sum(map(len,RESIDUES))*16*16 == len(SIGNS)*4**4
    for side,v in zip(RESIDUES,(P,Q)):
        for r in ROOTS:
            val=abs(dot(r,v))
            assert all(min(dot(r,p)%4,(-dot(r,p))%4)==val for p in side)
    p,q=np.array(P),np.array(Q)
    for a,b in product(range(4),repeat=2):
        assert sign(a*p+b*q)==-sign(b*p+a*q)
    wall=intersect(ORIGINAL,tuple(x-y for x,y in zip(profile(P),profile(Q))),[])
    options=[after_plane(side,wall) for side in RESIDUES]
    sections={}
    feasible=0
    for pair in product(*options):
        cone=tied(wall,pair,options)
        if interior(cone,FACETS):
            feasible+=1
            sections[canonical(cone,actions)]=cone
    required={canonical(face,actions) for cone in sections.values() for face in all_faces(cone)
              if interior(face,FACETS)}
    seen=set()
    metrics=Counter()
    kinds=set()
    for i,tree in enumerate(trees):
        face=tuple(sorted(map(tuple,tree["head"])))
        seen.add(canonical(face,actions))
        shear=tuple(sorted(primitive(packed(J2.T@expand(r)@J2)) for r in face))
        row,fams=check_nodes(dict(name=f"D4-48-{i}",nodes=tree["nodes"],regions="all_sections"),shear)
        metrics.update({k:v for k,v in row.items() if k!="name"})
        kinds.update(fams)
    assert required==seen,("size-48 physical faces",len(required-seen),len(seen-required))
    return dict(size=48,profiles=list(map(len,options)),feasible_labelled=feasible,
                second_sections=len(sections),covered_face_orbits=len(seen),families=sorted(kinds),**metrics)
