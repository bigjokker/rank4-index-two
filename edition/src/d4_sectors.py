"""Verify strict D4 coverage from the exclusive parities to physical Gram sectors.

The three R103 JSON files supply proposed fronts, linear certificates and
sector rays. This reader imports no R103 or R104 implementation.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, lcm

import cdd.gmp as cdd
import numpy as np
from flint import fmpz_mat

axes = np.eye(4, dtype=np.int64)
ij = tuple((i,j) for i in range(4) for j in range(i,4))
roots = np.array([axes[i]+s*axes[j] for i,j in combinations(range(4),2) for s in (-1,1)])
ray_grams = np.array([[v[i]*v[j] for i,j in ij] for v in roots])
signs = {(0,0,0,1):1, (1,1,1,0):1, (0,0,1,0):-1, (1,1,0,1):-1}


def sign(x):
    return signs.get(tuple(int(a)%2 for a in x),0)


def primitive(row):
    vals = list(map(F,row))
    d = lcm(*(q.denominator for q in vals))
    v = [int(x*d) for x in vals]
    g = gcd(*v)
    return tuple(x//g for x in v)


def normal(x):
    return np.array([x[i]*x[j]*(1 if i==j else 2) for i,j in ij],dtype=np.int64)


def rank(a):
    return fmpz_mat(np.asarray(a,dtype=np.int64).tolist()).rank()


def shapes(m):
    # Generate by the smallest height and successive gaps, then apply signs
    # and permutations. All arithmetic in the profile product is integral.
    pts=set()
    for low in range(m+1):
        for a,b,c in product(range(2*m+2), repeat=3):
            heights=(low,low+a,low+a+b,low+a+b+c)
            for h in set(permutations(heights)):
                if not sign(h):
                    continue
                pts.update(product(*[{x,-x} for x in h]))
    return np.array(sorted(pts),dtype=np.int64)


def weight_rays(eq):
    # A nonnegative kernel ray has a minimal support of nullity one.
    E = np.array(eq,dtype=np.int64)
    if not len(eq):
        return np.eye(12,dtype=np.int64)
    out=[]
    for size in range(1,len(eq)+2):
        for support in combinations(range(12),size):
            C = E[:,support]
            if size==1:
                if C.any():
                    continue
                v=[1]
            elif size==2:
                if not C.any():
                    continue
                a,b=next(row for row in C if row.any())
                v=np.array([b,-a])
            else:
                v=np.cross(C[0],C[1])
            if any(C@v) or not(all(x>0 for x in v) or all(x<0 for x in v)):
                continue
            row=[0]*12
            for i,y in zip(support,primitive([abs(int(x)) for x in v])):
                row[i]=y
            out.append(row)
    return np.array(sorted(out),dtype=np.int64)


def front(points, generators, record):
    profiles=((points@roots.T)**2)@generators.T
    bound=12*int(np.max(np.abs(points)))**2*4*int(generators.max())
    assert bound < 2**62
    covered=np.zeros(len(points),dtype=bool)
    small=[]
    for item in record:
        v=np.array(item["vectors"][0],dtype=np.int64)
        key=((roots@v)**2)@generators.T
        assert all(not np.all(k<=key) and not np.all(key<=k) for k in small)
        small.append(key)
        eq=points[np.all(profiles==key,axis=1)]
        assert sorted(map(tuple,eq.tolist()))==sorted(map(tuple,item["vectors"]))
        assert len(eq)==item["count"]==2
        assert {sign(x) for x in eq}==set(item["signs"]) and len(item["signs"])==1
        covered |= np.all(profiles>=key,axis=1)
    assert covered.all(), "incomplete shortest-profile list"
    return [tuple(x["vectors"][-1]) for x in record]


def pos_neg(reps):
    return {(i,j) for i in range(len(reps)) if sign(reps[i])==1
            for j in range(len(reps)) if sign(reps[j])==-1}


def cancel(child, generators):
    b=np.array(child["cancelled_basis"],dtype=np.int64)
    k=len(b)
    minors=[int(fmpz_mat(b[:,ix].tolist()).det()) for ix in combinations(range(4),k)]
    assert gcd(*minors)==1
    a=np.array(child["cancelling_isometries_on_basis"][0],dtype=np.int64)
    assert abs(int(fmpz_mat(a.tolist()).det()))==1
    ray_products=b@roots.T
    qs=(ray_products*generators[:,None,:])@ray_products.T
    assert np.array_equal(a.T@qs@a,qs)
    for bits in product((0,1),repeat=k):
        assert sign(b.T@bits)==-sign(b.T@a@bits)
    P=axes[2:,:]
    assert (k==3 and rank(np.vstack([b,P]))==3) or (k==2 and rank(np.vstack([b,P]))==4)
    ker,count=fmpz_mat(b.tolist()).nullspace()
    assert count==4-k
    return np.asarray(ker.tolist(),dtype=np.int64)[:,:count]


def farkas(entry, equations, inequalities):
    if entry.get("status")=="feasible":
        w=list(map(F,entry["point_w"]))
        assert len(w)==12 and min(w)>=1
        assert all(sum(a*b for a,b in zip(t,w))==0 for t in equations)
        assert all(sum(a*b for a,b in zip(t,w))>=0 for t in inequalities)
        return
    assert entry.get("status",entry.get("status_first"))=="infeasible"
    pf=entry["certificate"]
    y=list(map(F,pf["y_eq"])); v=list(map(F,pf["y_ineq"])); z=list(map(F,pf["z"]))
    assert len(y)==len(equations) and len(v)==len(inequalities) and len(z)==12
    assert min(v)>=0 and min(z)>=0 and sum(z)>0
    for j in range(12):
        assert sum(t*int(r[j]) for t,r in zip(y,equations))+sum(t*int(r[j]) for t,r in zip(v,inequalities))+z[j]==0


def actions():
    out=[]
    for p in permutations((0,1)):
        for q in permutations((2,3)):
            for sg in product((1,-1),repeat=3):
                g=axes[list(p+q)] * np.array((1,*sg))[:,None]
                assert {sign(g@v) for v in (axes[2],axes[3])}=={-1,1}
                out.append(g)
    return out


group=actions()
def antipode(v):
    a=tuple(map(int,v))
    return max(a,tuple(-x for x in a))


@lru_cache(maxsize=None)
def image(gi,v):
    return antipode(group[gi]@v)


@lru_cache(maxsize=None)
def gram_image(gi,r):
    g=group[gi]
    a=np.zeros((4,4),dtype=np.int64)
    for v,(i,j) in zip(r,ij):
        a[i,j]=a[j,i]=v
    a=g@a@g.T
    return tuple(int(a[i,j]) for i,j in ij)


def original_facets():
    m=cdd.matrix_from_array([[0,*r.tolist()] for r in ray_grams],rep_type=cdd.RepType.GENERATOR)
    h=cdd.copy_inequalities(cdd.polyhedron_from_matrix(m))
    assert not h.lin_set and all(r[0]==0 for r in h.array)
    return [primitive(r[1:]) for r in h.array]


def physical_rays(flag, first_list, facets):
    # Intersect in TEN Gram coordinates. The producer projects from twelve weights.
    first,second,last=flag
    a,b=map(normal,first); c,d=map(normal,second)
    eq=[normal(axes[3])-normal(axes[2]),a-b,c-d]
    weak=[normal(v)-a for v in first_list]+[normal(v)-c for v in last]
    rows=[[0,*map(int,v)] for v in [*eq,*facets,*weak]]
    m=cdd.matrix_from_array(rows,lin_set={0,1,2},rep_type=cdd.RepType.INEQUALITY)
    rr=cdd.copy_generators(cdd.polyhedron_from_matrix(m))
    assert not rr.lin_set
    return tuple(sorted(primitive(r[1:]) for r in rr.array if r[0]==0))


def run(levels,choices,physical):
    lv=levels["meta"]; c0,c1,c2=map(shapes,(0,1,2))
    top=front(c0,weight_rays([]),lv["L1"]["frontier"])
    assert set(top)=={tuple(axes[2]),tuple(axes[3])}
    v4,v3=tuple(axes[3]),tuple(axes[2])
    g0=normal(v4)-normal(v3); w0=ray_grams@g0
    G1=weight_rays([w0])
    assert set(map(tuple,G1))==set(map(tuple,lv["L2"]["section_rays"]))
    first=front(c1[np.any(c1[:,:2],axis=1)],G1,lv["L2"]["frontier"])
    first_set=tuple(sorted(map(antipode,first)))
    assert all(tuple(sorted(image(gi,v) for v in first))==first_set for gi in range(len(group)))
    for z3,z4 in product((0,1),repeat=2):
        assert sign((0,0,z3,z4))==-sign((0,0,z4,z3))
    entries={}; certs=Counter()
    for r in choices["choices"]:
        k=(r["child"],tuple(r["first"]),tuple(r.get("second",())))
        assert k not in entries
        entries[k]=r
    projections={(r["child"],tuple(r["first"]),tuple(r["second"])):r for r in physical["choices"]}
    assert len(projections)==len(physical["choices"])
    sector_sets={s["id"]:tuple(sorted(map(tuple,s["rays"]))) for s in physical["sectors"]}
    facet=original_facets(); assert len(facet)==64
    cone_cache={}; encountered=set(); labelled=set(); used=set(); child_proof=[]
    for c in levels["children"]:
        ci=c["child"]; prs=list(map(tuple,c["first_pairs"]))
        a,b=prs[0]; g1=normal(first[a])-normal(first[b]); w1=ray_grams@g1
        assert rank([g0,g1])==2 and all(rank([g0,g1,normal(first[i])-normal(first[j])])==2 for i,j in prs)
        G2=weight_rays([w0,w1])
        assert set(map(tuple,G2))==set(map(tuple,c["section_rays"]))
        ker=cancel(c,G2)
        keep=np.any(c2@ker,axis=1)&np.any(c2[:,:2],axis=1)
        last=front(c2[keep],G2,c["frontier"])
        transformed=[tuple(sorted(image(gi,v) for v in last)) for gi in range(len(group))]
        successors={}
        for si,suc in enumerate(c["successors"]):
            pairs=list(map(tuple,suc["pairs"])); k,l=pairs[0]
            g2=normal(last[k])-normal(last[l])
            assert rank([g0,g1,g2])==3
            for k,l in pairs:
                assert (k,l) not in successors
                assert rank([g0,g1,g2,normal(last[k])-normal(last[l])])==3
                successors[k,l]=si
        assert set(successors)==pos_neg(last)
        for i,j in prs:
            assert (i,j) not in labelled
            labelled.add((i,j))
            d1=ray_grams@(normal(first[i])-normal(first[j]))
            weak1=[ray_grams@(normal(v)-normal(first[i])) for v in first]
            nk=(ci,(i,j),())
            if nk in entries:
                farkas(entries.pop(nk),[w0,d1],weak1)
                certs["first_infeasible"]+=1
                continue
            first_ok=False
            for (k,l),si in successors.items():
                tag=(ci,(i,j),(k,l))
                r=entries.pop(tag)
                assert r["successor"]==si
                d2=ray_grams@(normal(last[k])-normal(last[l]))
                weak2=[ray_grams@(normal(v)-normal(last[k])) for v in last]
                farkas(r,[w0,d1,d2],weak1+weak2)
                certs[r["status"]]+=1
                if r["status"]!="feasible":
                    continue
                first_ok=True
                p=projections.pop(tag)
                assert p["successor"]==si
                ck,act=min(((tuple(sorted((image(gi,first[i]),image(gi,first[j])))),
                             tuple(sorted((image(gi,last[k]),image(gi,last[l])))),transformed[gi]),gi)
                           for gi in range(len(group)))
                if ck not in cone_cache:
                    cone_cache[ck]=physical_rays(ck,first_set,facet)
                raw=tuple(sorted(map(tuple,p["physical_rays"])))
                assert tuple(sorted(gram_image(act,r) for r in raw))==cone_cache[ck]
                sid=p["sector"]
                reachable={tuple(sorted(gram_image(gi,r) for r in raw)) for gi in range(len(group))}
                assert sector_sets[sid] in reachable
                encountered.add(sid); used.add((ci,si))
            assert first_ok
            certs["first_feasible"]+=1
        child_proof.append(dict(child=ci,first_pairs=len(prs),restricted_rank=len(c["cancelled_basis"]),
                                profile_classes=len(last),labelled_second_pairs=len(successors)))
    assert labelled==pos_neg(first) and not entries and not projections
    assert encountered==set(sector_sets) and len(sector_sets)==40
    assert len({min(tuple(sorted(gram_image(gi,r) for r in rays)) for gi in range(len(group)))
                for rays in sector_sets.values()})==40
    out=dict(
             bounded_shapes=[len(c0),len(c1),len(c2)],wall_rays=len(G1),first_pairs=len(labelled),
             children=child_proof,decisions=dict(certs),feasible_child_sections=len(used),
             distinct_gram_intersections_computed=len(cone_cache),sector_classes=len(encountered),
             original_cone_facets=len(facet),group_actions=len(group))
    return out
