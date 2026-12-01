"""Trace native inputs to their actual cells and distinguish the original parent."""
from collections import Counter
from itertools import combinations, product
from math import lcm

import sympy as sp

from cover import rank_one
from fronts import array, form_key, kernel_isometries, vectors, UP
from leaves import A, X, R, five, lattice, matrix
from sections import constraints, dot


def first(c, i):
    for col in c.columnspace():
        coords = 2*i.inv()*col
        assert all(x.q == 1 for x in coords)
        bits = sum((int(x)%2)<<j for j,x in enumerate(coords))
        if bits:
            return bits
    raise ValueError("member has no exclusive class")


def kernel(b):
    p = b.index(1)
    k = sp.eye(4)
    for j in range(4):
        if j!=p:
            k[p,j] = -b[j]
    k[p,p] = 2
    return k


def object_members(obj):
    if "G" not in obj:
        return sp.eye(4), R, A+X/2
    a,b = sp.Matrix(obj["a"]),obj["b"]
    k = kernel(b)
    t = sp.eye(4)[:, b.index(1)]
    assert (a.T*sp.Matrix(b))[0]%2 == 0
    return lattice(k,a/2),lattice(k,a/2+t),sp.Matrix(obj["G"])


def all_characteristics():
    """Check all forward binary data, and independently invert each unordered pair."""
    bits = [sp.Matrix([(n>>j)&1 for j in range(4)]) for n in range(16)]
    forward = reverse = 0
    for a,b in product(bits[1:], repeat=2):
        if int((a.T*b)[0])%2:
            continue
        k=kernel(list(b))
        t=sp.eye(4)[:,list(b).index(1)]
        c,f=lattice(k,a/2),lattice(k,a/2+t)
        native=five(c,f)
        assert native[2]==lattice(k) and native[4]==sp.eye(4)
        forward+=1
    for p,q in combinations(bits[1:],2):
        k=sp.eye(4)
        c,f=lattice(k,p/2),lattice(k,q/2)
        parent=five(c,f)[4]
        a=parent.inv()*p
        chi=next(b for b in bits[1:] if all(v%2==0 for v in b.T*parent.inv()))
        assert any(v%2 for v in a) and (a.T*chi)[0]%2==0
        shift=parent*sp.eye(4)[:,list(chi).index(1)]
        got=(lattice(k,parent*a/2),lattice(k,parent*a/2+shift))
        assert got in ((c,f),(f,c)) and all(y%2==0 for y in parent.inv()*(p-q))
        reverse+=1
    assert forward==reverse==105
    return {"forward":forward,"reverse":reverse}


def matching_maps(c,f,g):
    h1,h2 = c.T*g*c,f.T*g*f
    den = lcm(*(int(x.q) for x in (*h1,*h2)))
    q = tuple(tuple(int(den*x) for x in row) for row in h2.tolist())
    out = []
    def visit(cols):
        j = len(cols)
        if j==4:
            u = sp.Matrix.hstack(*cols)
            if abs(u.det())==1:
                t = f*u*c.inv()
                assert lattice(t*c)==lattice(f) and t.T*g*t==g
                out.append(t)
            return
        for point in vectors(q,int(den*h1[j,j])):
            z = sp.Matrix(point)
            if (z.T*h2*z)[0]==h1[j,j] and all((v.T*h2*z)[0]==h1[k,j] for k,v in enumerate(cols)):
                visit([*cols,z])
    visit([])
    return out


def native_105_shell():
    counts=[]
    c,f,_,_,third=five(sp.eye(4),R)
    for b in (c,f,third):
        g=b.T*A*b
        h=b.T*X*b
        den=lcm(*(int(v.q) for v in g))
        key=tuple(tuple(int(den*v) for v in row) for row in g.tolist())
        count=0
        for x in vectors(key,8*den):
            z=sp.Matrix(x)
            if (z.T*g*z)[0]==8 and (z.T*h*z)[0]==0:
                count+=1
        counts.append(count)
    assert counts==[2,2,0]
    return counts


def samples(data, objects, native_tree):
    report = {}
    for name,obj in objects.items():
        c,f,g = object_members(obj)
        i = matrix(obj["intersection_columns"]).T
        members = five(c,f)
        assert lattice(i)==members[2]
        if "G" in obj:
            assert g.det()==obj["det"] and members[4]==sp.eye(4)
        basis = sp.Matrix(obj["U"]).inv()*sp.Matrix(obj["V"])
        assert abs(basis.det())==1 and all(v.q==1 for v in basis)
        cell_basis = i*basis
        p,q = first(c,cell_basis),first(f,cell_basis)
        assert sorted((p,q))==obj["marks"]
        cell = next(v for v in data["cells"] if v["native_cell"]==obj["cell"])
        gc = cell_basis.T*g*cell_basis
        flat = sp.Matrix([gc[k,j] for k,j in UP])
        generator = sp.Matrix([rank_one(v) for v in cell["native_lines"]]).T
        # The negative and pencil examples are simplicial. The 12-ray original
        # example has redundant weights and is checked by the physical facets.
        rays = tuple(sorted(rank_one(v) for v in cell["native_lines"]))
        normals,eq = constraints(rays)
        assert all(dot(n,flat)==0 if j in eq else dot(n,flat)>0 for j,n in enumerate(normals))
        out = {"cell":obj["cell"], "literal_marks":[p,q]}
        if generator.cols==generator.rank():
            weights = generator.gauss_jordan_solve(flat)[0]
            assert all(x>0 for x in weights)
            out["weights"] = list(map(str,weights))
        gi = i.T*g*i
        scale = lcm(*(int(v.q) for v in gi))
        key = tuple(tuple(int(scale*v) for v in row) for row in gi.tolist())
        bound = {"parent121":10,"parent23716":96,"pencil105":168}[name]
        counts = []
        for member in (c,f):
            n = first(member,i)
            par = tuple((n>>k)&1 for k in range(4))
            table = Counter()
            for x in vectors(key,bound,par):
                v = sp.Matrix(x)
                table[int((v.T*gi*v)[0]*scale)] += 1
            counts.append(table)
        a,b = counts
        levels = sorted(a.keys()|b.keys())
        diff = next(([v,a[v],b[v]] for v in levels if a[v]!=b[v]),None)
        out.update(bound=bound,scale=scale,first_difference=diff)
        if name=="parent121":
            assert diff==[10,0,2]
        elif name=="parent23716":
            assert diff is None and len(kernel_isometries(form_key(array(key))))>=2
            parent_aut = kernel_isometries(form_key(array(g.tolist())))
            assert {tuple(u.flat) for u in parent_aut}=={tuple(sp.eye(4)),tuple(-sp.eye(4))}
            ts = matching_maps(c,f,g)
            assert len(ts)==2 and all(any(v.q!=1 for v in t) for t in ts)
            out.update(parent_automorphisms=len(parent_aut),member_maps=len(ts),
                       integral_parent_maps=sum(all(v.q==1 for v in t) for t in ts))
        else:
            assert diff is None and not matching_maps(c,f,g)
            m = sp.Matrix(native_tree["basis"])
            chart_g = m.T*gc*m
            point = tuple(chart_g[j,k] for j,k in UP)
            hits = []
            for idx,node in enumerate(native_tree["nodes"]):
                if node["status"]!="105":
                    continue
                normals,eq = constraints(tuple(sorted(map(tuple,node["rays"]))))
                if all(dot(n,point)==0 if j in eq else dot(n,point)>0 for j,n in enumerate(normals)):
                    hits.append(idx)
            assert hits and set(obj["marks"])==set(native_tree["marks"])
            out.update(family="105",family_nodes=hits,member_maps=0,model_joint_shell_8_0=native_105_shell())
        report[name] = out
    return report
