"""Check the two members, their derived lattices and the exceptional reciprocal pencil."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import lcm

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from fronts import SIGNS, UP, expand, form_key, vectors
from sections import primitive


C = sp.Matrix([[2,0,1,0],[0,2,1,0],[0,0,1,0],[0,0,0,1]])
F = sp.Matrix([[2,0,0,1],[0,2,0,1],[0,0,1,0],[0,0,0,1]])
SKEW = sp.Matrix([[0,-1,-1,-1],[1,0,1,-1],[1,-1,0,1],[1,1,-1,0]])
A = sp.Matrix([[8,2,1,-3],[2,12,5,-1],[1,5,16,3],[-3,-1,3,22]])
X = sp.Matrix([[0,2,1,1],[2,4,1,-1],[1,1,0,3],[1,-1,3,6]])
R = sp.Matrix([[0,2,0,-2],[-1,-1,1,-2],[1,-1,-1,0],[-1,1,-1,0]]) / 2


def matrix(rows):
    return sp.Matrix([[sp.Rational(v) for v in row] for row in rows])


def lattice(*bases):
    gens = sp.Matrix.hstack(*bases)
    den = lcm(*(int(x.q) for x in gens))
    return hermite_normal_form((den * gens).applyfunc(int)) / den


def five(c, f):
    meet = lattice(lattice(c.inv().T, f.inv().T).inv().T)
    def odd(b):
        return next(v for v in b.columnspace() if any(z.q != 1 for z in meet.inv() * v))
    third = lattice(meet, odd(c) + odd(f))
    assert all(abs(meet.det() / m.det()) == 2 for m in (c,f,third))
    return tuple(lattice(v) for v in (c, f, meet, lattice(c,f), third))


@lru_cache(maxsize=3)
def modules(name):
    if name == "source":
        return five(C,F)
    if name == "CS":
        return five((3*sp.eye(4)+SKEW).T, (-3*sp.eye(4)+SKEW).T)
    assert name == "105"
    return five(sp.eye(4),R)


def family(rays, phi, name):
    t = matrix(phi)
    source = [lattice(t*m) for m in modules("source")]
    target = modules(name)
    assert (source[:2] == list(target[:2]) or source[:2] == list(reversed(target[:2])))
    assert source[2:] == list(target[2:])
    inv = t.inv()
    metrics = [inv.T * sp.Matrix(expand(r).tolist()) * inv for r in rays]
    assert sum(metrics, sp.zeros(4)).is_positive_definite
    for g in metrics:
        if name == "CS":
            assert g.is_diagonal() and all(x >= 0 for x in g.diagonal())
        else:
            s = g[0,0]/8
            t = g[0,1]/2-s
            assert g == s*A + t*X


def isometry(rays, rows):
    u = sp.Matrix(rows)
    assert u.shape == (4,4) and abs(u.det()) == 1 and all(a.q==1 for a in u)
    v = F*u
    for ray in rays:
        g = sp.Matrix(expand(ray).tolist())
        assert C.T*g*C == v.T*g*v


def roots(basis, labels, lines):
    m = sp.Matrix(basis)
    assert abs(m.det()) == 2
    p,q = labels
    for x in product(range(2), repeat=4):
        z = sum((int(t)%2) << j for j,t in enumerate(m*sp.Matrix(x)))
        assert SIGNS.get(x,0) == (1 if z==p else -1 if z==q else 0)
        assert (z == 0) == (x in ((0,0,0,0), (1,1,1,1)))
    # Every integral vector in either marked native class belongs to M Z^4:
    # the image has index two and contains 2Z^4 together with p and q.
    result = []
    for line in lines:
        v = m.T*sp.Matrix(line)
        result.append(primitive(tuple(v[i]*v[j] for i,j in UP)))
    return tuple(sorted(result))


def reciprocal(rays, basis, marks):
    inv = sp.Matrix(basis).inv()
    native = []
    for r in rays:
        g = inv.T*sp.Matrix(expand(r).tolist())*inv
        native.append(primitive(tuple(g[i,j] for i,j in UP)))
    assert sorted(native) == [(1,0,0,0,0,0,0,0,0,0),(11,11,10,6,17,14,8,20,8,8)]
    assert marks == [1,5]
    b = sp.Matrix(expand(sorted(native)[1]).tolist())
    d, k = b[1:,1:], b[1:,0]
    h, c = d.adjugate(), 12*d.inv()*k
    assert d.det()==576 and b[0,0]-(k.T*d.inv()*k)[0] == sp.Rational(11,3)
    assert list(c) == [6,1,2]
    # In 576 units the dual norm is h[z] + 4u(12 y0-c.z)^2,
    # 0<u<3/11. The exclusive condition is z_1 odd and the sign is (-1)^y0.
    levels = {}
    for z in vectors(tuple(tuple(int(v) for v in row) for row in h.tolist()), 75):
        if z[1] % 2:
            zv = sp.Matrix(z)
            n, shift = int((zv.T*h*zv)[0]), int((c.T*zv)[0])
            counts = levels.setdefault(n,Counter())
            for j,s in ((0,1),(12,-1)):
                counts[min((shift-j)%24,(j-shift)%24)] += s
    assert set(levels)=={72} and min(k for k,v in levels[72].items() if v)==1 and levels[72][1]==2
    assert 72+4*sp.Rational(3,11) < 75
    return {"base":72, "residual_square":1, "signed_count":2}
