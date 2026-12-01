"""Exact checks of the facts the paper states by hand (SymPy; no code of the edition is imported).
Writes <out> (default: CHECKS.json next to the paper).
 1. det-23,716 example: det G; K = ker b; L1 = K + Z a/2, L2 = K + Z(a/2 + e1); the matrix T of EXAMPLES.md preserves G,
    maps L1 onto L2 (Hermite forms), is not integral; Aut(P) = {+-I} by complete enumeration of columns of norm G_ii.
 2. 105 pencil: det(sA + tX) = 64 (20 s^2 + 5 s t - t^2)^2; positive definiteness on the stated interval at sample
    rational points inside and failure outside; |det R| = 1; A[Bz] = 6p + 50q and X[Bz] = 2p + 22q on the ten
    quadratic-form identities (four basis vectors and six pairwise sums) with the field arithmetic of PENCIL_105.md.
 3. Conway-Sloane: S^T = -S, S^2 = -3I, B+- B+-^T = 12 I.
 4. Reciprocal pencil numbers: d = B[1:,1:], det d = 576, Schur complement 11/3, c = 12 d^-1 k = (6,1,2).
Usage: python -I -B check_paper_facts.py [--out FILE]"""
import hashlib, json, os, itertools
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from math import lcm, isqrt

import argparse
_ap = argparse.ArgumentParser()
_ap.add_argument('--out', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'CHECKS.json'))
OUT = os.path.abspath(_ap.parse_args().out)
res = {}


def lat(*cols):
    M = sp.Matrix.hstack(*cols)
    den = lcm(*[int(x.q) for x in M])
    return hermite_normal_form((den * M).applyfunc(int)) / den


# 1. det-23,716
G = sp.Matrix([[12, 12, -4, -1], [12, 16, -6, 2], [-4, -6, 28, -14], [-1, 2, -14, 28]])
a = sp.Matrix([0, 1, 0, 0]); e1 = sp.Matrix([1, 0, 0, 0])
K = sp.Matrix.hstack(2 * e1, sp.Matrix([0, 1, 0, 0]), sp.Matrix([0, 0, 1, 0]), sp.Matrix([0, 0, 0, 1]))
L1 = lat(K, a / 2)
L2 = lat(K, a / 2 + e1)
T = sp.Matrix([[-2, -2, 0, 0], [sp.Rational(3, 2), 1, 0, 0], [0, 0, -1, 1], [0, 0, -1, 0]])
img = lat(T * L1)
res['det23716'] = {
    'det_G': int(G.det()),
    'T_preserves_G': T.T * G * T == G,
    'T_maps_L1_onto_L2': img == L2, 'T_maps_L2_onto_L1': lat(T * L2) == L1,
    'T_integral': all(x.q == 1 for x in T), 'det_T': str(T.det()),
    'T_order_up_to_sign': next((k for k in range(1, 13) if T ** k in (sp.eye(4), -sp.eye(4))), None),
    'T2_plus_T_plus_I_zero': T ** 2 + T + sp.eye(4) == sp.zeros(4),
    'T2_minus_T_plus_I_zero': T ** 2 - T + sp.eye(4) == sp.zeros(4),
}
_P, _I, _S = lat(sp.eye(4)), lat(K), lat(K, a / 2, e1)
_nm = {'L1': L1, 'L2': L2, 'P': _P, 'I': _I, 'S': _S}
res['det23716']['T_action'] = {n: [m for m, Y in _nm.items() if Y == lat(T * X)] for n, X in _nm.items()}
J = 2 * T + sp.eye(4)
res['det23716']['J_squared_is_minus_three'] = J ** 2 == -3 * sp.eye(4)
res['det23716']['J_is_skew_adjoint'] = J.T * G == -G * J
# Aut(P): columns y with G[y] = G_ii, then Gram match
Gl = [[int(G[i, j]) for j in range(4)] for i in range(4)]
inverse = G.inv()


def short(n, bounds):
    out = []
    for y in itertools.product(*(range(-b, b + 1) for b in bounds)):
        v = sum(Gl[i][j] * y[i] * y[j] for i in range(4) for j in range(4))
        if v == n:
            out.append(y)
    return out


# Cauchy-Schwarz in G gives y_j^2 <= G[y] (G^-1)_jj.
assert G.is_positive_definite
bounds = [[isqrt(int(G[i, i] * inverse[j, j])) for j in range(4)] for i in range(4)]
res['det23716']['coordinate_bounds'] = bounds
res['det23716']['enumeration_radius_needed'] = max(map(max, bounds))
cols = [short(int(G[i, i]), bounds[i]) for i in range(4)]
autos = []
for c0 in cols[0]:
    for c1 in cols[1]:
        if sum(Gl[i][j] * c0[i] * c1[j] for i in range(4) for j in range(4)) != Gl[0][1]:
            continue
        for c2 in cols[2]:
            if any(sum(Gl[i][j] * x[i] * c2[j] for i in range(4) for j in range(4)) != Gl[k][2] for k, x in ((0, c0), (1, c1))):
                continue
            for c3 in cols[3]:
                if any(sum(Gl[i][j] * x[i] * c3[j] for i in range(4) for j in range(4)) != Gl[k][3]
                       for k, x in ((0, c0), (1, c1), (2, c2))):
                    continue
                U = sp.Matrix([c0, c1, c2, c3]).T
                if abs(U.det()) == 1:
                    autos.append(U)
res['det23716']['Aut_P_order'] = len(autos)
res['det23716']['Aut_P_is_pm_I'] = sorted(map(str, autos)) == sorted(map(str, [sp.eye(4), -sp.eye(4)]))
example = res['det23716']
assert example['det_G'] == 23716 and example['Aut_P_is_pm_I']
assert example['T_preserves_G'] and not example['T_integral']
assert example['T_action'] == {'L1':['L2'], 'L2':['P'], 'P':['L1'], 'I':['I'], 'S':['S']}
assert example['J_squared_is_minus_three'] and example['J_is_skew_adjoint']

# For odd (a,b), y -> -y-a changes the exponent of the sign by b.a mod 2.
# The affine involution also negates the shifted vector y+a/2 exactly.
counts = dict(odd=0, nontrivial_even=0, zero_component=0)
for a_bits, b_bits in itertools.product(range(16), repeat=2):
    if (a_bits & b_bits).bit_count() % 2:
        counts['odd'] += 1
        for y in range(16):
            image = y ^ a_bits
            assert ((y & b_bits).bit_count() - (image & b_bits).bit_count()) % 2 == 1
    elif a_bits and b_bits:
        counts['nontrivial_even'] += 1
    else:
        counts['zero_component'] += 1
assert counts == dict(odd=120, nontrivial_even=105, zero_component=31)
res['characteristic_counts'] = counts
# 2. 105 pencil
A = sp.Matrix([[8, 2, 1, -3], [2, 12, 5, -1], [1, 5, 16, 3], [-3, -1, 3, 22]])
X = sp.Matrix([[0, 2, 1, 1], [2, 4, 1, -1], [1, 1, 0, 3], [1, -1, 3, 6]])
R = sp.Matrix([[0, 2, 0, -2], [-1, -1, 1, -2], [1, -1, -1, 0], [-1, 1, -1, 0]]) / 2
s, t = sp.symbols('s t')
res['pencil105'] = {'det_identity': sp.expand((s * A + t * X).det() - 64 * (20 * s ** 2 + 5 * s * t - t ** 2) ** 2) == 0,
                    'abs_det_R': str(abs(R.det()))}
lo, hi = (5 - sp.sqrt(105)) / 2, (5 + sp.sqrt(105)) / 2
inside, outside = [], []
for u in [sp.Rational(k, 4) for k in range(-40, 50)]:
    pd = (A + u * X).is_positive_definite
    (inside if lo < u < hi else outside).append(bool(pd))
res['pencil105']['pd_inside_all'] = all(inside)
res['pencil105']['pd_outside_none'] = not any(outside)
# field arithmetic: E = Q(u, v), u^2 = u - 2, v^2 = v - 4; basis 1, u, v, uv; conjugation u -> 1-u, v -> 1-v
U_, V_ = sp.symbols('U V')


def red(expr):
    e = sp.expand(expr)
    for _ in range(6):
        e = sp.expand(e.subs({U_ ** 2: U_ - 2, V_ ** 2: V_ - 4}))
        e = sp.expand(sp.rem(sp.rem(e, U_ ** 2 - U_ + 2, U_), V_ ** 2 - V_ + 4, V_))
    return e


def coeffs(e):
    e = red(e)
    P = sp.Poly(e, U_, V_)
    return [P.coeff_monomial(m) for m in (1, U_, V_, U_ * V_)]


D = (2 * U_ - 1) * (2 * V_ - 1)


def norm_pq(z):
    zc = z.subs({U_: 1 - U_, V_: 1 - V_}, simultaneous=True)
    n = red(z * zc)
    # write n = p + q D with p, q rational: D = 4UV - 2U - 2V + 1
    c = coeffs(n)  # [1, U, V, UV]
    q = c[3] / 4
    assert sp.simplify(c[1] + 2 * q) == 0 and sp.simplify(c[2] + 2 * q) == 0
    p = c[0] - q
    return p, q


B = sp.Matrix([[1, 0, 2, 1], [1, 1, 0, 4], [0, -1, 0, -1], [0, -1, 2, 1]]) / 2
basis = [sp.Integer(1), U_, V_, U_ * V_]
ok = True
vecs = []
for i in range(4):
    vecs.append([int(i == k) for k in range(4)])
for i, j in itertools.combinations(range(4), 2):
    vecs.append([int(k in (i, j)) for k in range(4)])
for w in vecs:
    z = sum(c * b for c, b in zip(w, basis))
    p, q = norm_pq(z)
    x = B * sp.Matrix(w)
    ok &= (x.T * A * x)[0] == 6 * p + 50 * q and (x.T * X * x)[0] == 2 * p + 22 * q
res['pencil105']['ten_quadratic_identities'] = bool(ok)
res['pencil105']['D_squared'] = str(red(D * D))
_al = 2 + 4 * U_ + 3 * V_ - 2 * U_ * V_
_conj = lambda z: z.subs({U_: 1 - U_, V_: 1 - V_}, simultaneous=True)
res['pencil105']['alpha_over_alphabar_is_v_over_2'] = red(2 * _al - V_ * _conj(_al)) == 0
res['pencil105']['u_over_ubar_is_u2_over_2'] = red(2 * U_ - U_ ** 2 * _conj(U_)) == 0
res['pencil105']['alpha_times_u_conjugate_is_minus_v'] = red(_al * _al.subs({U_: 1 - U_}) + V_) == 0
# 3. CS
S = sp.Matrix([[0, -1, -1, -1], [1, 0, 1, -1], [1, -1, 0, 1], [1, 1, -1, 0]])
res['cs'] = {'S_skew': S.T == -S, 'S2_minus3I': S * S == -3 * sp.eye(4),
             'Bpm_BpmT_12I': all((sg * 3 * sp.eye(4) + S) * (sg * 3 * sp.eye(4) + S).T == 12 * sp.eye(4) for sg in (1, -1))}
# 4. reciprocal pencil
Bn = sp.Matrix([[11, 11, 10, 6], [11, 17, 14, 8], [10, 14, 20, 8], [6, 8, 8, 8]])
d, k = Bn[1:, 1:], Bn[1:, 0]
schur = Bn[0, 0] - (k.T * d.inv() * k)[0]
res['reciprocal'] = {'det_d': int(d.det()), 'schur': str(schur),
                     'c': [int(x) for x in 12 * d.inv() * k], 'u_max_is_3_over_11': 1 / schur == sp.Rational(3, 11)}
assert res['reciprocal'] == {'det_d':576, 'schur':'11/3', 'c':[6, 1, 2], 'u_max_is_3_over_11':True}
assert 72 + 4 / schur < 75
assert all(res['cs'].values())
assert res['pencil105']['abs_det_R'] == '1' and res['pencil105']['D_squared'] == '105'
assert all(res['pencil105'].values())

# Additional identities used in the revised referee text, in its column convention.
def in_glz(m):
    return all(x.is_Integer for x in m) and abs(m.det()) == 1


eye = sp.eye(4)
U = sp.Matrix([[0,1,1,0],[-1,0,0,1],[0,0,0,-1],[0,0,1,0]])
V = sp.Matrix([[-5,2,0,4],[-5,3,10,0],[-1,0,-3,2],[-4,1,-5,5]])
H = sp.Matrix([[3,1],[-5,-3]]) / 2
Kpar = sp.Matrix([[223,85],[-585,-223]]) / 2
for m, action in ((U,H), (V,Kpar)):
    assert m*m == -eye and in_glz(m) and in_glz(R.inv()*m*R)
    for j, form in enumerate((A,X)):
        assert m.T*form*m == action[0,j]*A + action[1,j]*X
assert (H*Kpar).trace() == 82 and (H*Kpar).det() == 1
for action, r_fixed in ((H,-1),(H*Kpar*H,7)):
    ray = sp.Matrix([1,r_fixed])
    assert action*ray == ray
assert V.T*(A+X/2)*V == (531*A-1393*X)/4

Lplus, Lminus = (3*eye + S).T, (-3*eye + S).T
D = sp.Matrix([[-3,-5,1,12],[1,5,-1,-4],[1,3,3,2],[1,1,1,2]])
assert in_glz(Lplus.inv()*D) and in_glz(Lminus.inv()*D*R)
assert D.T*sp.diag(2,8,14,56)*D/12 == A+6*X
assert (A+6*X).det() == 112**2


def parent_members(basis, avec, bvec):
    pivot = bvec.index(1)
    kernel = eye.copy()
    for j, bit in enumerate(bvec):
        kernel[pivot,j] = 2 if j == pivot else -bit
    shift = sp.Matrix(avec)/2
    return [lat(basis*kernel, basis*z) for z in (shift, shift+eye[:,pivot])]


N = sp.Matrix([[1,0,0,0],[0,1,0,0],[1,0,2,0],[0,0,0,1]])
N[:,1] = sp.Matrix([0,1,1,1])/2
for actual, members in ((parent_members(2*S.T,[1]*4,[1]*4),[Lplus,Lminus]),
                        (parent_members(N,[0,0,1,0],[0,1,0,0]),[eye,R])):
    expected = list(map(lat,members))
    assert actual == expected or actual == expected[::-1]

signed_actions = [0,0]
for perm in itertools.permutations(range(4)):
    for signs in itertools.product((-1,1),repeat=4):
        perm_matrix = eye[:,list(perm)]*sp.diag(*signs)
        for k, (first,second) in enumerate(((Lplus,Lminus),(Lminus,Lplus))):
            # det has absolute value one for these changes of member basis.
            if all(x.is_Integer for x in first.inv()*perm_matrix*Lplus) and all(
                    x.is_Integer for x in second.inv()*perm_matrix*Lminus):
                signed_actions[k] += 1
assert signed_actions == [24,24]


def residue_matrix(two_basis):
    rows = []
    for u4,v4 in ((3,1),(2,1),(2,0),(3,0)):
        values = list(sp.Matrix([[1,u4,v4,u4*v4]])*two_basis)
        divisor = 1 if (u4,v4) == (2,0) else 2
        assert all(v % divisor == 0 for v in values)
        rows.append([int(v/divisor) % 2 for v in values])
    return rows


assert residue_matrix(2*B.inv()) == [[0,0,1,1],[0,0,1,1],[1,1,0,1],[1,1,0,1]]
assert residue_matrix(2*B.inv()*R) == [[0,0,1,0],[1,1,0,0],[1,1,0,0],[0,0,1,0]]


def has_integral_isometry(g1, g2):
    # Columns have prescribed norms. Coordinate bounds come from Cauchy--Schwarz
    # in g1. Exact pairwise products give the complete list of possible extensions.
    source = [[int(v) for v in row] for row in g1.tolist()]
    inverse = g1.inv()
    choices = []
    for norm in g2.diagonal():
        limits = [isqrt(int(norm*x)) for x in inverse.diagonal()]
        candidates = []
        for x in itertools.product(*(range(-v,v+1) for v in limits)):
            dual = [sum(a*b for a,b in zip(row,x)) for row in source]
            if sum(a*b for a,b in zip(x,dual)) == norm:
                candidates.append((x,dual))
        choices.append(candidates)

    def extend(selected):
        j = len(selected)
        if j == 4:
            return True   # The two determinants agree and the columns have Gram g2.
        return any(extend(selected+[x]) for x,gx in choices[j] if all(
            sum(a*b for a,b in zip(old,gx)) == g2[i,j] for i,old in enumerate(selected)))

    assert g1.det() == g2.det() and g1.is_positive_definite and g2.is_positive_definite
    return extend([])


for b, discriminant in ((17,73),(1,97)):
    g = (3*A+b*X)/4
    f = R.T*g*R
    assert g.det() == f.det() == discriminant**2
    for member in (g,f):
        assert all(v.is_Integer for v in member) and all(v%2 == 0 for v in member.diagonal())
        assert sp.gcd_list([int(v) for v in member]) == 1
    assert not has_integral_isometry(g,f)
    if b == 17:
        assert [int(g[i,j]) for i in range(4) for j in range(i,4)] == [6,10,5,2,26,8,-5,12,15,42]
        assert [int(f[i,j]) for i in range(4) for j in range(i,4)] == [6,-3,5,10,12,-15,10,26,-13,52]
res["referee_additions"] = {"pencil_projective_reflections":2, "product_trace":82,
    "common_marked_determinant":112**2, "verified_parents":2, "cs_signed_permutations":signed_actions,
    "dyadic_residue_entries":32, "primitive_even_nonisometric_determinants":[73**2,97**2]}
res['code_sha256'] = hashlib.sha256(open(__file__, 'rb').read()).hexdigest()
with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    json.dump(res, f, indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
