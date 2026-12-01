"""Can the published rank-four isospectral pairs be placed as index-two neighbours?  For each pair: determinant,
theta coefficients through a bound, member isometry, and every isometric pair of index-two sublattices with its marks.
Needs PARI/GP through cypari2.  Usage: python -I -B published_pairs.py OUT.json"""
import itertools, json, sys, hashlib
import cypari2
pari = cypari2.Pari()
pari.allocatemem(2 * 10 ** 9)


def M(rows):
    return pari.matrix(4, 4, [x for r in rows for x in r])


def L(m):
    return [[int(m[i, j]) for j in range(4)] for i in range(4)]


def theta(G, B):
    return [int(x) for x in pari.qfrep(G, B, 0)]


def iso(G, H):
    """Return S with S~*G*S == H, or None."""
    S = pari.qfisom(G, H)
    if S == 0:
        return None
    assert abs(pari.matdet(S)) == 1 and all(S[i, j].denominator() == 1 for i in range(4) for j in range(4))
    if pari.mattranspose(S) * G * S == H:
        return S
    Si = pari.matsolve(S, pari.matid(4))
    if pari.mattranspose(Si) * G * Si == H:
        return Si
    raise RuntimeError('qfisom convention')


def kernels(G):
    out = []
    for b in itertools.product((0, 1), repeat=4):
        if not any(b):
            continue
        j = b.index(1)
        cols = []
        for i in range(4):
            if i == j:
                continue
            v = [0] * 4
            v[i] = 1
            if b[i]:
                v[j] = 1
            cols.append(v)
        v = [0] * 4
        v[j] = 2
        cols.append(v)
        U = pari.matrix(4, 4, [cols[c][r] for r in range(4) for c in range(4)])
        ej = pari.matrix(4, 1, [1 if r == j else 0 for r in range(4)])
        u = pari.matsolve(U, ej)  # coordinates of e_j in the kernel basis (half-integral)
        out.append({'b': list(b), 'U': U, 'K': pari.mattranspose(U) * G * U, 'u': u})
    return out


def mod2(v):
    return tuple(int(2 * v[i, 0]) % 2 for i in range(4))


def study(name, G1, G2, B=120):
    G1, G2 = M(G1), M(G2)
    r = {'name': name, 'G1': L(G1), 'G2': L(G2), 'det1': int(pari.matdet(G1)), 'det2': int(pari.matdet(G2))}
    signatures = [list(map(int, pari.qfsign(g))) for g in (G1, G2)]
    r['signatures'] = signatures
    r['pd'] = all(signature == [4, 0] for signature in signatures)
    assert r['pd'], (name, signatures)
    t1, t2 = theta(G1, B), theta(G2, B)
    r['theta_equal_through'] = B if t1 == t2 else next(i + 1 for i in range(B) if t1[i] != t2[i]) - 1
    r['members_isometric'] = iso(G1, G2) is not None
    k1, k2 = kernels(G1), kernels(G2)
    th1 = [theta(k['K'], 60) for k in k1]
    th2 = [theta(k['K'], 60) for k in k2]
    hits = []
    for i, a in enumerate(k1):
        for j, c in enumerate(k2):
            if th1[i] != th2[j]:
                continue
            X = iso(a['K'], c['K'])  # X~ K1 X = K2: X maps K2-coordinates to K1-coordinates
            if X is None:
                continue
            p = mod2(a['u'])
            aut = pari.qfauto(a['K'])
            gens = [aut[1][g] for g in range(len(aut[1]))]
            # orbit of q under Aut(K1): enumerate the group by closure (order <= a few hundred)
            grp = {str(pari.matid(4)): pari.matid(4)}
            frontier = [pari.matid(4)]
            while frontier:
                nxt = []
                for g in frontier:
                    for h in gens:
                        x = g * h
                        k = str(x)
                        if k not in grp:
                            grp[k] = x
                            nxt.append(x)
                frontier = nxt
            assert len(grp) == int(aut[0])
            qs = sorted({mod2(g * X * c['u']) for g in grp.values()})
            ps_fixed = sorted({mod2(g * a['u']) for g in grp.values()})
            hits.append({'b1': a['b'], 'b2': c['b'], 'detK': int(pari.matdet(a['K'])), 'K1': L(a['K']),
                         'aut_order': int(aut[0]), 'p': list(p), 'q_orbit': [list(q) for q in qs],
                         'p_orbit': [list(x) for x in ps_fixed], 'some_q_equals_p': p in qs,
                         'all_q_equal_p': qs == [p]})
    r['embeddings'] = hits
    # A kernel pair can match even if every identification gives identical overlattices.
    r['n_embeddings'] = len(hits)
    r['n_distinct_mark_kernel_pairs'] = sum(not h['all_q_equal_p'] for h in hits)
    r['admits_index_two_position'] = r['n_distinct_mark_kernel_pairs'] > 0
    return r


def remark_x(a, b):
    return ([[a + 6 * b, -5 * b, 5 * b, 2 * b], [-5 * b, a + 2 * b, 6 * b, 5 * b], [5 * b, 6 * b, a - 2 * b, 5 * b],
             [2 * b, 5 * b, 5 * b, a - 6 * b]],
            [[a + 6 * b, -2 * b, b, 7 * b], [-2 * b, a + 2 * b, 9 * b, b], [b, 9 * b, a - 2 * b, 2 * b],
             [7 * b, b, 2 * b, a - 6 * b]])


def en(t):
    a11, a22, a33, a44, a12, a13, a23, a14, a24, a34 = t
    return [[2 * a11, a12, a13, a14], [a12, 2 * a22, a23, a24], [a13, a23, 2 * a33, a34], [a14, a24, a34, 2 * a44]]


def check_irrational_remark_x():
    """At irrational a/b compare I and H separately for 2U integral."""
    h1, h2 = map(M, remark_x(0, 1))
    columns = [v for v in itertools.product(range(-2, 3), repeat=4) if sum(x*x for x in v) == 4]
    counts = {'integer_isometries_of_I': 0, 'half_integral_isometries_of_I': 0, 'also_match_H': 0}

    def extend(basis):
        if len(basis) == 4:
            doubled = M(list(zip(*basis)))
            key = 'integer_isometries_of_I' if max(map(abs, basis[0])) == 2 else 'half_integral_isometries_of_I'
            counts[key] += 1
            if pari.mattranspose(doubled) * h1 * doubled == 4 * h2:
                counts['also_match_H'] += 1
            return
        for col in columns:
            if all(sum(x*y for x, y in zip(col, prev)) == 0 for prev in basis):
                extend(basis + [col])

    extend([])
    assert counts == {'integer_isometries_of_I': 384, 'half_integral_isometries_of_I': 768, 'also_match_H': 0}
    return counts


res = {}
x = pari('[a+6*b,-5*b,5*b,2*b;-5*b,a+2*b,6*b,5*b;5*b,6*b,a-2*b,5*b;2*b,5*b,5*b,a-6*b]')
y = pari('[a+6*b,-2*b,b,7*b;-2*b,a+2*b,9*b,b;b,9*b,a-2*b,2*b;7*b,b,2*b,a-6*b]')
res['remark_x_det_identity'] = [str(pari.matdet(x) - pari('(a^2-90*b^2)^2')), str(pari.matdet(y) - pari('(a^2-90*b^2)^2'))]
res['pairs'] = []
res['pairs'].append(study('Schiemann1990', [[4, 2, 0, 1], [2, 8, 3, 1], [0, 3, 10, 5], [1, 1, 5, 10]],
                          [[4, 0, 1, 1], [0, 8, 1, -4], [1, 1, 8, 2], [1, -4, 2, 10]]))
res['pairs'].append(study('EarnestNipp1991', en((6, 8, 10, 15, -4, 0, 5, 1, 4, 8)), en((6, 8, 10, 15, -1, 6, 1, 3, -7, 2))))
res['pairs'].append(study('Shiota1991', [[6, 2, -1, 1], [2, 12, 5, 4], [-1, 5, 16, 6], [1, 4, 6, 28]],
                          [[6, 0, -2, -3], [0, 12, 3, 4], [-2, 3, 14, 2], [-3, 4, 2, 28]]))
for a, b in ((10, 1), (11, 1), (12, 1), (13, 1), (14, 1), (21, 2), (31, 3)):
    g1, g2 = remark_x(a, b)
    res['pairs'].append(study('CSremarkx_%d_%d' % (a, b), g1, g2))
assert [row['n_distinct_mark_kernel_pairs'] for row in res['pairs'][:3]] == [1, 1, 0]
for row in res['pairs'][3:]:
    if not row['members_isometric']:
        assert not row['admits_index_two_position']
res['irrational_remark_x'] = check_irrational_remark_x()
# Every isometric kernel identification here gives coincident marks. Equivalently,
# the successive orthogonal columns of 2U must be +/-2e_i in order of increasing norm.
diagonal = [[5**i if i == j else 0 for j in range(4)] for i in range(4)]
control = study('coincident_extensions', diagonal, diagonal)
assert control['members_isometric'] and control['n_embeddings'] > 0 and not control['admits_index_two_position']
res['position_control'] = {k:control[k] for k in
                           ('G1', 'members_isometric', 'n_embeddings', 'n_distinct_mark_kernel_pairs', 'admits_index_two_position')}
res['code_sha256'] = hashlib.sha256(open(__file__, 'rb').read()).hexdigest()
json.dump(res, open(sys.argv[1], 'w'), indent=1)
for r in res['pairs']:
    print(r['name'], r['det1'], r['det2'], 'theta_eq_thru', r['theta_equal_through'], 'iso', r['members_isometric'],
          'emb', r['n_embeddings'], [(h['b1'], h['b2'], h['some_q_equals_p'], h['all_q_equal_p']) for h in r['embeddings']][:6])
print(res['remark_x_det_identity'])
