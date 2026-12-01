"""Are the two members of the 105 pencil isometric at sample rational points (s,t)?  PARI/GP qfisom through cypari2.
Usage: python -I -B pencil105_isometry.py OUT.json"""
import json, sys, hashlib
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari()
A = [[8, 2, 1, -3], [2, 12, 5, -1], [1, 5, 16, 3], [-3, -1, 3, 22]]
X = [[0, 2, 1, 1], [2, 4, 1, -1], [1, 1, 0, 3], [1, -1, 3, 6]]
R2 = [[0, 2, 0, -2], [-1, -1, 1, -2], [1, -1, -1, 0], [-1, 1, -1, 0]]
R = [[Fr(x, 2) for x in r] for r in R2]


def mm(P, Q):
    return [[sum(P[i][k] * Q[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def tr(P):
    return [list(r) for r in zip(*P)]


out = []
for s, t in ((1, 1), (2, 1), (1, 0), (1, -1), (2, 3), (1, 2), (3, 1)):
    G = [[s * A[i][j] + t * X[i][j] for j in range(4)] for i in range(4)]
    H = mm(mm(tr(R), G), R)
    den = 1
    for r in H:
        for x in r:
            den = max(den, Fr(x).denominator)
    Gi = pari.matrix(4, 4, [den * x for r in G for x in r])
    Hi = pari.matrix(4, 4, [int(den * x) for r in H for x in r])
    pd = all(pari.matdet(pari.matrix(k, k, [G[i][j] for i in range(k) for j in range(k)])) > 0 for k in range(1, 5))
    rec = {'s': s, 't': t, 'positive_definite': bool(pd)}
    if pd:
        S = pari.qfisom(Gi, Hi)
        rec['members_isometric'] = S != 0
        rec['theta_equal_through_200'] = list(pari.qfrep(Gi, 200, 0)) == list(pari.qfrep(Hi, 200, 0))
    out.append(rec)
    print(rec)
json.dump({'points': out, 'code_sha256': hashlib.sha256(open(__file__, 'rb').read()).hexdigest()}, open(sys.argv[1], 'w'),
          indent=1)
