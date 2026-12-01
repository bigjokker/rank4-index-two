"""Exact native field identities and a reversible valuation-stratum map for the 105 pencil.

Python standard library. Run from either project tree. The four field coordinates are
coefficients of 1,u,v,uv, with u^2=u-2 and v^2=v-4.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt, lcm
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
A = ((8,2,1,-3),(2,12,5,-1),(1,5,16,3),(-3,-1,3,22))
X = ((0,2,1,1),(2,4,1,-1),(1,1,0,3),(1,-1,3,6))
R2 = ((0,2,0,-2),(-1,-1,1,-2),(1,-1,-1,0),(-1,1,-1,0))
B2 = ((1,0,2,1),(1,1,0,4),(0,-1,0,-1),(0,-1,2,1))
T1 = ((3,1,4,-3),(1,-1,-4,-1),(1,-1,-2,1),(-1,1,0,1))
T2 = ((3,-1,0,-4),(-1,3,2,0),(-1,3,0,0),(-1,-1,0,0))
UNITS = tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
ONE,U,V,UV = UNITS
ALPHA = (2,4,3,-2)
ORDER = ((1,1),(0,1),(0,0),(1,0))


def matvec(a,x):
    return tuple(sum(m*t for m,t in zip(row,x)) for row in a)


def scale(k,x):
    return tuple(k*t for t in x)


def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**i*v*det(tuple(r[:i]+r[i+1:] for r in a[1:])) for i,v in enumerate(a[0]))


def quadratic(g,x):
    return sum(a*b for a,b in zip(x,matvec(g,x)))


def quadmul(x,y,d):
    a,b=x
    c,e=y
    return (a*c-d*b*e, a*e+b*c+b*e)


def mul(x,y):
    ab=quadmul(x[:2],y[:2],2)
    cd=quadmul(x[2:],y[2:],2)
    ad=quadmul(x[:2],y[2:],2)
    bc=quadmul(x[2:],y[:2],2)
    return (ab[0]-4*cd[0],ab[1]-4*cd[1],ad[0]+bc[0]+cd[0],ad[1]+bc[1]+cd[1])


def flip_u(x):
    a,b,c,d=x
    return (a+b,-b,c+d,-d)


def flip_v(x):
    a,b,c,d=x
    return (a+c,b+d,-c,-d)


def bar(x):
    return flip_v(flip_u(x))


def joint(z):
    a,b,c,d=mul(z,bar(z))
    q=F(d,4)
    p=a-q
    assert (a,b,c,d)==(p+q,-2*q,-2*q,4*q)
    return (6*p+50*q,2*p+22*q)


def norm(z):
    n=mul(mul(z,flip_u(z)),mul(flip_v(z),bar(z)))
    assert n[1:]==(0,0,0)
    return n[0]


def ratio(z):
    t=bar(z)
    inv=scale(F(1,norm(t)),mul(mul(flip_u(t),flip_v(t)),bar(t)))
    return mul(z,inv)


def power(z,k):
    if k<0:
        assert mul(z,bar(z))==ONE
        return power(bar(z),-k)
    out=ONE
    while k:
        if k%2:
            out=mul(out,z)
        z=mul(z,z)
        k//=2
    return out


GAMMA, BETA = ratio(U), ratio(ALPHA)


def roots(d,k):
    r=0
    for j in range(1,k):
        bit=1<<j
        if (r*r-r+d) % (2*bit):
            r+=bit
    return (r,(1-r)%(1<<k))


def exponent(n):
    n=abs(n)
    assert n
    return (n & -n).bit_length()-1


def valuations(z):
    den=lcm(*(F(t).denominator for t in z))
    assert den==1<<exponent(den)
    a,b,c,d=(int(x*den) for x in z)
    n=norm((a,b,c,d))
    precision=1+exponent(n)
    modulus=1<<precision
    ur,vr=roots(2,precision),roots(4,precision)
    return tuple(exponent((a+b*ur[i]+c*vr[j]+d*ur[i]*vr[j])%modulus)-exponent(den)+int((i,j)==(0,0))
                 for i,j in ORDER)


def corner(which,m,n):
    src=((0,0),(m,n))
    dst=((0,n),(m,0)) if n%2==0 or m%2==1 else ((m,0),(0,n))
    return src[which],dst[which]


def biject(z,reverse=False):
    if not any(z):
        return z,'common'
    a,b,c,d=valuations(z)
    assert min(a,b,c,d)>=0
    zeros=tuple(v==0 for v in (a,b,c,d))
    if len(set(zeros))==1:
        return z,'common'
    m,n=a+c,b+d
    assert min(m,n)>0
    matches=[h for h in (corner(0,m,n),corner(1,m,n)) if h[int(reverse)]==(a,b)]
    assert len(matches)==1,('valuation tuple lies outside the specified member',a,b,c,d)
    i,j=matches[0]
    # Binding the inverse to the same two named corners also handles the
    # asymmetric offset of ordinary conjugation at 00.
    anti=(m%2==1 and n%2==1)
    base=(m-i[0]-1,n-i[1]) if anti else i
    dx,dy=j[0]-base[0],j[1]-base[1]
    assert (dx-dy)%2==0
    shift=mul(power(GAMMA,(-dx+dy)//2),power(BETA,(-dx-dy)//2))
    if reverse:
        y=mul(bar(shift),z)
        y=bar(y) if anti else y
    else:
        y=mul(shift,bar(z) if anti else z)
    return y,('conjugation' if anti else ('n even' if n%2==0 else 'm even'))


def gram_for(T):
    cols=[scale(F(1,2),c) for c in zip(*T)]
    return tuple(tuple(sum(x*y for x,y in zip(u,matvec(A,v))) for v in cols) for u in cols)


def ball(t,g,cut):
    sizes=[isqrt(int(F(cut*det(tuple(row[:i]+row[i+1:] for row in g[:i]+g[i+1:])),det(g)))) for i in range(4)]
    out={}
    for x in product(*(range(-k,k+1) for k in sizes)):
        val=quadratic(g,x)
        if val<=cut:
            z=scale(F(1,2),matvec(t,x))
            assert joint(z)[0]==val
            out[z]=joint(z)
    return out


def deep(a):
    k=max(a)+3
    mod=1<<k
    ur,vr=roots(2,k),roots(4,k)
    coeff=[0]*4
    for (i,j),v in zip(ORDER,a):
        # Interpolate 2z with the requested exact valuation in each component.
        sc=(1<<(v+1-int((i,j)==(0,0))))*pow((ur[i]-ur[1-i])*(vr[j]-vr[1-j]),-1,mod)
        e=(ur[1-i]*vr[1-j],-vr[1-j],-ur[1-i],1)
        coeff=[(x+sc*t)%mod for x,t in zip(coeff,e)]
    z=scale(F(1,2),coeff)
    assert valuations(z)==tuple(a)
    return z


def main():
    assert abs(det(B2))==8 and abs(det(R2))==16
    for e in UNITS:
        assert matvec(B2,matvec(T1,e))==scale(4,e)
        assert matvec(B2,matvec(T2,e))==scale(2,matvec(R2,e))
    tests=[*UNITS,*[tuple(a+b for a,b in zip(UNITS[i],UNITS[j])) for i in range(4) for j in range(i)]]
    for z in tests:
        native=scale(F(1,2),matvec(B2,z))
        assert joint(z)==(quadratic(A,native),quadratic(X,native))
    residues=[]
    for T in (T1,T2):
        cols=list(zip(*T))
        assert all(all((x-col[0])%2==0 for x in col) for col in cols)
        rows=[]
        for i,j in ORDER:
            vals=[a+b*(2+i)+c*j+d*(2+i)*j for a,b,c,d in cols]
            if (i,j)!=(0,0):
                assert all(n%2==0 for n in vals)
                vals=[n//2 for n in vals]
            rows.append([n%2 for n in vals])
        residues.append(rows)
    assert residues==[[[0,0,1,1],[0,0,1,1],[1,1,0,1],[1,1,0,1]],
                       [[0,0,1,0],[1,1,0,0],[1,1,0,0],[0,0,1,0]]]
    assert norm(U)==norm(ALPHA)==4 and mul(ALPHA,flip_u(ALPHA))==scale(-1,V)
    assert mul(GAMMA,bar(GAMMA))==mul(BETA,bar(BETA))==ONE
    ground=valuations(ONE)
    changes=[tuple(a-b for a,b in zip(valuations(x),ground)) for x in (GAMMA,BETA)]
    assert changes==[(-1,1,1,-1),(-1,-1,1,1)]
    cut=150
    left=ball(T1,A,cut)
    right=ball(T2,gram_for(R2),cut)
    found=set()
    counts=Counter()
    for z,n in left.items():
        y,kind=biject(z)
        assert right[y]==n and biject(y,True)[0]==z and y not in found
        counts[kind]+=1
        found.add(y)
    assert found==set(right)
    # The common parity plane and both members' exclusive cosets locate the third parent.
    pa,pb=left.keys(),right.keys()
    small=[z for z in pa|pb if joint(z)==(8,0)]
    assert len(small)==4 and sum(z in pa for z in small)==sum(z in pb for z in small)==2 and not set(small)&(pa&pb)
    deep_cases=[]
    for levels in [(0,0,19,25),(19,25,0,0),(0,0,32,31),(31,32,0,0)]:
        z=deep(levels)
        y,kind=biject(z)
        assert biject(y,True)[0]==z and joint(y)==joint(z)
        deep_cases.append(dict(source=levels,image=valuations(y),kind=kind))
    result=dict(B_twice=B2,T1=T1,T2=T2,residue_rows=residues,
                trace_coefficients=[[6,50],[2,22]],unit_shifts=changes,
                ball_bound=cut,ball_including_zero=len(left),cases=dict(counts),joint_8_0_members=[2,2],
                deep=deep_cases)
    (HERE/'CHECK_105.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('exact joint pairs',len(left),dict(counts),'deep strata',len(deep_cases))


if __name__=='__main__':
    main()
