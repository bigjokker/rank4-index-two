"""Conway–Sloane Theorem 1 in the paper's axis order. Python standard library."""
from itertools import product
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
PLUS=((3,-1,-1,-1),(1,3,1,-1),(1,-1,3,1),(1,1,-1,3))
MINUS=((-3,-1,-1,-1),(1,-3,1,-1),(1,-1,-3,1),(1,1,-1,-3))


def contains(rows,x):
    return all(sum(a*b for a,b in zip(row,x))%12==0 for row in rows)


def flip(x):
    j=next(j for j,v in enumerate(x) if v%3==0)
    return tuple(-v if i==j else v for i,v in enumerate(x))


def main():
    parent=tuple(tuple(a+b for a,b in zip(u,v)) for u,v in zip(PLUS,MINUS))
    matrices=(PLUS,MINUS,parent)
    for rows in matrices:
        assert all(sum(x*y for x,y in zip(row,col))==12*int(i==j)
                   for i,row in enumerate(rows) for j,col in enumerate(rows))
    classes=[{x for x in product(range(12),repeat=4) if contains(rows,x)} for rows in matrices]
    c,f,p=classes
    assert all(len(k)==144 for k in classes) and c&f==c&p==f&p and len(c&f)==72
    assert all(len(set(t%2 for t in x))==1 for x in c|f)
    tet={tuple(t%3 for t in x) for x in c}
    assert tet=={((v-u)%3,u,v,(-u-v)%3) for u,v in product(range(3),repeat=2)}
    assert all(sum(t==0 for t in z)==1 for z in tet if any(z))
    assert {tuple(v%12 for v in flip(x)) for x in c}==f
    assert all(flip(flip(x))==x for x in c|f)
    sig=[tuple(i*j for i,j in zip(z,(3,1,1,1))) for z in product((-1,1),repeat=4)]
    counts=[sum(contains(Q,z) for z in sig) for Q in matrices]
    assert counts[0]==counts[1]>0 and counts[2]==0
    results=dict(axes=['infinity','0','1','2'],plus_rows=PLUS,minus_rows=MINUS,third_rows=parent,
                 ambient_squared_axis_lengths=['a/12','b/12','c/12','d/12'],
                 residue_torus=12**4,sizes=[len(r) for r in classes],common=len(c&f),
                 bijected_classes=len(f),mod3_code=sorted(tet),absolute_coordinate_3_1_1_1=counts)
    (HERE/'CHECK_CS.json').write_text(json.dumps(results,indent=2)+'\n',encoding='utf-8')
    print('residues 12^4, member sizes',len(c),len(f),'common',len(c&f),'signature',counts)


if __name__=='__main__':
    main()
