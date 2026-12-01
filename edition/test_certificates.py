"""Damage individual mathematical inputs in memory and require their checks to fail."""
from collections import Counter
from copy import deepcopy
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import verify
from leaves import family, reciprocal
from d4_sectors import farkas


def main():
    if not __debug__:
        raise RuntimeError("run Python with assertions enabled")
    checks=[]
    def rejected(reason, fn):
        try:
            fn()
        except (AssertionError, ValueError):
            print("rejected",reason)
            checks.append(reason)
        else:
            raise AssertionError("accepted a bad certificate: "+reason)
    cat=verify.catalog()
    tree=verify.load(HERE/"data/proper/c00_01_02.json.gz")
    cell=next(c for c in cat["cells"] if c["native_cell"]==0)
    verdict=next(r for r in cat["marks"] if r["name"]==tree["name"])
    def checked(x):return verify.check_tree(x,cell,verdict)
    assert checked(tree)["isometry_leaves"]==1
    v=deepcopy(tree)
    v["nodes"][0]["front"][0][1]*=-1
    rejected("signed multiplicity",lambda:checked(v))
    v=deepcopy(tree)
    v["nodes"][0]["children"]=[]
    rejected("missing co-minimum region",lambda:checked(v))
    v=deepcopy(tree)
    v["nodes"][1]["map"][0]=[0]*4
    rejected("singular member map",lambda:checked(v))
    v=deepcopy(tree)
    v["marks"]=[1,3]
    rejected("changed native mark",lambda:checked(v))
    v=deepcopy(tree["nodes"][0])
    j=next(iter(v["floors"]))
    v["floors"][j]+=8
    rejected("invalid singular floor",lambda:verify.check_front(v,Counter()))
    ext=verify.load(HERE/"data/proper/c13_01_05.json.gz")
    raw=next(n for n in ext["nodes"] if n["status"]=="reciprocal")
    reciprocal(verify.rays_of(raw),ext["basis"],ext["marks"])
    rejected("wrong reciprocal coset",lambda:reciprocal(verify.rays_of(raw),ext["basis"],[1,4]))
    row=verify.load(HERE/"data/proper/c14_09_13.json.gz")
    leaf=next(n for n in row["nodes"] if n["status"]=="105")
    family(verify.rays_of(leaf),leaf["map"],"105")
    bad=deepcopy(leaf["map"])
    bad[0],bad[1]=bad[1],bad[0]
    rejected("wrong native 105 transport",lambda:family(verify.rays_of(leaf),bad,"105"))
    a4=verify.load(HERE/"data/strict_a4/24.json.gz")
    a4["trees"]=[]
    rejected("missing strict A4 face",lambda:verify.strict_a4.run("24",a4,verify.check_nodes,cat))
    cert={"status":"infeasible","certificate":{"y_eq":[],"y_ineq":[1],"z":[1]*12}}
    farkas(cert,[],[[-1]*12])
    cert["certificate"]["z"][0]=0
    rejected("invalid dual feasibility witness",lambda:farkas(cert,[],[[-1]*12]))
    print(json.dumps({"damaged_certificates_rejected":len(checks)}))


if __name__=="__main__":
    main()
