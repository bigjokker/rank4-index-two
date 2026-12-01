"""Replay whole-cell certificates with exact arithmetic from an exported catalog."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "src"))
from fronts import check_front, mat, array
from sections import children
from leaves import family, isometry, roots, reciprocal
from cover import covered
from identities import check_identities
from examples import all_characteristics, samples
import strict_a4
import strict_d4
import d4_half


def load(path):
    with gzip.open(path, "rt", encoding="utf-8") as source:
        return json.load(source)


def catalog():
    return load(HERE / "data/catalog.json.gz")


def rays_of(node):
    return tuple(sorted(map(tuple, node["rays"])))


def check_nodes(tree, expected_root, starts=None):
    name, nodes = tree["name"], tree["nodes"]
    if starts is None:
        starts = {0:expected_root}
    assert starts and all(rays_of(nodes[i])==r for i,r in starts.items())
    counts = Counter()
    visited = set()
    pending = list(starts)
    cones = [rays_of(n) for n in nodes]
    assert len(set(cones)) == len(nodes)
    families = set()
    while pending:
        i = pending.pop()
        if i in visited:
            continue
        visited.add(i)
        node = nodes[i]
        status = node["status"]
        try:
            targets = node["children"]
            assert len(set(targets)) == len(targets) and all(0 <= j < len(nodes) for j in targets)
            if status in ("TIE","SEPARATED"):
                front = check_front(node, counts)
                assert (status=="SEPARATED") == (len({c>0 for c,_ in front.values()})==1)
                expected = children(tuple(map(tuple,node["rays"])), front, tree["regions"])
                assert {cones[j] for j in targets} == expected, ("child coverage", len(targets), len(expected))
                if targets:
                    dim = mat(array(cones[i])).rank()
                    assert all(mat(array(cones[j])).rank()<dim for j in targets)
                    pending.extend(targets)
                else:
                    counts["separation_leaves"] += 1
            else:
                assert not targets
                if status == "MEMBER_ISOMETRY":
                    isometry(cones[i], node["map"])
                    counts["isometry_leaves"] += 1
                elif status in ("CS","105"):
                    family(cones[i], node["map"], status)
                    counts[status+"_leaves"] += 1
                    families.add(status)
                else:
                    assert status == "reciprocal"
                    reciprocal(cones[i], tree["basis"], tree["marks"])
                    counts["reciprocal_leaves"] += 1
        except Exception as exc:
            raise ValueError(f"{name} node {i} ({status}): {exc}") from exc
    assert len(visited) == len(nodes)
    return {"name": name, "nodes": len(nodes), **counts}, families


def check_tree(tree, cell, verdict):
    assert tree["marks"] == verdict["marks"] and tree["cell"] == cell["native_cell"] == verdict["cell"]
    result,families = check_nodes(tree, roots(tree["basis"], tree["marks"], cell["native_lines"]))
    outcome = "FAMILY" if families else "ISOMETRY_ONLY" if result.get("isometry_leaves") else "EXCLUDED"
    assert outcome == verdict["outcome"] and families == set(verdict["families"])
    return result


def check(name):
    data = catalog()
    record = next(r for r in data["marks"] if r["name"]==name)
    cell = next(c for c in data["cells"] if c["native_cell"]==record["cell"])
    return check_tree(load(HERE / "data/proper" / (name+".json.gz")), cell, record)


def run(names, workers):
    if workers==1:
        for name in names:
            yield check(name)
        return
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(check, name) for name in names]
        for job in as_completed(jobs):
            yield job.result()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--only", nargs="+", metavar="CASE")
    parser.add_argument("--report", type=Path)
    mode.add_argument("--cover-only", action="store_true")
    mode.add_argument("--strict-a4-only", action="store_true")
    mode.add_argument("--strict-d4-only", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run Python with assertions enabled")
    if args.workers < 1:
        parser.error("--workers must be positive")
    names = [r["name"] for r in catalog()["marks"] if r["cell"] < 16 and r["outcome"]!="EXCLUDED_FIRST_SHELL"]
    assert len(names)==len(set(names))==157
    if args.only:
        if set(args.only)-set(names) or len(set(args.only))!=len(args.only):
            parser.error("case names must be distinct whole-cell certificates in the catalog")
        names = args.only
    cover = {}
    if not args.only or args.cover_only:
        cover = covered(catalog(), load(HERE / "data/transports.json.gz"))
        print(json.dumps(cover), flush=True)
    if args.cover_only or args.strict_a4_only or args.strict_d4_only:
        names = []
    extras = not args.only and not args.cover_only and not args.strict_a4_only and not args.strict_d4_only
    identities = check_identities(HERE) if extras else {}
    examples = {}
    bridge = {}
    if extras:
        bridge = all_characteristics()
        examples = samples(catalog(), json.loads((HERE/"data/examples.json").read_bytes()),
                           load(HERE/"data/proper/c14_09_13.json.gz"))
    strict = []
    if extras or args.strict_a4_only:
        for tag in strict_a4.MARKS:
            data = load(HERE / "data/strict_a4" / (tag+".json.gz")) if tag!="12" else {}
            strict.append(strict_a4.run(tag, data, check_nodes,catalog()))
            print("strict A4",tag,strict[-1]["nodes"],flush=True)
    d4=[]
    if extras or args.strict_d4_only:
        for size in (36,3):
            d4.append(strict_d4.run(size, load(HERE / "data/strict_d4" / f"{size}.json.gz"),catalog(),check_nodes))
            print("strict D4",size,d4[-1]["nodes"],flush=True)
        inputs=[load(HERE/"data/strict_d4"/f"{s}.json.gz") for s in ("18","18_levels","18_choices","18_physical")]
        d4.append(strict_d4.run18(*inputs,catalog(),check_nodes))
        print("strict D4",18,d4[-1]["nodes"],flush=True)
        d4.append(d4_half.run(load(HERE/"data/strict_d4/48.json.gz"),catalog(),check_nodes))
        print("strict D4",48,d4[-1]["nodes"],flush=True)
    reports = []
    for report in run(names, args.workers):
        reports.append(report)
        print(report["name"], report["nodes"], flush=True)
    total = sum((Counter({k:v for k,v in r.items() if k!="name"}) for r in reports),Counter())
    result = {"cover":cover, "family_identities":identities, "characteristics":bridge,
              "walkthroughs":examples,"strict_a4":strict,"strict_d4":d4,
              "cases":len(reports), "totals":total, "rows":sorted(reports,key=lambda r:r["name"])}
    if extras:
        result["verdict_coverage"]={"catalog_rows":len(catalog()["marks"]),
            "replayed":len(reports)+cover["first_shell"]+len(strict)+len(d4)}
        assert result["verdict_coverage"]["replayed"]==293
    if args.report:
        args.report.write_text(json.dumps(result,indent=1)+"\n", encoding="utf-8")
    print(json.dumps(total), flush=True)


if __name__ == "__main__":
    main()
