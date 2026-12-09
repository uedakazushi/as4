"""Check the exhaustive ordinary-component table and its quotient dimensions."""
from argparse import ArgumentParser
from collections import Counter
import csv
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]


def check():
    state = json.loads((ROOT / "research/STATE.json").read_text())["moduli"]
    records = state["certified_components"]
    assert state["total_components_determined"] and state["total_component_count"] == len(records)
    assert len({x["family"] for x in records}) == 277
    paper = (ROOT / "papers/as4-moduli.tex").read_text()
    sources = [paper] + [(ROOT / (stem+".tex")).read_text()
                         for stem in re.findall(r"\\input\{(research/proofs/[^}]+)\}",paper)]
    labels = set(re.findall(r"\\label\{([^}]+)\}", "\n".join(sources)))
    for row in records:
        assert row["proof_label"] in labels and row["generic_automorphism_group"]
        d, a = row["relation_dimension"], row["generic_automorphism_dimension"]
        assert row["GL4_stack_dimension"] == d - 16
        assert row["rational_quotient_dimension"] == d - 16 + a
    inventory = Counter((r["relation_dimension"],r["generic_automorphism_dimension"]) for r in records)
    raw = paper.split(r"\begin{longtable}",1)[1].split(r"\end{longtable}",1)[0]
    printed = Counter()
    for n,d,a,q,stack in re.findall(r"&(\d+)&(\d+)&(\d+)&(\d+)&(-?\d+)\\\\",raw):
        n,d,a,q,stack = map(int,(n,d,a,q,stack))
        assert q == d - 16 + a and stack == d - 16
        printed[d,a] += n
    assert printed == inventory
    counts = Counter(r["relation_dimension"] for r in records)
    assert [counts[d] for d in range(24,14,-1)] == [2,2,1,2,1,7,18,27,69,148]
    assert counts == {int(k):v for k,v in state["dimension_multiplicities"].items()}
    assert sum(n for (d,a),n in inventory.items() if a == 1) == 159 + 14 + 20 + 2*7
    assert sum(n for (d,a),n in inventory.items() if a > 1) == 63 + 7
    return records


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--tsv", action="store_true",
                        help="Print the per-component family, full group, dimensions and proof label.")
    args = parser.parse_args()
    records = check()
    if args.tsv:
        fields = ["family", "relation_dimension", "generic_automorphism_group",
                  "generic_automorphism_dimension", "rational_quotient_dimension",
                  "GL4_stack_dimension", "proof_label"]
        writer = csv.DictWriter(sys.stdout, fields, delimiter="\t", extrasaction="ignore",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    else:
        print("PASS 277 ordinary components, proof locators, full groups and both quotient dimensions")
