"""Compute all G^wedge2 and diagonal Zhang descent endpoints of the two-primary table."""

import argparse
import json
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import gcd
from pathlib import Path

from flint import fmpz_mat

from verify_semisimple_direct321_bounded_spectra import (
    PARTITIONS, koszul_positive, quadratic_characters, supported_orbits,
)
from verify_semisimple_direct326_component_spectra import OUTPUT as INPUT, component_order
from verify_semisimple_two_primary_references import conjugates


OUTPUT = Path(__file__).resolve().parents[1] / "certificates/semisimple_direct342_multigraded_cocycle_descent.json"


def integer_kernel(columns, n):
    matrix = fmpz_mat(columns)
    hermite, transform = matrix.hnf(transform=True)
    assert transform*matrix == hermite and abs(transform.det()) == 1
    return tuple(row for i in range(hermite.rank(), matrix.nrows())
                 if any(row := tuple(int(transform[i,j]) for j in range(n))))


@cache
def kernel_on_generators(rows, mode):
    top = rows[0]
    n = len(top)
    differences = [tuple(z-w for z,w in zip(row, top)) for row in rows[1:]]
    units = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    if mode == "zhang":
        # g -> 4g - |g|*top in G; homogeneous degree of each generator is one.
        columns = [tuple(4*i-j for i,j in zip(e,top)) for e in units]
        return integer_kernel(columns+differences,n)
    assert mode == "wedge"
    if n == 1:
        return ((1,),)
    pairs = tuple(combinations(range(n), 2))

    def wedge(x,y):
        return tuple(x[i]*y[j]-x[j]*y[i] for i,j in pairs)

    columns = [wedge(e,top) for e in units]
    columns.extend(w for d in differences for e in units if any(w := wedge(d,e)))
    return integer_kernel(columns,n)


@cache
def shifts(rows, q, mode):
    kernel = kernel_on_generators(rows, mode)
    return tuple(delta for delta in product(range(q),repeat=len(rows[0]))
                 if all(sum(a*b for a,b in zip(delta,k)) % q == 0 for k in kernel))


def endpoints(mode):
    source = json.loads(INPUT.read_text())
    exact, stable, before = set(), set(), set()
    for n in PARTITIONS:
        for q, exponent_list, count in source[",".join(map(str,n))]:
            if q & (q-1):
                continue
            v = tuple(exponent_list)
            expanded = tuple(t for t,m in zip(v,n) for _ in range(m))
            orbit = conjugates(q, expanded)
            assert len(orbit) == count
            before.update((q, w) for w in orbit)
            for rel in quadratic_characters(n,q,v):
                if not koszul_positive(n,q,v,rel):
                    continue
                rows = tuple(sorted({o[0] for o in supported_orbits(n,q,v,rel)}))
                if not rows or fmpz_mat(rows).rank() != fmpz_mat(rows+(n,)).rank():
                    continue
                if component_order(rows,v,q) != q:
                    continue
                masks = shifts(rows,q,mode)
                assert masks and masks[0] == (0,)*len(n)
                for automorphism in range(1,q+1):
                    if gcd(automorphism,q) != 1:
                        continue
                    def spectrum(delta):
                        return tuple(sorted(automorphism*(t+d) % q for t,d,m in zip(v,delta,n) for _ in range(m)))
                    original = spectrum(masks[0])
                    candidates = [spectrum(mask) for mask in masks]
                    score = lambda group: (q//gcd(q,*group),len(set(group)),group)
                    galois_score = lambda group: (q//gcd(q,*group),len(set(group)),min(conjugates(q,group)))
                    if score(original) == min(map(score,candidates)):
                        exact.add((q,original))
                    if galois_score(original) == min(map(galois_score,candidates)):
                        stable.add((q,original))
    assert len(before) == 74 and exact <= before and stable <= before
    assert len(exact) == 38 and len(stable) == 64
    assert Counter(q for q,w in exact) == {1:1,2:4,4:14,8:11,16:8}
    assert Counter(q for q,w in stable) == {1:1,2:4,4:14,8:19,16:26}
    assert Counter(tuple(sorted(Counter(w).values(),reverse=True)) for q,w in exact) == {
        (4,):4,(3,1):6,(2,2):4,(2,1,1):20,(1,1,1,1):4}
    return {"oriented": [[q,list(w)] for q,w in sorted(exact)],
            "galois_stable": [[q,list(w)] for q,w in sorted(stable)]}


def four_base_and_klein():
    # Both pure layers and a mixed one in either involutive two-plane block.
    rows = ((0,4),(2,2),(4,0))
    for q in (2,4):
        assert shifts(rows,q,"wedge") == ((0,0),)
        assert shifts(((4,),),q,"wedge") == ((0,),)
    # Klein grades (nu-sign, auxiliary sign) of x,y,z,w and top (0,1).
    group = tuple(product(range(2),repeat=2))
    alpha = (0,1)
    cocycle = lambda x,y: (-1)**(x[0]*y[1])
    for g in group:
        assert cocycle(alpha,g)//cocycle(g,alpha) == (-1)**g[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    four_base_and_klein()
    actual = endpoints("wedge")
    assert endpoints("zhang") == actual
    if parser.parse_args().write:
        OUTPUT.write_text(json.dumps(actual,indent=2)+"\n")
    assert json.loads(OUTPUT.read_text()) == actual
    print("PASS abelian cocycle and diagonal Zhang descent: equal 38 oriented / 64 Galois-stable references, four-base obstructions and Klein change")


if __name__ == "__main__":
    main()
