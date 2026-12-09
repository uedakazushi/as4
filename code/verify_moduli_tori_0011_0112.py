"""The simultaneous 0011 and 0112 markings with projective torus rank at least two."""
from itertools import permutations, product

import sympy as sp

from verify_semisimple_orders_five_ten import indices, source
from verify_semisimple_order_twenty import ORB


def support_rows(orbits, masks):
    result = []
    for mask in masks:
        degree = [orbits[i][0] for i in indices(mask)]
        rank = sp.Matrix([[x-y for x,y in zip(d,degree[0])] for d in degree]).rank()
        if rank <= 1:
            result.append((mask, all(max(d) <= 2 for d in degree)))
    return result


def main():
    for p,q in product((-1,0,1), repeat=2):
        if (p,q) == (0,0):
            continue
        direction = (-p,p,-q,q)
        for weights in [(0,1,1,2),(0,1,2,3) if p*q else (0,0,1,3)]:
            assert any(sum(a*b for a,b in zip(v,direction)) == 0 for v in permutations(weights))
    five = (952,953,956,957,1017,1020,1021,1983,2044,10175)
    twenty = (476,477,509,991,1023)
    assert support_rows(source(5)[0],five) == [(952,True),(953,False),(956,True)]
    assert support_rows(ORB,twenty) == [(476,True),(477,False)]
    print("PASS marked support directions and two finite reference spectra.")


if __name__ == "__main__":
    main()
