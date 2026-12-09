"""A checkable open of bases with the exact regularity locus on every torus fiber."""
from functools import lru_cache

import sympy as sp

from verify_scalar_minus_zero_rank_five_four_both_balanced_elliptic_flags import (
    H,R,V,circle,coefficients,field,native_table,signed_field,signed_root,signed_vectors,
)
from verify_scalar_minus_zero_rank_five_three_generic_growth import product_rows,rank


def plane_roots():
    rr,vv,h = map(field,(R,V,H))
    F = signed_field(rr,vv,h)
    rr,vv,h = map(F,(rr,vv,h))
    x,y,P,Q,z,zp,w1,w2 = signed_vectors(rr,vv,h,F)
    sn,_ = circle(h)
    roots = (-(h+1)*(rr**2+1+2*rr*sn)/(h-1),signed_root(rr,vv,h,-F.generator))
    for root,pt,ext in zip(roots,(y,z),(w1,w2)):
        cols = native_table(coefficients(rr,vv,h,root,F),F)
        assert rank(product_rows(cols,pt)+product_rows(cols,ext),F)==4


def eight_tables(cols,pts):
    x,y,P,Q,z,zp,w1,w2 = pts
    return ([product_rows(cols,pt,left) for pt in (z,zp) for left in (True,False)]
            +[product_rows(cols,first)+product_rows(cols,last) for first,last in ((x,y),(P,Q),(y,w1),(z,w2))])


witnesses = (["012,012 012,013"]*4+["12346,01234 12346,01245 12467,01234",
    "01234,01234 01234,01245 01235,01234","02345,01234 02456,01234","01267,01234 01467,01234"])


def selected_minors(matrix,items,F):
    @lru_cache(None)
    def det(rows,cols):
        if len(rows)==1:
            return matrix[rows[0]][cols[0]]
        return sum(((-1)**j*matrix[rows[0]][c]*det(rows[1:],cols[:j]+cols[j+1:])
                    for j,c in enumerate(cols) if matrix[rows[0]][c]),F.zero)
    return [det(*(tuple(map(int,s)) for s in item.split(","))) for item in items.split()]


def test_base(rr,vv,h):
    F = signed_field(rr,vv,h)
    rr,vv,h = map(F,(rr,vv,h))
    pts = signed_vectors(rr,vv,h,F)
    samples = [[] for _ in witnesses]
    for value in (1,-1,2):
        coord = F(value)
        cols = native_table(coefficients(rr,vv,h,coord,F),F)
        for values,matrix,items in zip(samples,eight_tables(cols,pts),witnesses):
            values.append([coord*w for w in selected_minors(matrix,items,F)])
    return [rank(values,F) for values in samples]


if __name__=="__main__":
    plane_roots()
    assert test_base(*map(field,(2,4,3)))==[2,2,2,2,3,3,2,2]
    print("PASS: signed plane degeneracies and a base open with exact regularity at every torus coefficient")
