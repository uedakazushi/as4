"""All twelve localized rank bounds from original minors and univariate resultants."""
from functools import lru_cache

import sympy as sp

from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import vector
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal_squares import (
    R,U,V,coefficients,denom,field,fx,fy,fz,negative,numer,positive,table,vectors,
)
from verify_scalar_minus_zero_rank_five_three_generic_growth import product_rows

units = (R,R**2-1,R**2+1,V,V**2-1,V**2+1,R-V,R+V,numer,denom,positive,negative,U,fx,fy,fz)


def product_tables():
    cols = table(coefficients(U),field)
    x,y,P,Q,z,h,w1,w2 = [vector(v,field) for v in vectors()]
    pts = [product_rows(cols,pt,left) for pt in (x,y,z,h) for left in (True,False)]
    return pts+[pts[0]+pts[2],product_rows(cols,P)+product_rows(cols,Q),
                pts[2]+product_rows(cols,w1),pts[4]+product_rows(cols,w2)]


def determinant(matrix):
    @lru_cache(None)
    def minor(rows,cols):
        if len(rows)==1:
            return matrix[rows[0]][cols[0]]
        return sum(((-1)**j*matrix[rows[0]][c]*minor(rows[1:],cols[:j]+cols[j+1:])
                    for j,c in enumerate(cols) if matrix[rows[0]][c]),field.zero)
    return minor


def verify():
    base = [field.from_sympy(expr).real for expr in units]
    def strip(poly):
        assert poly
        for divisor in base:
            common = poly.gcd(divisor)
            while common.total_degree()>0:
                poly = poly//common
                common = poly.gcd(divisor)
        return poly/poly.leading_coefficient()
    def unit(expr):
        value = field.from_sympy(expr)
        assert value and not value.imag and strip(value.real).total_degree()==strip(value.den).total_degree()==0
    def no_common_root(a,b):
        unit(sp.resultant(a,b,U))

    witness = ["123,015"]*2+["023,235"]*2+["012,024 012,235","012,235","012,235","012,024 012,235",
        "12346,01245 12346,01345","01245,01245 01245,01345 12456,01245 12456,01345",
        "02345,01245","01267,01234"]
    for j,(matrix,items) in enumerate(zip(product_tables(),witness),1):
        minor = determinant(matrix)
        polys = []
        for item in items.split():
            rows,cols = (tuple(map(int,s)) for s in item.split(","))
            v = minor(rows,cols)
            assert v and not v.imag and strip(v.den).total_degree()==0
            reduced = strip(v.real)
            polys.append(sum((sp.Rational(int(c.numerator),int(c.denominator))*R**e[0]*V**e[1]*U**e[2]
                              for e,c in reduced.to_dict().items()),sp.S.Zero))
        if j==10:
            # The two column choices recover the common row factor in each pair.
            row_factors = []
            for a,b in (polys[:2],polys[2:]):
                common = sp.gcd(a,b)
                no_common_root(sp.cancel(a/common),sp.cancel(b/common))
                row_factors.append(common)
            no_common_root(*row_factors)
        elif len(polys)==2:
            no_common_root(*polys)
        else:
            assert polys==[1]


if __name__=="__main__":
    verify()
    print("PASS: twelve equal-square rank bounds on every closed regular-chart point")
