"""All remaining ordinary balanced bases: uniform point and plane certificates."""
from functools import lru_cache

import sympy as sp

from verify_scalar_minus_zero_rank_five_four_both_balanced_elliptic_flags import (
    H,R,V,circle,coefficients,data,field,laurent_parts,native_table,signed_field,signed_root,signed_vectors,
)
from verify_scalar_minus_zero_rank_five_three_generic_growth import product_rows, rank


def local_unit_test(units):
    factors = [u.real for u in units]+[u.den for u in units]
    def check(value):
        assert value and not value.imag
        for poly in (value.real,value.den):
            for factor in factors:
                g = poly.gcd(factor)
                while g.total_degree()>0:
                    poly = poly//g
                    g = poly.gcd(factor)
            assert poly.total_degree()==0
    return check


def adapt(matrix,v,mplus,mminus):
    result = []
    for a,b,c,d,e,f in matrix:
        plus,minus = v*a+b,v*a-b
        result.append([plus,minus,v*c+d-mplus*plus,v*c-d-mminus*minus,e,f])
    return result


def minor(matrix,rows,cols,F):
    @lru_cache(None)
    def det(rr,cc):
        if len(rr)==1:
            return matrix[rr[0]][cc[0]]
        return sum(((-1)**j*matrix[rr[0]][v]*det(rr[1:],cc[:j]+cc[j+1:])
                    for j,v in enumerate(cc) if matrix[rr[0]][v]),F.zero)
    return det(tuple(map(int,rows)),tuple(map(int,cols)))


def lifted(lead,mid,tail,pts):
    def evaluate(matrix):
        return [row for pt in pts for row in product_rows(matrix,pt)]
    return [[*b[2:],a[0],b[0],g[1],b[1]] for a,b,g in zip(*map(evaluate,(lead,mid,tail)))]


def verify():
    rr,vv,h = map(field,(R,V,H))
    sn,cs = circle(h)
    a,b,P,Q,T,L,*_ = data(rr,vv,h)
    M = (rr**2+1)*vv
    n,den,delta = 2*vv**2*sn-M,2*rr**2*sn-M,(rr**2+vv**2)*sn-M
    Lminus = rr**2+1-2*rr*sn
    unit = local_unit_test([rr,rr**2-1,rr**2+1,vv,rr**2-vv**2,h,h**2-1,h**2+1,n,den,delta,
                            L,Lminus,P,Q,vv**2*P-Q,vv**2*P*den**2-n**2*Q])
    assert P*Q/delta**2-1==-sn**2*(rr**2-vv**2)*(a**2-b**2)/delta**2
    mplus,mminus = den/(vv*L),den/(vv*Lminus)
    lead,mid,tail = [adapt(matrix,vv,mplus,mminus) for matrix in laurent_parts(rr,vv,h)]
    for matrix,j,sgn,m in [(lead,0,1,mplus),(tail,1,-1,mminus)]:
        scalar = matrix[2][j]
        unit(scalar)
        expected = [0,0,1,sgn*vv,0,0,m,sgn*vv*m,1,m,0,0,sgn*vv,sgn*vv*m,0,0]
        for weight,row in zip(expected,matrix):
            assert all(w==(scalar*weight if col==j else 0) for col,w in enumerate(row))

    F = signed_field(rr,vv,h)
    fr,fv,fh = map(F,(rr,vv,h))
    x,y,P1,Q1,z,zp,w1,w2 = signed_vectors(fr,fv,fh,F)
    def over_cover(matrix):
        return [[F(v) for v in row] for row in matrix]
    mats = tuple(map(over_cover,(lead,mid,tail)))
    for left in (True,False):
        rows = product_rows(mats[1],z,left)
        for m,c,factor in [(mplus,2,a-b),(mminus,3,a+b)]:
            # Remove the homogeneous moving-column factor V*(Y +/- 1).
            w = ((rows[1][c]-F(m)*rows[0][c])*rows[2][5]
                 -(rows[1][5]-F(m)*rows[0][5])*rows[2][c])
            unit(w.norm()/factor**2)

    x,y,P1,Q1 = ([field(v) for v in row] for row in sp.eye(4).tolist())
    raw = (lead,mid,tail)
    E = lifted(*raw,(x,y))
    unit(minor(E,"123467","450123",field))
    plane = lifted(*raw,(P1,Q1))
    unit(minor(plane,"012345","450123",field)/T)
    unit(minor(plane,"01245","01234",field)/(a-b+cs*(rr+vv)))

    # The first three columns in each six-minor below come from the fixed part.
    w1 = [v.a for v in w1]
    plane = lifted(*raw,(y,w1))
    unit(minor(plane,"023456","230465",field)/(a-cs*vv))
    unit(minor(plane,"023457","230465",field)/(b+rr*cs))
    plane = lifted(*mats,(z,w2))
    unit(minor(plane,"012467","013465",F).norm()/((a+b)*(Q-P)))


def check_colliding_growth_sections():
    # At T_1=0 the two ordered points remain distinct and have a common bad U.
    rr, vv, h = map(field, (3, 2, (4-3*sp.I)/5))
    imaginary = field(sp.I)
    _, _, p, q, t1, plus, quadratic, linear, constant = data(rr, vv, h)
    assert t1 == 0 and p == -q and q == field(45)/16
    root = 7*imaginary/2
    assert signed_root(rr, vv, h, imaginary) == signed_root(rr, vv, h, -imaginary) == root
    assert quadratic and linear == -2*quadratic*root and constant == quadratic*root**2
    sine, _ = circle(h)
    minus = rr**2+1-2*rr*sine
    assert -(h-1)*minus/(h+1) == 5*imaginary/6
    assert -(h+1)*plus/(h-1) == -105*imaginary/2
    p_vector, q_vector = ([field(a) for a in row] for row in sp.eye(4).tolist()[2:])
    points = [[field.zero, field.zero, sign*vv*imaginary, field.one] for sign in (1, -1)]
    for coord, expected in ((root, [2, 2, 2, 2, 4]), (field.one, [3, 3, 3, 3, 5])):
        columns = native_table(coefficients(rr, vv, h, coord), field)
        evaluations = [product_rows(columns, point, left) for point in points for left in (True, False)]
        evaluations.append(product_rows(columns, p_vector) + product_rows(columns, q_vector))
        assert [rank(rows, field) for rows in evaluations] == expected


if __name__=="__main__":
    verify()
    check_colliding_growth_sections()
    print("PASS: both signed point ranks and all four plane ranks at every remaining ordinary closed coefficient")
