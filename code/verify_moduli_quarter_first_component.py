"""Geometric irreducibility and a smooth ordinary point in quarter-scalar first form."""
from itertools import combinations, product

import sympy as sp

from verify_moduli_nil22_retwists import theta_ranks


def marked_curve():
    t, u, w = sp.symbols("t u w")
    binary = (t*t-7)*w*w+t*(2*t*t-5)*w+t**4-7*t*t+9
    radicand = t*t-6+2*t*w-2*w*w
    disc = sp.discriminant(binary, w)
    norm_num = sp.resultant(binary, radicand, w)
    assert sp.factor(disc-9*(t*t-4)*(4*t*t-7)) == 0
    assert sp.factor(norm_num-9*(t*t-4)**2*(t**4-8*t*t+25)) == 0
    simple = 4*u**4+u*u+4
    norm = u**8-4*u**6+15*u**4-4*u*u+1
    assert sp.cancel((4*t*t-7).subs(t,u+1/u)-simple/u**2) == 0
    assert sp.cancel((t**4-8*t*t+25).subs(t,u+1/u)-norm/u**4) == 0
    for polynomial in [simple,norm]:
        assert sp.degree(polynomial,u) > 0
        assert sp.gcd(polynomial,sp.diff(polynomial,u)) == 1
    return binary,radicand,t,w


def smooth_point():
    binary,radicand,t,w=marked_curve()
    p=97
    field=sp.GF(p)
    i=22
    assert (i*i+1)%p == 0
    U=12
    substitution={t:3,w:93}
    assert binary.subs(substitution)%p == (3*U*U-radicand.subs(substitution))%p == 0
    assert (6*U*sp.diff(binary,w).subs(substitution))%p != 0
    sym_columns=[
        [int(k in (1,4)),int(k in (3,12)),int(k in (7,13))-2*int(k==0),
         int(k in (11,14)),2*int(k==15)-int(k in (2,8)),
         2*int(k in (5,10))+3*int(k in (6,9))]
        for k in range(16)]
    pairs=list(combinations(range(4),2))
    frame=sp.Matrix([sym_columns[k]+[2*i*(int(k==4*a+b)-int(k==4*b+a)) for a,b in pairs]
                     for k in range(16)])
    columns=list(combinations(range(12),2))
    wedge=sp.Matrix.hstack(*[(frame[:,a]*frame[:,b].T-frame[:,b]*frame[:,a].T).reshape(256,1)
                             for a,b in columns])
    rotated=[64*d+16*a+4*b+c for a,b,c,d in product(range(4),repeat=4)]
    def exact(matrix):
        return matrix.to_DM().convert_to(field)
    kernel=exact(wedge[rotated,:]+i*wedge).nullspace().transpose()
    free=[0,1,2,3,4,5,6,7,9,10,12,13]
    assert kernel.shape==(66,12)
    frame=kernel*kernel.extract(free,list(range(12))).inv()
    t=sp.Integer(3)
    f=sp.Integer(1)
    s=sp.Integer(53)
    r=sp.Integer(69)
    assert (2*s+t*f-U)%p == (r+4*s+2*t*f-93)%p == 0
    v=sp.Matrix([-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,
                 -7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,
                 s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r])
    residue=lambda q: int(sp.numer(q))*pow(int(sp.denom(q)),-1,p)%p
    coords=(frame*exact(v.applyfunc(residue))).to_Matrix()
    skew=sp.zeros(12)
    for (a,b),value in zip(columns,coords):
        skew[a,b],skew[b,a]=value,-value
    assert exact(skew[:6,:6]).rank()==6
    top=exact((wedge*coords).reshape(16,16))
    array=top.to_Matrix()
    defects=sp.Matrix([[array[4*j+a,4*b+c]-array[4*j+c,4*a+b] for j in range(4)]
                       for a,b,c in product(range(4),repeat=3)])
    assert exact(defects).rank()==4
    pivots=top.rref()[1]
    assert len(pivots)==6
    assert theta_ranks(top.extract(list(range(16)),list(pivots)))==(44,42)
    return top


if __name__ == '__main__':
    smooth_point()
    print('quartic marked cover is geometrically integral; full Grassmann tangent 18')
