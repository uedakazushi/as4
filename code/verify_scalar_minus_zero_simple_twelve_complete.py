"""Project the nonexceptional rank-one determinant branch to equal derivative pairs."""
from itertools import permutations
from math import prod

import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_scalar_minus_zero_simple_four_binary_projection import OPEN_POLY, RING, encode, singular
from verify_scalar_minus_zero_simple_one_binary import Q, SPECTRUM, W, Z
from verify_scalar_minus_zero_simple_twelve_rank_one_centroid import equations, linear_pivots
from verify_scalar_minus_zero_simple_twelve_rank_one_spectral import blocks
from verify_scalar_minus_zero_simple_twelve_rank_two_cover import remove_units


z,w = RING.gens()
k,v = sp.symbols('k v')
VARIABLES = (*Q,k)
PENCIL_RING = fmpq_mpoly_ctx.get(('z','w','v'))
TOTAL = (z-w-1)*(z-w+1)*(z+w-1)
NUM = -4*z*w
OPENED = OPEN_POLY*(1+z+w)*(3-z-w)*(3*z-w-1)*(3*w-z-1)*(TOTAL+NUM)


def polynomial(f, ring=RING):
    return fmpq_mpoly(encode(sp.cancel(f)),ring)


def determinant(matrix):
    return sum(int(sp.LeviCivita(*p))*prod(matrix[i][j] for i,j in enumerate(p))
               for p in permutations(range(len(matrix))))


def kernel_pencil():
    h,m,_,_,p,y = blocks(SPECTRUM)
    solution = {}
    for i,j,l,r,u,det in linear_pivots(h,m,p,y):
        a,b = -k-y[i]*h[i,i], k-p[i,i]*m[i,i]
        solution[h[i,j]] = sp.factor((a*u-y[l]*b)/det)
        solution[h[i,l]] = sp.factor((y[j]*b-r*a)/det)
    left = (h.xreplace(solution)*sp.diag(*y)).T
    right = p*m.xreplace(solution)
    basis = sp.Matrix([[1,0],[0,1],[-1,-1]])
    n = (left*basis)[:2,:]
    m = (right*basis)[:2,:]
    for operator,restriction in [(left,n),(right,m)]:
        assert (operator*basis-basis*restriction).applyfunc(sp.cancel) == sp.zeros(3,2)
    rows = []
    for entry in v*m-n.adjugate():
        coefficients = [sp.factor(entry.diff(x)) for x in VARIABLES]
        den = sp.lcm_list([sp.denom(f) for f in coefficients])
        assert remove_units(polynomial(den),OPEN_POLY).is_constant()
        rows.append([polynomial(f*den,PENCIL_RING) for f in coefficients])
    zz,ww,vv = PENCIL_RING.gens()
    total = (zz-ww-1)*(zz-ww+1)*(zz+ww-1)
    specific = vv*(vv+1)**2*(total*vv+4*zz*ww)
    rest = determinant(rows)/specific
    assert rest and not rest.degrees()[2]
    assert remove_units(fmpq_mpoly(str(rest),RING),OPEN_POLY).is_constant()
    return rows,n


def specialize(entry):
    assert entry.degrees()[2] <= 1
    return sum(c*z**i*w**j*(NUM if e else TOTAL) for (i,j,e),c in entry.terms())


def basis_on_open(polys, opened, extra=''):
    return ('LIB "elim.lib";ring R=0,(z,w),dp;short=0;ideal I='+','.join(map(str,polys))+
            ';ideal G=std(sat(I,ideal('+str(opened)+'))[1]);print("RESULT");'+extra)


def direction_and_scale(rows,n):
    matrix = [[specialize(f) for f in row] for row in rows]
    direction = [(-1)**j*determinant([row[:j]+row[j+1:] for row in matrix[:3]]) for j in range(4)]
    common = direction[0]
    for f in direction[1:]:
        common = common.gcd(f)
    direction = [f/common for f in direction]
    assert all(not sum(a*b for a,b in zip(row,direction)) for row in matrix)
    assert singular(basis_on_open(direction,OPENED,'print(G);')) == '1'
    den = sp.lcm_list([sp.denom(sp.factor(f.diff(x))) for f in n for x in VARIABLES])
    assert remove_units(polynomial(den),OPEN_POLY).is_constant()
    values = [sum(polynomial(f.diff(x)*den)*a for x,a in zip(VARIABLES,direction)) for f in n]
    return direction, NUM*polynomial(den)**2, TOTAL*(values[0]*values[3]-values[1]*values[2])


def residual(f, direction, numerator, denominator):
    groups = {}
    for powers,c in f.terms():
        groups.setdefault(powers[2:],{})[powers[:2]] = c
    top = max(map(sum,groups))
    result = RING.constant(0)
    for powers,coeff in groups.items():
        degree = sum(powers)
        assert degree in (top,top-2)
        result += RING.from_dict(coeff)*prod(a**e for a,e in zip(direction,powers))*(
            numerator if degree==top else denominator)
    return result


def check():
    rows,n = kernel_pencil()
    direction,num,den = direction_and_scale(rows,n)
    even,odd,_,_ = equations(Z,W,parameters=(Z,W))
    conditions = []
    for f in even+odd:
        value = residual(f,direction,num,den)
        if value:
            conditions.append(remove_units(value,OPENED*den))
    assert len(conditions) == 9
    roots = [0*z,1+0*z,z,w]
    d = [prod(a-b for j,b in enumerate(roots) if i!=j) for i,a in enumerate(roots)]
    assert sum(d)==TOTAL and 4*d[0]==NUM
    pairs = (d[1]-d[2])*(d[1]-d[3])*(d[2]-d[3])
    test = 'print(vdim(G));ideal J=std(sat(G,ideal('+str(pairs)+'))[1]);print(J);'
    assert singular(basis_on_open(conditions,OPENED*den,test)).splitlines() == ['36','1']
    print('PASS: every rank-one point on the nonexceptional determinant branch has equal derivatives at two other roots.')


if __name__ == '__main__':
    check()
