"""Exact zero and first jets of six quadratic necessities along an invariant ray."""
from hashlib import sha256
from math import gcd, lcm
from pathlib import Path
import resource
import signal

from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx
from first_I_reflected_regular_points import archive
from verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit import CERT

ROOT = Path(__file__).resolve().parents[1]
DIGEST = "a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c"
RING = fmpq_mpoly_ctx.get(("s","r","Z","v","k"))
s,r,Z,v,k = RING.gens()
f = k*k+2*k-1
one = RING.constant(1)
zero = RING.constant(0)
ZERO = (zero,one)
ONE = (one,one)
QUADRATICS = (1,2,3,4,5,10)


def ray_chart():
    C = fmpq_mpoly_ctx.get(("s","r","q","v","m"))
    s,r,q,v,m = C.gens()
    S = s+1
    beta = S*(v+1)
    d = q*(s-1)
    L = (r-1)*S-(s-r)*q  # ell/m = L/d
    M = r*m
    E = (s-r)*M*d+r*(s-1)*m*L
    assert E*q == M*(r-1)*S*d
    T = M*d+r*m*L
    a0 = r*(s-1)*S**2*T
    a1 = S*((r*r+2*r-(2*r+1)*s)*T-r*(r*r-1)*m*L)/2
    Xnum = r*(2*S*v+q*(v-1))-beta*v
    assert 2*v*(a0+a1*beta)+E*(v*beta**2+Xnum*(beta-S)) == 0
    # J/m is affine in m, even when one of its two coefficients vanishes.
    nn = M+r*r+r+1   # n=nn/r
    ellnum=m*L
    raw = r*nn**2*d**2 + ((r+1)*ellnum-(r*r+4*r+1)*d)*nn*r*d
    raw += r*r*(ellnum**2 - 3*(r+1)*ellnum*d + 3*(r*r+r+1)*d**2)
    factored = r*m*(r*(L+d)*(L+r*d)*m+(r-1)**2*((r+1)*L+r*d)*d)
    assert raw == factored


def invariant_parent():
    # Check in the double cover x^2=theta, retaining both genuine J partners.
    # Each pair is a rational function in x,a,q,m with literal denominators.
    C=fmpq_mpoly_ctx.get(("x","a","q","m"))
    x,a,q,m=C.gens()
    one=C.constant(1)
    def frac(A,B):
        assert B
        g=A.gcd(B)
        return A//g,B//g
    def poly(z):
        return z*one,one
    def times(A,B):
        return frac(A[0]*B[0],A[1]*B[1])
    def plus(A,B):
        return frac(A[0]*B[1]+A[1]*B[0],A[1]*B[1])
    def neg(A):
        return -A[0],A[1]
    def minus(A,B):
        return plus(A,neg(B))
    def ratio(A,B):
        return frac(A[0]*B[1],A[1]*B[0])
    def same(A,B):
        return A[0]*B[1]==A[1]*B[0]
    def reflected(A):
        return tuple(p.compose(-x,a,q,m) for p in A)
    t=x*x
    S=frac(1+x,1-x); R=frac(a+x,a-x); O=poly(1)
    assert same(ratio(minus(S,O),plus(S,O)),poly(x))
    assert same(times(poly(x),ratio(plus(R,O),minus(R,O))),poly(a))
    assert same(times(S,reflected(S)),O) and same(times(R,reflected(R)),O)
    g=frac((1-a)*q+2,q)
    L=ratio(g,poly(a-x))
    assert same(reflected(L),ratio(L,R))
    assert same(plus(R,ratio(O,R)),frac(2*(a*a+t),a*a-t))
    # H, J descended by genuine parent units. No norm over unknown roots.
    H=plus(times(minus(S,R),minus(S,times(R,R))),times(times(S,R),times(L,poly(m))))
    Hunit=times(minus(times(S,S),O),times(R,minus(R,O)))
    Hbar=plus(frac((a-1)*(a*a-2*a+t),2*(a*a-t)),times(g,frac((1-t)*m,8*t)))
    assert same(H,times(Hunit,Hbar))
    A=plus(poly(a),g)
    J1=ratio(minus(times(A,A),poly(t)),poly(a*a-t))
    J0=times(frac(4*t,(a*a-t)**2),plus(times(poly(2*a),g),poly(a*a-t)))
    Jbar=times(poly(m),plus(times(J1,poly(m)),J0))
    known1=ratio(times(plus(L,O),plus(L,R)),R)
    h=ratio(minus(R,O),R)
    known0=times(times(h,h),plus(times(plus(R,O),L),R))
    assert same(known1,J1) and same(known0,J0)
    assert same(Jbar,reflected(Jbar)) and same(Hbar,reflected(Hbar))


def reduce_field(poly):
    return divmod(poly,f)[1]


def fraction(N,D):
    N = reduce_field(N)
    assert D and D.degrees()[4] == 0
    g = N.gcd(D)
    return N//g,D//g


def add(a,b):
    return fraction(a[0]*b[1]+a[1]*b[0],a[1]*b[1])


def multiply(a,b):
    return fraction(a[0]*b[0],a[1]*b[1])


def negate(a):
    return -a[0],a[1]


def primitive(H):
    if not H:
        return H
    coefficients = H.coeffs()
    return H*(lcm(*(int(c.q) for c in coefficients)))/gcd(*(int(c.p) for c in coefficients))


def strip(H,units):
    for unit in units:
        while H and not H%unit:
            H=H//unit
    return primitive(H)


def coefficient(poly,index,degree):
    return RING.from_dict({m[:index]+(0,)+m[index+1:]:c for m,c in poly.to_dict().items() if m[index]==degree})


def at_origin(terms):
    # n=1+r+1/r, ell=0 at the origin of the auxiliary ray.
    degree = max([0]+[m[0] for m,c in terms if m[3]==0])
    result = zero
    for (en,es,er,el,ek),c in terms:
        if el==0:
            result += fmpq(c)*(r*r+r+1)**en*s**es*r**(er+degree-en)*k**ek
    return fraction(result,r**degree)


def derivative(terms,index):
    return [(tuple(e-1 if i==index else e for i,e in enumerate(m)),fmpq(c)*m[index])
            for m,c in terms if m[index]]


def row_jet(row,mixed,beta,ell_slope):
    # Return the value and the m derivative for the Y-free and Y-linear parts.
    result = [[ZERO,ZERO],[ZERO,ZERO]]
    for (i,j,t),encoded in row:
        N,D = encoded["real"],encoded["den"]
        assert not encoded["imag"] and all(not m[0] and not m[3] for m,c in D)
        den = at_origin(D)
        multiplier = (den[1]*beta**t,den[0])
        for _ in range(i):
            multiplier = multiply(multiplier, mixed)
        value = multiply(at_origin(N),multiplier)
        deriv = add(at_origin(derivative(N,0)),multiply(ell_slope,at_origin(derivative(N,3))))
        result[0][j] = add(result[0][j],value)
        result[1][j] = add(result[1][j],multiply(deriv,multiplier))
    return result


def zero_test(rows):
    # Z represents X+b/2. Here v is an unconstrained formal value of beta.
    base = [s,s-1,s+1,r,r-1]
    X = (Z-v/2,one)
    anchor = row_jet(rows[0],X,v,ZERO)[0]
    assert anchor[1][0]==anchor[1][1]
    factors = [(s*s-1)*r-(s-r**e)*Z for e in (1,2)]
    W = []
    for i in QUADRATICS:
        a,b = row_jet(rows[i],X,v,ZERO)[0]
        N,D = add(a,multiply(negate(anchor[0]),b))
        assert strip(D,base).is_constant()
        h,rem = divmod(N,factors[0]*factors[1])
        assert not rem and h.degrees()[3]==0
        h=strip(h,base)
        constant,leading = coefficient(h,2,0),coefficient(h,2,1)
        assert h==constant+leading*Z
        W.append((constant,leading))
    minor = reduce_field(W[0][0]*W[1][1]-W[1][0]*W[0][1])
    residual,rem = divmod(minor,s*(s-1)*(s+1)*r*(s-r)**2*(s-r*r)**2)
    assert not rem and residual and all(not any(m[:4]) for m in residual.to_dict())
    conjugate = coefficient(residual,4,0) + coefficient(residual,4,1)*(-2-k)
    assert reduce_field(residual*conjugate).is_constant() and reduce_field(residual*conjugate)

    # On s=r or s=r^2 the minor vanishes, but the first residual linear
    # form becomes a nonzero field constant times known units, independent of Z.
    for d in (1,2):
        linear=W[0][0]+Z*W[0][1]
        closed=linear.compose(r**d,r,Z,v,k)
        gates=[r,r-1,r+1]+([r*r+1] if d==2 else [])
        residual=strip(closed,gates)
        assert residual and all(not any(m[:4]) for m in residual.to_dict())


def determinant(matrix):
    # Division-free Leibniz expansion, with shared minors for column subsets.
    n = len(matrix)
    current = {0:one}
    for row in matrix:
        following = {}
        for used,value in current.items():
            for j,x in enumerate(row):
                if x and not used&(1<<j):
                    index=used|(1<<j)
                    sign=(-1)**((used>>(j+1)).bit_count())
                    following[index]=following.get(index,zero)+sign*reduce_field(value*x)
        current=following
    return current.get((1<<n)-1,zero)


def resultant_s(A,B):
    a,b = A.degrees()[0],B.degrees()[0]
    first = [coefficient(A,0,i) for i in range(a+1)]
    second = [coefficient(B,0,i) for i in range(b+1)]
    rows = [[zero]*i+first+[zero]*(b-i-1) for i in range(b)]
    rows.extend([zero]*i+second+[zero]*(a-i-1) for i in range(a))
    return determinant(rows)


def rational_sylvester(A,B):
    da,db = A.degrees()[1],B.degrees()[1]
    dimension = 2*(da+db)
    matrix = fmpq_mat(dimension,dimension)
    for poly,shifts,col in ((A,db,0),(B,da,db)):
        for (ds,dr,dZ,dv,dk),scalar in poly.to_dict().items():
            assert ds==dZ==dv==0 and dk<=1
            block = ((0,0,1),(1,1,1)) if dk==0 else ((0,1,1),(1,0,1),(1,1,-2))
            for shift in range(shifts):
                for i,j,c in block:
                    matrix[2*(shift+dr)+i,2*(shift+col)+j] += c*scalar
    assert matrix.rank()==dimension
    return da,db


def first_jet(rows,branch):
    t = r**branch
    beta=(s+1)*(v+1)
    zval=fraction(r*(s*s-1),s-t)
    mixed=add(zval,(-beta/2,one))
    slope=fraction((r-1)*(s-t)*(v-1)-2*(s-r)*(t-1)*v,2*(t-1)*v*(s-1))
    base=[s,s-1,s+1,r,r-1,s-r,s-r*r]+([r+1] if branch==2 else [])
    units=[s,s-1,s+1,r,r-1,s-t,v,v-1,v+1]+([r+1] if branch==2 else [])
    anchor0,anchor1=row_jet(rows[0],mixed,beta,slope)
    assert anchor0[1][0]==anchor0[1][1] and not anchor1[1][0]
    R=[]
    for i in QUADRATICS:
        a,h=row_jet(rows[i],mixed,beta,slope)
        W0=add(a[0],multiply(negate(anchor0[0]),a[1]))
        assert not W0[0]
        N,D=add(add(h[0],multiply(negate(anchor1[0]),a[1])),multiply(negate(anchor0[0]),h[1]))
        assert strip(D,units).is_constant()
        g=strip(N,units)
        assert g.degrees()[3] == (1 if branch==1 else 3)
        if branch==2:
            assert 2*coefficient(g,3,3)==coefficient(g,3,2)-coefficient(g,3,0)
        R.append([coefficient(g,3,e) for e in range(2 if branch==1 else 3)])
    sets = ((0,5),(2,3),(0,2)) if branch==1 else ((0,2,3),(0,2,5),(0,4,5))
    minors = [strip(determinant([R[i] for i in ids]),base) for ids in sets]
    polynomials = [strip(resultant_s(minors[0],g),base) for g in minors[1:]]
    # The s=r^(3-branch) boundary is compatible with s!=r^branch.
    other = 3-branch
    r_units = [r,r-1,r+1]+([r*r+1] if other==2 else [])
    closed = [[entry.compose(r**other,r,Z,v,k) for entry in row] for row in R]
    ids = ((0,2),(0,5)) if branch==1 else ((0,1,2),(0,2,4))
    pair = [strip(determinant([closed[i] for i in I]),r_units) for I in ids]
    assert rational_sylvester(*pair) == ((2,3) if branch==1 else (1,1))
    return rational_sylvester(*polynomials)


def minus_one(rows):
    # A2=0 and r=-1 forces v=1. Keep the slope ell/m free to avoid
    # the denominator r+1 in the other first-jet calculation.
    beta=2*(s+1)
    mixed=(-beta,one)
    ell_slope=(v,one)
    anchor0,anchor1=row_jet(rows[0],mixed,beta,ell_slope)
    R=[]
    for i in QUADRATICS:
        a,h=row_jet(rows[i],mixed,beta,ell_slope)
        N,D=add(add(h[0],multiply(negate(anchor1[0]),a[1])),multiply(negate(anchor0[0]),h[1]))
        den=strip(D.subs({"r":-1}),[s,s-1,s+1])
        assert den and den.is_constant()
        g=strip(N.subs({"r":-1}),[s,s-1,s+1])
        assert g.degrees()[3]==1
        R.append([coefficient(g,3,j) for j in range(2)])
    minors=[strip(determinant([R[0],R[i]]),[s,s-1,s+1]) for i in (2,5)]
    residual=resultant_s(*minors)
    assert residual == -4489008*k+1859408
    assert reduce_field(residual*(4489008*(2+k)+1859408)).is_constant()
    assert reduce_field(residual*(4489008*(2+k)+1859408))


def main():
    resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
    signal.alarm(120)
    ray_chart()
    invariant_parent()
    assert sha256((ROOT/CERT).read_bytes()).hexdigest()==DIGEST
    packet=archive(CERT)["fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference"]
    rows=packet["actual_h_one_all15_original_quadratics"]
    bounds=[]
    for i,row in enumerate(rows):
        d=0
        for (dx,dy,db),e in row:
            assert all(m[0]==m[3]==0 for m,c in e["den"])
            d=max(d,max(m[0]+m[3]+dy for m,c in e["real"]))
        bounds.append(d)
    assert bounds == [1,2,2,2,2,2,3,3,3,3,2,3,3,3,3]
    zero_test(rows)
    assert first_jet(rows,1)==(6,11)
    assert first_jet(rows,2)==(14,24)
    minus_one(rows)
    print("PASS whole genuine invariant-ray cover of degree at most two, all boundaries, exact rational ranks 34/76 and 10/4.")


if __name__ == "__main__":
    main()
