#!/usr/bin/env python3
"""Exclude Aa=1, kj=-1 by four matching rows and the native six-coordinate identity."""
from itertools import combinations
from math import prod

from flint import fmpq_mpoly_ctx

from verify_first_I_gdim280_unrestricted_parent import source_matrix, COLUMNS
from verify_first_I_strategy279_joint_nil_phase import Q, projected_forms

R = fmpq_mpoly_ctx.get(("M","s","r","L","k","d","y"))
M,s,r,L,k,d,y = R.gens()
one,zero = R.constant(1),R.constant(0)
K = k*k-1
qm = K-2*k
units = (s,s-1,s+1,r,r-1,r+1,s-r,s-r*r,k,k-1,k+1,k*k+2*k-1,d,y)


def trim(p):
    if not p:
        return p
    for g in units:
        while not p%g:
            p //= g
    return p/p.leading_coefficient()


def at(p,i,value):
    return p.compose(*(value if i==j else q for j,q in enumerate(R.gens())))


def plug(p,repl):
    if not p:
        return p
    deg = p.degrees()
    return trim(sum((v*prod(repl[i][0]**h*repl[i][1]**(deg[i]-h) if i in repl else R.gen(i)**h
                            for i,h in enumerate(mon)) for mon,v in p.to_dict().items()),zero))


def source():
    C = fmpq_mpoly_ctx.get(("M","u","A","L","k","d","y"))
    m,u,A,l,kk,dd,e = C.gens()
    o,z,rr = C.constant(1),C.constant(0),u*A
    nn = (m*e+rr*rr+rr+1,rr)
    first = ((u,o),(A,o),(e*l-rr-1,u),(kk,o))
    second = ((o,u),(o,A),((l+1)*e-rr-1,A),(-o,kk))
    args,swapped = (nn,*first,*second[1:]),(nn,*second,*first[1:])

    def values(polys,args):
        bounds = [max(0,max(p.degrees()[i] for p in polys)) for i in range(len(args))]
        return [sum((v*prod(a**t*b**(h-t) for (a,b),h,t in zip(args,bounds,mon))
                     for mon,v in p.to_dict().items()),z) for p in polys]

    def descend(polys):
        low = min(j-h for p in polys for _,j,h,*tail in p.monoms())
        assert all((j-h-low)%2==0 for p in polys for _,j,h,*tail in p.monoms())
        return [R.from_dict({(i,(j-h-low)//2,h,b,x,v,w):c
                             for (i,j,h,b,x,v,w),c in p.to_dict().items()}) for p in polys]

    rows = []
    for pair in projected_forms():
        a,b = values(pair,args)
        rows.append(trim(descend([a-rr*dd*b])[0]))
    n,U,aa,c,ratio,a,cc,j = Q.gens()
    E = n*aa*(U-aa)+(U*U-1)*aa*c+U*aa**3-1
    B = n*U*U*aa*a-n*U*aa-U*U*aa*c+(U*U-1)*aa*cc+U*U*c*a+U*U-U*aa*aa*a
    pair = (2*U*U*ratio*E,(ratio*ratio-1)*B)
    f,g = values(pair,args)
    h,t = values(pair,swapped)
    rows.extend([trim(descend([f-rr*dd*g])[0]),trim(descend([t-rr*dd*h])[0])])

    # Authentic Q0,Q1,Q10 in the four physical coordinates, keeping the x2 coefficients aligned.
    den = 2*(1-u**4)
    point = ((1-dd)*(u*u+rr),-(1+dd)*(1-u**4),den,den)
    matrix = source_matrix()
    coeff = []
    for index in (0,1,10):
        pair = [z,z]
        for v,mon in zip(values(matrix[index],(nn,*first)),COLUMNS):
            pair[mon[2]] += v*prod(p**i for p,i in zip(point,mon))
        coeff.append(descend(pair))
    physical = [trim(a*coeff[2][1]-b*coeff[2][0]) for a,b in coeff[:2]]
    return rows,physical


def affine(p):
    assert all(mon[0]+mon[3]<=1 for mon in p.monoms())
    return p.derivative(0),p.derivative(3),at(at(p,0,zero),3,zero)


def wedge(a,b):
    return a[0]*b[1]-a[1]*b[0]


def cramer(a,b):
    return a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],wedge(a,b)


def determinant(p,q,h):
    a,b,c = map(affine,(p,q,h))
    return trim(wedge(a,b)*c[2]+wedge(b,c)*a[2]+wedge(c,a)*b[2])


def scale_checks(rows,graph):
    forms = [rows[i] for i in (0,2,6,7)]+[graph]
    # At d=1 the direct graph and two matching rows force qm=0.
    a,b,e,t,G = [trim(at(p,5,one)) for p in forms]
    assert determinant(a,e,G)==qm
    lines = [affine(trim(p%qm)) for p in (a,b,e,t)]
    assert all(not x for x,_,_ in lines)
    h = [trim(wedge(p[1:],q[1:])%qm) for p,q in combinations(lines,2)]
    assert h[5]==trim(2*s*r-s+r*r-2*r)
    for i,expected in ((1,r-2),(2,2*r-1)):
        assert trim(h[5].resultant(h[i],1)%qm)==trim((3*k+1)*expected)
    # These last two residual factors cannot both vanish when 3k+1 is a unit.
    assert trim((3*k+1).resultant(qm,4))==one
    # At d=-1 the second graph determinant gives the required contradiction after s-elimination.
    a,_,e,t,G = [trim(at(p,5,-one)) for p in forms]
    trace = r*(s-1)*qm+(r*r-s)*K
    assert determinant(e,t,G)==trim(trace)
    den,num = trace.derivative(1),-at(trace,1,zero)
    assert plug(determinant(a,e,G),{1:(num,den)})==trim(qm*(r*K-qm))


def last_field(rows,physical):
    # A primitive element for the compositum with k²−2k−1=0, d²+d+1=0.
    f = k**4+2*k*k+25
    kp = 1+(3*k-k**3)/10
    dp = (-10+7*k+k**3)/20
    assert f.factor()[1]==[(f,1)] and not (kp*kp-2*kp-1)%f and not (dp*dp+dp+1)%f
    def spec(p):
        return trim(p.compose(M,s,r,L,kp,dp,y)%f)
    def norm(p):
        return trim(p.resultant(f,4))
    rows = list(map(spec,rows))
    n,x,h = (p%f for p in cramer(affine(rows[6]),affine(rows[7])))
    g = n.gcd(x).gcd(h)
    n,x,h = n//g,x//g,h//g
    assert norm(h)==one
    def solve(p):
        return trim(plug(p,{0:(n,h),3:(x,h)})%f)
    lines = [solve(rows[i]) for i in (1,4)]
    assert all(p.degrees()[6]==1 for p in lines)
    pairs = [(p.derivative(6),at(p,6,zero)) for p in lines]
    W = trim(wedge(*pairs)%f)
    determinants = [solve(spec(p)) for p in physical]
    norms = []
    for i,j in ((0,0),(0,1),(1,0)):
        a,b = pairs[j]
        T = trim(plug(determinants[i],{6:(-b,a)})%f)
        norms.append(norm(trim(W.resultant(T,2)%f)))
    assert [p.degrees()[1] for p in norms]==[60,100,48]
    assert norms[0].gcd(norms[1]).gcd(norms[2]).is_constant()


def verify():
    rows,physical = source()
    V,Q0,B = r*(s-1),d*(s-r*r),d*(1-r*r)
    graph = trim(K*(r-1)*M*Q0*(Q0+V)+((s-r)*M+V*L)*B*(K*Q0+qm*V))
    S = r*(s-1)
    J = r*r-s
    H = d*qm*(k*k+k*d+k-d)
    G = K*(k*k*d**3-k*d**3-k-1)
    assert determinant(rows[0],rows[6],rows[7])==trim(S*H+J*G)
    assert determinant(rows[6],rows[7],graph)==trim((d-1)*(S*d*qm-J*K*(d*d+d+1)))
    g = K*(d*d+1)+2*k*d
    assert trim(-H*K*(d*d+d+1)-G*d*qm)==trim((d+1)*qm*g)
    assert K*(d*d+d+1) == g+d*qm
    scale_checks(rows,graph)
    last_field(rows,physical)
    print("PASS: the entire inverse intrinsic ratio locus kj=-1 on Aa=1 is empty.")


if __name__=="__main__":
    verify()
