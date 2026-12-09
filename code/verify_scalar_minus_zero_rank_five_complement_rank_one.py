"""Three rank-one split lifts. Native residual pivots and exact Hilbert obstructions."""
from itertools import combinations_with_replacement, product

import sympy as sp

from exact_multivariate_hilbert import FractionField, hilbert
from verify_scalar_minus_one_odd_remaining_rank_five import signs
from verify_scalar_minus_zero_rank_five_complement_jordan_final import (
    cross, residual, variables, a,b,c,d,e,f,g,h,i,j,k,l,m,n,o,p,q,r,S,t,u,
)

R, beta, gamma, v, w = sp.symbols("R beta gamma v w")
delta = 1-R
kernel = {h:d,e:beta*k,j:gamma*f,n:beta*r,q:gamma*o,S:beta*gamma*u}


def exact(expr, value):
    assert sp.cancel(expr-value) == 0


def reduce_matrix(M, values):
    return M.subs(values,simultaneous=True).applyfunc(sp.factor)


def raw_residual():
    axis,M = residual(sp.diag(1,0),sp.diag(beta,gamma),ratio=R)
    assert list(axis) == [-d+h,-e+beta*k,-gamma*f+j,-n+beta*r,-gamma*o+q,S-beta*gamma*u]
    V = reduce_matrix(M,kernel)
    corner = V.subs({o:0,r:0})
    assert list(corner.row(0)) == [f,k,0,0,t,u]
    assert list(corner.row(1).applyfunc(sp.cancel)) == [0,0,0,0,delta,0]
    V = V.subs({f:0,o:1,r:v})
    H = V[1:,:]-V[1:,2]*V[0,:]
    pivots = {m:w+R*l*v,d:R*c*v,i:R**2*c*v**2+k*w,
              p:R**2*l*v**2+(R+1)*w*v}
    # The first, second and fourth non-pivot entries determine d,i,p in order.
    for col, coeff in [(0,d),(1,i),(3,p)]:
        exact(sp.diff(H[0,col],coeff),1/R)
    H = reduce_matrix(H,pivots)
    for col in (0,1,3):
        exact(H[0,col],0)
    exact(R*H[0,4],gamma+R*delta-beta*R*v**2-w*t)
    exact(R*H[0,5],delta*v-w*u)
    exact(H[4,0].subs({v:0,w:0}),1)
    H = reduce_matrix(H,{w:1,u:delta*v,t:gamma+R*delta-beta*R*v**2})
    exact(H[3,3],k*l/R)
    exact(H[4,3].subs(l,0),k*(1+R)/R)
    return H


def solve_rank_two(H):
    H = reduce_matrix(H,{R:-1,l:0})
    values = {a:-2*c**2*v,b:2*c**2*v**2+c*k+1,g:-2*c**2*v**3-2*c*k*v}
    for row,col,unknown in [(3,0,a),(3,1,b),(4,1,g)]:
        exact(sp.diff(H[row,col],unknown),-1)
    H = reduce_matrix(H,values)
    exact(2*H[1,3],beta*v**2-gamma+4)
    exact(2*H[2,3],v*(beta*v**2-gamma-4))
    exact(H[3,4].subs(v,0),-beta*k+gamma*c)
    assert reduce_matrix(H,{v:0,gamma:4,c:beta*k/4}).is_zero_matrix


def solve_rank_one(H):
    H = H.subs(k,0)
    eqs = [H[4,col]-R*v*H[3,col] for col in (0,1)]
    exact(eqs[0],b/R-a*v+1)
    exact(eqs[1],g/R-b*v+R**2*v)
    H = reduce_matrix(H,{b:R*a*v-R,g:R**2*a*v**2-R**2*(R+1)*v})
    exact(H[1,0]+H[3,4],-2*R*c)
    exact(H[3,0].subs(c,0),-a*(1+(R-1)*l*v)-l)
    H = reduce_matrix(H,{c:0,a:-l/(1+(R-1)*l*v)})
    axis = H.subs(v,0)
    exact(axis[1,3],-R*(gamma-delta**2)/(R-1))
    assert reduce_matrix(axis,{gamma:delta**2}).is_zero_matrix

    Q = sp.Symbol("Q")
    H = reduce_matrix(H,{v:1,beta:Q+gamma})
    # Keep the same multipliers as in the two displayed cleared pivot equations.
    eq1 = sp.cancel(H[1,3]*(R-1))
    eq2 = sp.cancel(-H[2,3]*(R-1))
    result = sp.resultant(eq1,eq2,Q)
    expected = -2*R*(R-1)**2*(1+(R-1)*l)*(2*l*R*(R-1)+2*R+1)
    assert sp.factor(result/expected) in (-1,1)
    H = reduce_matrix(H,{l:-(2*R+1)/(2*R*(R-1))})
    exact(2*R*(R-1)*H[1,3],(R+1)*Q+R**3+3*R**2-3*R-1)
    H = reduce_matrix(H,{Q:-(R-1)*(R**2+4*R+1)/(R+1)})
    exact(H[1,4],4*R*(gamma-R**2*(R+2)**2/(R+1)**2))
    assert reduce_matrix(H,{gamma:R**2*(R+2)**2/(R+1)**2}).is_zero_matrix


def native_dimension(ratio, slope, ell, bp, bq, extra, coeffs, stop, expected):
    # o=w=1. Build the sixteen native columns before choosing a generic basis.
    lam = ell
    if extra:
        cc, kk = bp/4, sp.S.One
        aa, bb, gg = 0, 1+cc, 0
    else:
        cc, kk = 0, 0
        aa = -lam/(1+(ratio-1)*lam*slope)
        bb = ratio*aa*slope-ratio
        gg = ratio**2*aa*slope**2-ratio**2*(ratio+1)*slope
    values = {a:aa,b:bb,g:gg,c:cc,d:ratio*cc*slope,i:ratio**2*cc*slope**2+kk,
              f:0,k:kk,o:1,r:slope,l:lam,m:1+ratio*lam*slope,
              p:ratio**2*lam*slope**2+(ratio+1)*slope,u:(1-ratio)*slope,
              t:bq+ratio*(1-ratio)-bp*ratio*slope**2,beta:bp,gamma:bq}
    native = native_columns(sp.diag(1,0),bp,bq,ratio,values,coeffs)
    check_dimension(native, FractionField(coeffs),stop,expected)


def native_tensor(eigenform, bp, bq, ratio, values):
    forms = []
    for row,col in cross:
        mat = sp.zeros(4)
        mat[row,col] = mat[col,row] = 1
        forms.append(mat)
    z = sp.zeros(4)
    z[2,3] = z[3,2] = 1
    forms.extend((z,sp.diag(eigenform,sp.diag(bp,bq))))
    basis = sp.Matrix([[form[i,j] for form in forms] for i,j in product(range(4),repeat=2)])
    gram = sp.zeros(6)
    for sym,(row,col) in zip(variables,combinations_with_replacement(range(6),2)):
        gram[row,col] = gram[col,row] = sp.sympify(kernel.get(sym,sym)).subs(values,simultaneous=True)
    C = basis*gram*basis.T
    weights = [0,0,1,ratio]
    def entry(i,j,k,l):
        odd = signs.get((i,j,k,l),0)*(weights[i]-weights[j]+weights[k]-weights[l])
        return C[4*i+j,4*k+l]+C[4*i+l,4*j+k]-C[4*i+k,4*j+l]+odd
    return sp.Matrix(16,16,lambda i,j:entry(*divmod(i,4),*divmod(j,4)))


def native_columns(eigenform, bp, bq, ratio, values, coeffs):
    native = native_tensor(eigenform,bp,bq,ratio,values)
    pivot = list(native.subs({s:3 for s in coeffs}).rref()[1])
    assert len(pivot)==6
    return native[:,pivot]


def check_dimension(native,field,stop,expected):
    rels = [[(i//4,i%4,field.from_sympy(native[i,j])) for i in range(16) if native[i,j]]
            for j in range(6)]
    assert hilbert(rels,field,stop)[0][-1] == expected


if __name__ == "__main__":
    H = raw_residual()
    solve_rank_two(H)
    solve_rank_one(H)
    native_dimension(R,0,l,beta,delta**2,False,[R,l,beta],3,21)
    native_dimension(-1,0,sp.S.Zero,beta,4,True,[beta],4,37)
    native_dimension(R,1,-(2*R+1)/(2*R*(R-1)),(2*R+1)**2/(R+1)**2,
                     R**2*(R+2)**2/(R+1)**2,False,[R],5,59)
    print("PASS: all mixed-support split rank-one lifts fail in degrees three, four or five")
