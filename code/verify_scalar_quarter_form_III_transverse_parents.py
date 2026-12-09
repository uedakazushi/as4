"""Third-form joint nil parents never meet at a genuine AS pencil."""
from functools import cache

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_scalar_quarter_form_III_reflection_free import original_pencil, zero_matrix


def determinant(matrix, variables):
    domain = sp.QQ.poly_ring(*variables)
    return sp.factor(domain.to_sympy(DomainMatrix.from_Matrix(matrix).convert_to(domain).det()))


def primitive(value, units):
    coeff, factors = sp.factor_list(value)
    assert coeff
    return sp.expand(sp.prod(f**n for f,n in factors if all(sp.cancel(f/u) not in (1,-1) for u in units)))


def pfaffian(matrix):
    @cache
    def pf(indices):
        if not indices:
            return 1
        return sp.factor(sum((-1)**(j-1)*matrix[indices[0],indices[j]]*pf(indices[1:j]+indices[j+1:])
                             for j in range(1,len(indices))))
    return pf


def reduced(R,v,L,t,k,j):
    # Rows 2 and 9, and 17 and 21, provide the two radical equations at all ratios.
    b = (R[2,:]/(k+1)).applyfunc(sp.cancel)
    c = (R[17,:]/(j+1)).applyfunc(sp.cancel)
    assert zero_matrix(2*R[9,:]+(k-1)*b)
    assert zero_matrix(2*R[21,:]-(j-1)*c)
    source = sp.Matrix.vstack(b, R[3,:], R[4,:], R[7,:], R[11,:], R[12,:], R[14,:],
                              c, R[18,:], R[22,:], (k+1)*R[1,:]+2*(k-1)*R[8,:],
                              (j+1)*R[13,:]-2*(j-1)*R[20,:])
    B = sp.Matrix.vstack(b,c)
    pivot = B[:,[1,7]]
    assert sp.cancel(pivot.det()-t/4) == 0
    sub = dict(zip([v[1],v[7]], -pivot.inv()*B*sp.Matrix([0 if i in (1,7) else x for i,x in enumerate(v)])))
    linear = (source*sp.Matrix(v)).subs(sub,simultaneous=True).applyfunc(sp.factor)
    keep = (2,3,4,5,8,9,10,11)
    T = linear[[i for i in range(12) if linear[i] != 0],:].jacobian([v[i] for i in keep])
    assert all(not q.has(v[0],v[6]) for q in linear)
    assert T.shape == (10,8)
    return T


def check_open(T,R,C,v,L,t,k,j):
    indices = [(1,2,3,5,6,7,9),(1,2,3,5,6,7,8),(0,1,4,5,6,7,9),
               (0,1,2,3,5,6,7),(0,1,2,3,4,5,8),(1,2,3,5,7,8,9)]
    # This permanent null vector has nonzero v2 and zero v3, so is independent of any true phase.
    ghost = sp.Matrix([-2,0,-t,2,0,t*t,2*t,0])
    assert zero_matrix(T*ghost)
    M = (t*T[:,1:]).applyfunc(sp.cancel)
    variables = (L,t,k,j)
    polynomials = [primitive(determinant(M[rows,:],variables),[t,L,t-1,t-L]) for rows in indices]
    basis = sp.groebner(polynomials,*variables,domain=sp.QQ,order="grevlex")
    want = [j*k+j+k-1,(k*k+1)*(-L*k+L+k*t),(k-1)*(k*k+1)*(2*k*t-k+1)]
    assert all(basis.reduce(sp.expand(f))[1] == 0 for f in want)
    def special(equation, condition):
        extra = sp.groebner([q.as_expr() for q in basis.polys]+[equation],*variables,
                            domain=sp.QQ,order="grevlex")
        assert extra.reduce(sp.expand(condition))[1] == 0
    special(k-1,t)
    special(k*k+1,L*(2*t-1)-t*t)

    # k=+i, j=-i; conjugation covers the other sign. Parameter choices v3,v10.
    rv = R.subs({L:t*t/(2*t-1), k:sp.I, j:-sp.I},simultaneous=True).applyfunc(sp.cancel)
    cols = [i for i in range(12) if i not in (3,10)]
    rows = (1,2,3,4,7,8,11,12,13,14)
    field = sp.QQ_I.frac_field(t)
    H = DomainMatrix.from_Matrix(rv[rows,cols]).convert_to(field)
    assert sp.cancel(field.to_sympy(H.det())/((16*sp.I-16)*t*t*(t-1))) == 1
    B = DomainMatrix.from_Matrix(-rv[rows,[3,10]]).convert_to(field)
    h = H.inv().matmul(B).to_Matrix().applyfunc(sp.factor)
    z = sp.Matrix(v)
    z[3] = 1
    for i,col in enumerate(cols):
        z[col] = h[i,0]+h[i,1]*v[10]
    assert zero_matrix(rv*z)
    mat = C.subs(dict(zip(v,z)),simultaneous=True).subs(L,t*t/(2*t-1)).applyfunc(sp.factor)
    pf = pfaffian(mat)
    assert sp.cancel(pf((*range(6),6,9))-sp.I*pf(tuple(range(6)))/2) == 0


def check_fixed(T,R,C,v,L,t,k,j):
    # Direction t=1 modulo the additional common null vector with v3=0,v11=1.
    m = T.subs(t,1)
    assert zero_matrix(m*sp.Matrix([0,0,0,-1,-1,0,0,1]))
    M = m[:,1:-1]
    indices = [(1,2,5,7,8,9),(1,2,4,6,7,8),(0,1,2,5,6,8)]
    pp = [primitive(determinant(M[ix,:],[L,k,j]),[L,L-1]) for ix in indices]
    gb = sp.groebner(pp,k,j,order="lex",domain=sp.QQ)
    assert all(gb.reduce(f)[1] == 0 for f in (k+1,j-1))

    rr = R.subs({t:1,k:-1,j:1})
    rows = (1,3,4,7,8,9,12,13,20)
    field = sp.QQ.frac_field(L)
    H = DomainMatrix.from_Matrix(rr[rows,:9]).convert_to(field)
    B = DomainMatrix.from_Matrix(-rr[rows,9:]).convert_to(field)
    assert sp.cancel(field.to_sympy(H.det())-16*(2*L-1)) == 0
    vs = (H.inv().matmul(B).to_Matrix()*sp.Matrix(v[9:])).col_join(sp.Matrix(v[9:]))
    assert zero_matrix(rr*vs)
    pf = pfaffian(C.subs(dict(zip(v,vs)),simultaneous=True).applyfunc(sp.factor))
    P = pf(tuple(range(6)))
    assert sp.cancel(pf((*range(6),6,9))-vs[3]*P/2) == 0

    rr = R.subs({t:1,L:1})
    basis = sp.Matrix.vstack(rr.subs({k:0,j:0}),rr.diff(k),rr.diff(j)).nullspace()
    assert len(basis) == 3
    z = sp.Matrix.hstack(*basis)*sp.Matrix(v[9:])
    assert pfaffian(C.subs(L,1).subs(dict(zip(v,z)),simultaneous=True))(tuple(range(6))) == 0
    indices = [(10,20,7,17,8,13,18,22,4),(5,20,19,18,8,4,7,22,11),
               (5,21,18,11,22,13,8,1,7),(20,1,18,17,22,5,11,13,7),
               (5,11,22,7,8,17,12,1,20),(2,3,12,1,7,13,19,11,18),
               (21,9,22,4,13,20,1,7,11),(13,19,14,11,9,4,3,7,1),
               (12,22,4,18,1,17,7,11,20)]
    gb = sp.groebner([determinant(rr[ix,:9],[k,j]) for ix in indices],k,j,domain=sp.QQ)
    assert list(gb) == [1]


def check_axis(R,C,v,L,t,k,j):
    H = R.subs(t,0)
    g,h = sp.symbols("g h")
    # g is the nonzero first c-contraction component up to a nonzero scalar.
    radical = {v[3]:1,v[11]:0,v[7]:g+L*v[8]+2*v[9],v[1]:g-2*L-2*v[10]+2*v[2]-2*v[4]+2*v[5]}
    eqs = list((H*sp.Matrix(v)).subs(radical,simultaneous=True))+[h*L*g-1]
    remaining = (v[2],v[4],v[5],v[6],v[8],v[9],v[10],g,k,j,L,h)
    basis = sp.groebner(eqs,*remaining,domain=sp.QQ,order="grevlex")
    vals = {v[2]:2*L,v[4]:0,v[5]:-L-g/2,v[6]:-L*g,v[8]:-g/2,v[9]:-3*g/4,v[10]:-L}
    assert all(basis.reduce(sp.expand(x-f))[1] == 0 for x,f in vals.items())
    K = C.subs(radical,simultaneous=True).subs(vals,simultaneous=True).applyfunc(sp.factor)
    pf = pfaffian(K)
    P = pf(tuple(range(6)))
    assert sp.cancel(4*pf((*range(6),8,9))-(g-2*L)*P) == 0
    assert sp.cancel(pf((*range(6),6,7)).subs(g,2*L)+L**3*(L-2)) == 0
    assert sp.cancel((P+2*pf((*range(6),6,9))).subs({g:4,L:2},simultaneous=True)) == 0


def check():
    L,frame,_,_,v,C = original_pencil()
    a,b,c,d = [sp.eye(4)[:,z] for z in range(4)]
    t,k,j = sp.symbols("t k j")
    w = t*(a-L*b)+d-c
    def relation(nil,ratio):
        n1 = sp.kronecker_product(nil,w)
        n2 = sp.kronecker_product(w,nil)
        vector = frame.T*((n1-n2)/sp.I-ratio*(n1+n2))
        return (C*vector).jacobian(v)
    R = relation(b,k).col_join(relation(c,j)).applyfunc(sp.factor)
    T = reduced(R,v,L,t,k,j)
    check_open(T,R,C,v,L,t,k,j)
    check_fixed(T,R,C,v,L,t,k,j)
    check_axis(R,C,v,L,t,k,j)
    rho = sp.Symbol("rho")
    known = (2-4*rho,-2,-2,-2,0,1,rho,sp.Rational(1,2),0,sp.Rational(3,4),1,sp.Rational(1,2))
    W = (frame*C*frame.T).subs(dict(zip(v,known)),simultaneous=True).subs(L,sp.Rational(1,2))
    assert W[4+2,4+3] == W[8,8+1] == 0
    assert all(sp.cancel(z) != 0 for z in (W[4,4+2],W[8+1,8+3]))
    print("PASS third form all genuine AS: the two nil radical planes are complementary for every nonzero parameter")


if __name__ == "__main__":
    check()
