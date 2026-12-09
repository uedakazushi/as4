"""Classify the transverse resonance axes and exclude the generic transverse third-form chart."""
from functools import cache

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_scalar_quarter_form_III_reflection_free import original_pencil, zero_matrix
from verify_scalar_quarter_form_III_transverse_parents import determinant, pfaffian, primitive, reduced


def sources():
    L,frame,_,_,v,C = original_pencil()
    a,b,c,d = [sp.eye(4)[:,i] for i in range(4)]
    t,p,k,j = sp.symbols("t p k j")
    def relation(nil,w,ratio):
        left,right = sp.kronecker_product(nil,w),sp.kronecker_product(w,nil)
        z = frame.T*((left-right)/sp.I-ratio*(left+right))
        return (C*z).jacobian(v)
    row_b = relation(b,t*a+d-c,k)
    row_c = relation(c,p*(a-L*b)+d,j)
    column_c = relation(c,a-L*b,j)
    return L,t,p,k,j,v,C,row_b,row_c,column_c


def check_axes(L,t,k,j,v,C,b,c_infty):
    R = b.subs(t,0).col_join(c_infty)
    h = sp.Symbol("h")
    z = v[10]
    normalized = {v[3]:1,v[7]:L*v[8]-2*v[11]+2*v[9],v[1]:-2*L-2*z+2*v[2]-2*v[4]+2*v[5]}
    eq = (R*sp.Matrix(v)).subs(normalized,simultaneous=True)
    variables = [v[i] for i in (2,4,5,6,8,9,10,11)]+[k,j,L,h]
    gb = sp.groebner(list(eq)+[h*L*v[11]-1],*variables,order="grevlex",domain=sp.QQ)
    values = {v[11]:-j*L**2,v[8]:L*(1-j),v[2]:L*(1+j),v[4]:L*(1-j)/2,
              v[5]:z+L*(1-j),v[9]:(L*z-(1+j)*L**2)/2}
    for relation in [k-j,j*j-1,z*(j-1),*(x-f for x,f in values.items())]:
        assert gb.reduce(sp.expand(relation))[1] == 0
    K = C.subs(normalized,simultaneous=True).subs(values,simultaneous=True)
    assert pfaffian(K.subs({j:-1,z:0}))(tuple(range(6))) == 0
    pf = pfaffian(K.subs(j,1).applyfunc(sp.factor))
    P = pf(tuple(range(6)))
    x,y = v[0],v[6]
    assert sp.cancel(P-z*(L**2*x-y)) == 0
    assert sp.cancel(2*pf((*range(6),6,11))+(z**2-2*L**3)*(L**2*x-y)) == 0
    equation = sp.Poly(z**2-2*L**3,z,domain=sp.QQ.poly_ring(L,x,y)).as_expr()
    yy = 2*L*z-2*L**3+2*L**2-L**2*x
    assert sp.rem(2*pf((*range(6),6,9))+z*(y-yy),equation,z).expand() == 0
    g = -L**2+L*x+L*z-L+x*z-2*z
    assert sp.rem(pf((*range(6),6,8)).subs(y,yy)-2*L**3*g,equation,z).expand() == 0
    assert sp.rem(((L+z)*P).subs(y,yy)-2*L**2*z*g,equation,z).expand() == 0


def check_open(L,t,p,k,j,v,C,rb,rc):
    R = rb.col_join(rc).applyfunc(sp.factor)
    T = reduced(R,v,L,p,k,j)
    M = (p*T).applyfunc(sp.cancel)
    assert zero_matrix(T[1,:]-sp.Matrix([[t*(k-1),-2*t*(t-L),0,0,0,0,k-1,0]]))
    f = j*k*p-j*k+j*p-j-k*p-k-p+1
    D = j*p-j-k*p
    S = j*k+j+k-1
    indices = [(0,1,3,4,5,6,7,8),(0,1,2,4,5,7,8,9)]
    variable = (L,t,p,k,j)
    units = (t,p,L,p-1,p-t,t-L)
    q1,q2 = [primitive(determinant(M[ix,:],variable),units) for ix in indices]
    assert sp.cancel(q1/(j*(k-1)*(f+2*k*t))) in (1,-1)
    assert sp.cancel(q2/((j-1)*(k-1)*(L*D+k*p*t))) in (1,-1)
    assert sp.cancel(q2.subs(j,0)/(k*p*(t-L)*(k-1))) in (1,-1)
    extra = M[(0,1,4,5,6,7,8,9),:].subs({k:0,j:0})
    assert primitive(determinant(extra,[L,t,p]),units) == 1
    xx = {t:-f/(2*k),L:p*f/(2*D)}
    free = [0,2,3,4,5,6,7]
    K = sp.QQ.frac_field(j,k,p)
    E = DomainMatrix.from_Matrix(T[:7,:].subs(xx,simultaneous=True).applyfunc(sp.cancel)).convert_to(K)
    left = E.extract(range(7),free)
    assert K.to_sympy(left.det()) != 0
    pivot = -4*j*(k-1)*(p-1)**2*S**2*f/(k**2*p)
    assert left.det() == K.from_sympy(pivot)
    x = left.inv().matmul(-E.extract(range(7),[1])).to_Matrix()
    vs = sp.Matrix(v)
    keep = (2,3,4,5,8,9,10,11)
    vs[3] = 1
    for i,idx in enumerate(free):
        vs[keep[idx]] = sp.factor(x[i])
    Rchart = R.subs(xx,simultaneous=True).applyfunc(sp.cancel)
    core = (R[2,:]/(k+1)).col_join(R[17,:]/(j+1)).applyfunc(sp.cancel)
    core = core.subs(xx,simultaneous=True).applyfunc(sp.cancel)
    vec = core[:,[1,7]].inv()*core*sp.Matrix([0 if i in (1,7) else q for i,q in enumerate(vs)])
    vs[1],vs[7] = -sp.factor(vec[0]),-sp.factor(vec[1])
    for idx,row in ((0,1),(6,13)):
        eq = (Rchart[row,:]*vs)[0]
        vs[idx] = sp.factor(sp.cancel(vs[idx]-eq/Rchart[row,idx]))
    values = [K.from_sympy(q) for q in vs]
    source = DomainMatrix.from_Matrix(Rchart).convert_to(K)
    full = source.to_dense().rep
    assert all(sum((a*b for a,b in zip(row,values)),K.zero) == K.zero for row in full)
    native = {}
    for i in range(12):
        for m in range(i+1,12):
            expr = C[i,m].expand()
            native[i,m] = sum((K.from_sympy(expr.coeff(z).subs(L,xx[L]))*q for z,q in zip(v,values)),K.zero)
    @cache
    def pf(ii):
        if not ii:
            return K.one
        return sum(((-1)**(m-1)*native[ii[0],ii[m]]*pf(ii[1:m]+ii[m+1:])
                    for m in range(1,len(ii))),K.zero)
    unit = pf(tuple(range(6)))
    main = j**2*(j-k)*(p-1)**4*(j*k-1)*(j*p-j-p)*f**4/(4*k**3*(k-1)**3*D**3*S)
    assert unit == K.from_sympy(main)
    assert pf((*range(6),6,9))/unit == K.from_sympy(-(j+k-2)/(2*(j-k)))
    assert pf((*range(6),6,11))/unit == K.from_sympy(-p*(j+k)*(j*p-j-p)*f/(2*(k-1)*D*S))


def check():
    L,t,p,k,j,v,C,rb,rc,ci = sources()
    check_axes(L,t,k,j,v,C,rb,ci)
    check_open(L,t,p,k,j,v,C,rb,rc)
    print("PASS third form: opposite resonance axes iff lambda=1/2, ordinary transverse open chart empty")


if __name__ == "__main__":
    check()
