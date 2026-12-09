"""Exclude the entire t_b=infinity third-form parent branch from its native phase equations."""
from functools import cache
from itertools import combinations

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_scalar_quarter_form_III_reflection_free import zero_matrix
from verify_scalar_quarter_form_III_transverse_open_and_axes import sources


def check():
    L,t,p,k,j,v,C,rb,rc,_ = sources()
    R = rb.diff(t)
    z = sp.Matrix(v)
    D = L*v[8]+v[1]+2*v[10]-2*v[11]-2*v[2]+2*v[4]-2*v[5]-v[7]+2*v[9]
    source = (R*z).subs(v[3],0)
    assert sp.cancel(source[1]-D-(k-1)*v[0]) == 0
    assert sp.cancel(2*source[8]-D+(k+1)*v[0]) == 0
    primary = {v[3]:0,v[0]:1,v[1]:-2*v[10],v[2]:-1,k:0,
               v[4]:-L*v[8]/2+L/2+v[11]+v[7]/2+v[8]-v[9], v[5]:L/2+v[8]+sp.Rational(1,2)}
    assert zero_matrix((R*z).subs(primary,simultaneous=True))
    chosen = [v[i] for i in (1,2,4,5)]
    lin = (R*z).subs({v[3]:0,v[0]:1,k:0},simultaneous=True).jacobian(chosen)
    assert sp.factor(lin[[1,3,4,11],:].det()) in (1,-1,2,-2)

    remaining = (rc*z).subs(primary,simultaneous=True)
    variables = v[6:]
    block = remaining.jacobian(variables)
    full = block.row_join(remaining-block*sp.Matrix(variables))
    rad = (full[5,:]/(j+1)).applyfunc(sp.cancel)
    assert zero_matrix(2*full[9,:]-(j-1)*rad)
    M = sp.Matrix.vstack(rad,*[full[i,:] for i in (0,1,2,8,10)]).applyfunc(sp.factor)
    assert sp.factor(M[:,:6].det(method="domain-ge")) == 4*p*(j-1)*(p-1)*(-2*L*j+j*p-p)
    ghost = sp.Matrix([p*p*(p-L)/2,p*(p-L)/2,-(L+p)/2,(L**2+p**2)/4,p/2,0,1])
    assert zero_matrix(M*ghost)
    assert zero_matrix(full*ghost)

    def chart(substitution,cols,rows,parameters,pivot):
        B = M.subs(substitution,simultaneous=True).applyfunc(sp.cancel)
        field = sp.QQ.frac_field(*parameters)
        H = DomainMatrix.from_Matrix(B[rows,cols]).convert_to(field)
        assert H.det() == field.from_sympy(pivot)
        free = [q for q in range(6) if q not in cols]
        rhs = DomainMatrix.from_Matrix(-B[rows,free+[6]]).convert_to(field)
        x = H.inv().matmul(rhs).to_Matrix()*sp.Matrix([*[variables[q] for q in free],1])
        assignments = dict(zip([variables[q] for q in cols],x.applyfunc(sp.factor)))
        answer = z.subs(primary,simultaneous=True).subs(assignments,simultaneous=True)
        assert zero_matrix(B*sp.Matrix([*answer[6:],1]))
        values = [field.from_sympy(q) for q in answer]
        native = {}
        for i,m in combinations(range(12),2):
            original = C[i,m].expand()
            native[i,m] = sum((field.from_sympy(original.coeff(a))*b for a,b in zip(v,values)),field.zero)
        @cache
        def pf(indices):
            if not indices:
                return field.one
            return sum(((-1)**(q-1)*native[indices[0],indices[q]]*pf(indices[1:q]+indices[q+1:])
                        for q in range(1,len(indices))),field.zero)
        def pf_value(*extra):
            return sp.factor(field.to_sympy(pf((*range(6),*extra))))
        return pf_value

    # At p=0 reflection maps the second parent to the infinite first parent, hence j=0.
    q = chart({p:0,j:0},[0,1,2,5],[0,1,2,3],[L,v[9],v[10]],-3)
    x,y = sp.symbols("x y")
    sub = {v[9]:(x+L*L)/4,v[10]:y}
    P = sp.factor(q().subs(sub))
    assert sp.cancel(P+y*y*(x-3*L)/3) == 0
    f = 3*L*y+x*y-2*x
    assert sp.cancel(q(7,10).subs(sub)/P+f/(12*y)) == 0
    assert sp.cancel(q(8,9).subs(sub)/P+(3*L+x)*(f+6*y*y)/(12*y*(x-3*L))) == 0

    # At p=1 the first minor works whenever j is neither 1 nor -1.
    assert chart({p:1},list(range(5)),list(range(5)),[L,j,v[11]],-2*L*(j-1)**2*(j+1))() == 0
    assert chart({p:1,j:-1},list(range(5)),[0,1,2,3,5],[L,v[11]],16)() == 0
    q = chart({p:1,j:1},list(range(4)),[0,1,4,5],[L,v[10],v[11]],-2)
    y,z1 = v[10],v[11]
    h = 2*L*y+2*y*y+2*y*z1-y-z1
    f = 2*L*y+2*y*y-2*y*z1-y+z1
    assert sp.cancel(q()-(2*y-1)*h/2) == 0
    assert sp.cancel(q(7,9)/q()+z1*f/(2*h)) == 0
    assert sp.cancel(q(9,10)/q()+(f-2*z1*(2*y-1))/(4*h)) == 0

    # For j=1 with p nonzero, reflection of the b parent row forces p=1.
    # On the remaining moving graph, p=2L is impossible when p is nonzero.
    q = chart({p:L,j:-1},list(range(5)),[0,1,2,3,5],[L,v[11]],16*L*L)
    assert sp.cancel(q(9,10)-3*q()/4) == 0
    q = chart({j:p/(p-2*L)},list(range(5)),list(range(5)),[L,p,v[11]],
              -16*L**3*p**2*(p-L)/(p-2*L)**3)
    r,u = sp.symbols("r u")
    ren = {p:r*L,v[11]:L**2*u}
    P = sp.factor(q().subs(ren,simultaneous=True))
    m = L*r**3*u-L*r**3-2*L*r*r*u+2*L*r*r-2*L*r*u+2*L*r+4*L*u-r*r*u+2*r*u
    f = L*r**3*u-L*r**3-6*L*r*r*u+6*L*r*r+10*L*r*u-10*L*r-4*L*u-r*r*u+6*r*u-8*u
    g = f+4*L*((r-2)*u-r)
    assert sp.cancel(P+u*u*(r-2)*(L*r-1)**2*m/(4*r**3)) == 0
    def ratio(i,n):
        return sp.factor(q(i,n).subs(ren,simultaneous=True)/P)
    # Constants and units are displayed in the Japanese proof.
    assert sp.cancel(ratio(7,9)/f * (2*r*m)/(L*u)) in (1,-1)
    assert sp.cancel(ratio(9,10)/g * (4*m)) in (1,-1)
    assert sp.factor(f.subs(u,r/(r-2))) == r*(2*L-1)*(r-4)
    assert sp.cancel(P.subs(u,r/(r-2))+r*(2*L-1)*(L*r-1)**2/(4*(r-2))) == 0
    rem = sp.factor(ratio(7,10).subs({r:4,u:2},simultaneous=True))
    assert rem != 0
    num,den = sp.fraction(rem)
    for poly in (num,den):
        assert all(F in (L,2*L-1,4*L-1) for F,_ in sp.factor_list(poly)[1])
    print("PASS third form: infinite first nil parent and reflected zero second nil parent empty for every parameter")


if __name__ == "__main__":
    check()
