"""Classify the full B_b=0 or B_c=0 third-form rank-six pencil, for all lambda."""
import json
from itertools import combinations

import sympy as sp

from verify_scalar_quarter_form_III_reflection_free import original_pencil,zero_matrix,ROOT,FORM


def check():
    L,frame,_,_,v,pencil = original_pencil()
    top = frame*pencil*frame.T
    def contraction(index):
        return sp.Matrix([sp.cancel((1+sp.I)*top[4*index+i,4*index+j])
                          for i,j in combinations([q for q in range(4) if q != index],2)])
    pair = contraction(1)
    p = sp.symbols("p:10")
    original = [p[0],2*p[1]-2*p[2]+2*p[3]+p[5]-L*p[6]-2*p[7]-2*p[8]+2*p[9],
                p[1],0,p[2],p[3],p[4],p[5],p[6],p[7],p[8],p[9]]
    assert zero_matrix(pair.subs(dict(zip(v,original))))
    assert pair.jacobian(v)[[0,2],[1,3]].det() != 0
    C = pencil.subs(dict(zip(v,original)),simultaneous=True)
    left,right = [0,2,5,6,10,9],[1,3,4,7,8,11]
    assert zero_matrix(C[left,left])
    block = C[left,right].applyfunc(sp.factor)
    extra = (block[4,:]-block[1,:]/2).applyfunc(sp.factor)
    assert zero_matrix(extra[:,:3])
    assert sp.factor(extra[:,3:].T.jacobian([p[1],p[2],p[3]]).det()) == -L/4
    u,m,n,q,a,d,e = sp.symbols("u m n q a d e")
    vals = [u,a,(m-2*d)/2,-2*a,q,d-L*a,m,
            (-L*a-L*m+3*d+2*n)/2,-a-e,n]
    assignment = dict(zip(p,vals))
    assert zero_matrix(extra.subs(assignment))
    free = [0,4,5,6,7,8,9]
    # This is a change of all seven remaining coordinates, with no new exceptional fiber.
    assert sp.factor(sp.Matrix([vals[i] for i in free]).jacobian([u,m,n,q,a,d,e]).det()) in (L,-L)
    C = C.subs(assignment,simultaneous=True).applyfunc(sp.factor)
    F = C[left,right]
    F[3,:] += F[0,:]/2
    F[5,:] -= F[2,:]/2
    F = F.applyfunc(sp.factor)
    assert zero_matrix(F[3,:] - sp.Matrix([[0,e,0,a/2,-u/2,(a-d+m)/2]]))
    assert zero_matrix(F[5,:] - sp.Matrix([[e,0,0,d/2,-(a-d+m)/2,-n/2]]))
    assert zero_matrix(F[:3,:3].subs({e:0,a:0,u:0,d:0,m:0,n:0}))
    F = F.subs(e,1)
    delta = sp.expand(F[:3,:3].det())
    reduced = sp.Matrix.vstack(*[F[i,:]-F[i,0]*F[5,:]-F[i,1]*F[3,:]
                                 for i in range(3)])[:,2:]
    pivot = reduced[2,:]-reduced[0,:]-reduced[1,:]
    assert pivot[0] == 1
    equations = [sp.expand(reduced[i,j]-reduced[i,0]*pivot[j]) for i in (0,2) for j in (1,2,3)]
    unknowns = (u,n,m,a,d)
    basis = sp.groebner(equations,*unknowns,domain=sp.QQ,order="grevlex")
    inverse = sp.Symbol("inverse")
    localized = sp.groebner([f.as_expr() for f in basis.polys]+[1-inverse*basis.reduce(delta)[1]],
                             inverse,*unknowns,domain=sp.QQ,order="lex")
    conic = (a+d)**2+2*a+1
    for q0 in (n+d,m-d-1,d*u-a*a,d*conic):
        assert localized.reduce(sp.expand(q0))[1] == 0
    closed = {a:0,d:0,m:1,n:0}
    assert any(sp.cancel(f.subs(closed)/u).is_Rational and f.subs(closed) != 0 for f in equations)
    closed[u] = 0

    # The cross block has three pivot rows; the remaining condition is the
    # restriction of the opposite alternating block to its kernel.
    echelon = sp.Matrix.vstack(F[5,:],F[3,:],sp.zeros(1,2).row_join(pivot))
    assert echelon[:,:3] == sp.eye(3)
    kernel = (-echelon[:,3:]).col_join(sp.eye(3))
    opposite = C[right,right].subs(e,1)
    def residual(values):
        z = kernel.subs(values,simultaneous=True).applyfunc(sp.factor)
        block = opposite.subs(values,simultaneous=True)
        return (z.T*block*z).applyfunc(sp.factor)
    assert residual(closed)[0,1] == L/2
    s = sp.Symbol("s")
    av,dv = -(s*s+1)/2,(s+1)**2/2
    generic = {a:av,d:dv,u:av**2/dv,m:dv+1,n:-dv}
    assert sp.factor(delta.subs(generic,simultaneous=True)) == -2*s*(s+1)
    end = residual(generic)
    assert end[0,2] == 0
    f,g = sp.expand(8*end[0,1]),sp.expand(sp.cancel(8*end[1,2]/(s+1)))
    proj = sp.factor(sp.resultant(f,g,q))
    assert sp.cancel(proj/((s+1)*(L*s-L-s-1))) in (8,-8)
    projection_q = sp.factor(sp.resultant(f,g,L))
    assert sp.cancel(projection_q/((s+1)*(q*s-q-s**3-2*s**2-2*s-1))) in (8,-8)

    # The already established non-AS candidate exists on lambda^2!=1.
    data = json.loads((ROOT/"research_inputs"/(FORM+".json")).read_text())
    model = json.loads((ROOT/data["growth_input"]).read_text())
    point = [sp.sympify(z,locals={"q":L}) for z in model["v"]]
    assert zero_matrix(contraction(2).subs(dict(zip(v,point)),simultaneous=True))
    assert sp.factor(sp.sympify(model["P"],locals={"q":L})) == -(L-1)**4*(L+1)/(2*L**2)
    print("PASS form III one vanishing nil pairing: unique non-AS model on each branch, no exceptional parameters")


if __name__ == "__main__":
    check()
