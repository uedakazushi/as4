"""Exclude simultaneous vanishing of the two nil contractions of third-form pencils."""
from itertools import combinations

import sympy as sp

from verify_scalar_quarter_form_III_reflection_free import original_pencil,zero_matrix


def check():
    lam,frame,_,_,v,pencil = original_pencil()
    top = frame*pencil*frame.T
    pairings = []
    for nil in (1,2):
        for i,j in combinations([q for q in range(4) if q != nil],2):
            pairings.append(sp.cancel((1+sp.I)*top[4*nil+i,4*nil+j]))
    assert sp.cancel(pairings[0]-pairings[1]) == 0
    assert sp.cancel(pairings[4]-lam*pairings[5]) == 0
    # The symmetric parts of nil*V,V*nil span fixed three-coordinate subspaces.
    eye = sp.eye(12)
    for nil,indices in ((1,(0,2,5)),(2,(3,4,5))):
        sym = sp.Matrix.hstack(*[(frame[4*nil+i,:]+frame[4*i+nil,:]).T for i in range(4)])
        assert set(i for i in range(12) if sym[i,:] != sp.zeros(1,4)) == set(indices)
        minors = [sp.factor(sym[list(indices),list(t)].det()) for t in combinations(range(4),3)]
        assert any(p.is_Rational and p != 0 for p in minors)
    bc = sp.Matrix.hstack(frame[6,:].T,frame[9,:].T)
    assert bc.columnspace() and zero_matrix(bc-eye[:,[5,9]]*bc[[5,9],:])
    assert sp.simplify(bc[[5,9],:].det()).is_zero is False

    y = sp.symbols("y:8")
    coords = [y[0],2*(y[1]-y[2]+y[3]-y[7]),y[1],0,y[2],y[3],
              y[4],lam*y[5]+2*y[6],y[5],y[6],y[7],0]
    matrix = sp.Matrix(pairings).jacobian(v)
    assert zero_matrix(matrix*sp.Matrix(coords))
    assert sp.factor(matrix[[0,2,3,5],[1,3,7,11]].det()).is_Rational
    assert matrix[[0,2,3,5],[1,3,7,11]].det() != 0
    C = pencil.subs(dict(zip(v,coords)),simultaneous=True).applyfunc(sp.factor)
    assert C[:6,5] == sp.Matrix([0,y[5],0,0,0,0])
    h = sp.Symbol("h")
    equations = C[:,9]-h*C[:,5]
    assert zero_matrix(equations-sp.Matrix([0,-y[1]+2*y[2]-y[3]-(2*h+1)*y[5]/2+y[7],
                                            0,0,0,0,0,0,-h*(y[1]+y[3])+(2*h+1)*y[5]/4,0,0,0]))
    p = sp.symbols("p:6")
    values = [p[0],-p[1]+sp.Rational(1,2)+1/(4*h),
              h/2+sp.Rational(1,2)+1/(8*h)-p[5]/2,p[1],p[2],1,p[4],p[5]]
    C = C.subs(dict(zip(y,values)),simultaneous=True).applyfunc(sp.factor)
    assert C[1,5] == 1 and zero_matrix(C[:,9]-h*C[:,5])
    ids = [0,2,6,10,3,4,11,7,8]
    W = sp.Matrix([[sp.factor(C[i,j]-C[1,i]*C[5,j]+C[1,j]*C[5,i]) for j in ids] for i in ids])
    assert W[:4,:4] == W[4:8,4:8] == sp.zeros(4)
    cross = W[:4,4:8]
    delta = cross[:2,:2].det()
    required = [4*h*p[1]-2*h-1,8*h*p[4]+2*lam*h-lam,4*h*p[5]-4*h*h-1]
    for (i,j),q in zip(((2,3),(3,2),(3,3)),required):
        minor = cross[[0,1,i],[0,1,j]].det()
        assert sp.cancel(8*h*minor+delta*q) == 0
    fixed = {p[1]:(2*h+1)/(4*h),p[4]:-lam*(2*h-1)/(8*h),p[5]:(4*h*h+1)/(4*h)}
    W = W.subs(fixed,simultaneous=True).applyfunc(sp.factor)
    assert zero_matrix(W[3,:8]-W[1,:8]/2)
    assert zero_matrix(W[7,:8]-W[5,:8]/2)
    assert sp.cancel(W[3,8]-W[1,8]/2-(2*h+1)/(8*h)) == 0
    assert sp.cancel(W[7,8]-W[5,8]/2-lam*(2*h-1)/(8*h)) == 0
    print("PASS form III: the two intrinsic nil contractions cannot both vanish at any nonzero parameter")


if __name__ == "__main__":
    check()
