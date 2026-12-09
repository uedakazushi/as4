"""One shear in two distinct two-dimensional eigenspaces: two uniform limits."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent


I = sp.eye(2)
J = sp.Matrix([[0,1],[-1,0]])
D = sp.diag(1,-1)
P = sp.Matrix([[0,1],[1,0]])


def balanced_limit():
    s,c,d,h = sp.symbols('s c d h')
    Z = sp.diag(1,0)
    H = Z + s*P/2
    Q = J + c*H
    X = d*H
    for M in (J*Q.T,J*Q):
        assert (M.T*X*M-M.det()*X).applyfunc(sp.expand).is_zero_matrix
    r = 1-h*s/2
    marking = sp.Matrix([[r, (1/r-r)/s],[0,1/r]])
    assert marking.applyfunc(sp.cancel).subs(s,0) == sp.Matrix([[1,h],[0,1]])
    for tensor in (H,Q,X):
        assert (marking*tensor*marking.T-tensor).applyfunc(sp.cancel).is_zero_matrix


def relations(W,L,beta,h):
    """Two even columns and four columns of (OC2), followed by the inverse right marking."""
    M = W.T
    F = sp.BlockMatrix([
        [beta*J,-L,M,I],[L.T,-beta*J,I,M.T],
        [-M.T,-I,sp.zeros(2),sp.zeros(2)],[-I,-M,sp.zeros(2),sp.zeros(2)]]).as_explicit()
    eye = sp.eye(16)
    def middle(Q):
        return sum((Q[i,j]*eye[:,4*(2+i)+2+j] for i in range(2) for j in range(2)),
                   sp.zeros(16,1))
    even = [eye[:,1]-eye[:,4]+middle(L),eye[:,0]+middle(I)]
    odd = eye[:,[2,3,8,12,6,7,9,13]]*F[:,[0,1,4,5]]
    inverse = sp.eye(4)
    inverse[0,1] = -h
    return sp.kronecker_product(sp.eye(4),inverse)*sp.Matrix.hstack(*even,odd)


def weyl_limit(W,L,beta,h):
    R = -W
    correction = L*W-W*beta*J*W+h*W
    F1 = -(L-W*L*W)/4
    assert W*W == I and W == W.T and W*correction == correction*W
    # T=R-s*correction/2; S=T^{-1}. First jets suffice after Y=x+s*y.
    dT = -correction/2
    dS = -R*dT*R
    dG = dS*(-I)*R.T + R*F1*R.T + R*(-I)*dS.T
    assert sp.simplify(F1-dG) == -L-h*I
    assert dS-dT == correction
    x,y,z,w = sp.eye(4).columnspace()
    p = sp.kronecker_product
    V = sp.Matrix.hstack(z,w)
    def middle(Q):
        return sum((Q[i,j]*p(V[:,i],V[:,j]) for i in range(2) for j in range(2)),
                   sp.zeros(16,1))
    wanted = [p(x,x)+middle(I), p(x,y)-p(y,x)+middle(L+h*I)]
    for v in I.columnspace():
        wanted.extend([p(x,V*v)-p(V*R*v,x),p(y,V*v)-p(V*R*v,y)-p(V*correction*v,x)])
    actual = relations(W,L,beta,h)
    assert actual.row_join(sp.Matrix.hstack(*wanted)).to_DM().rank() == 6


def main():
    balanced_limit()
    a,b,c,h = sp.symbols('a b c h')
    for W,L,beta in ((I,a*D+b*P,c),(-I,a*D+b*P,c),(D,a*D+b*P,b)):
        weyl_limit(W,L,beta,h)
        if W != D:
            L,beta = a*D,b
        r = relations(W,L,beta,1)
        check_tangent(f'symmetry W={tuple(W.diagonal())}',r,{a:2,b:3},
                      (44,43,14,2,16),field=sp.QQ)
    print('PASS rational shear and all six Weyl limits, three rational Grassmannian tangents')


if __name__ == '__main__':
    main()
