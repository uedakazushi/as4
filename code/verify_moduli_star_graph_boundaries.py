"""Two successive column degenerations of the star graph over Q."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_scalar_minus_one_odd_star_graph_binary_invertible import forms
from verify_scalar_minus_one_odd_star_graph_binary_null_first import relations as null_first
from verify_scalar_minus_one_odd_star_graph_binary_null_pairing import anisotropic
from verify_scalar_minus_one_odd_star_graph_binary_zero_vertical import nondegenerate
from verify_scalar_minus_one_odd_star_graph_diagonal_nonzero import matrix
from verify_scalar_minus_one_odd_star_graph_square_singular_core import relations as square_singular
from verify_scalar_minus_one_odd_star_graph_square_smooth import transverse
from verify_scalar_minus_one_odd_star_horizontal_complete import m,n,o,native,x,y,z


def coordinates(A,B,M,N,O):
    H = M*O-N**2
    P = A*M+B*N
    U = A*N+B*O
    g = (B*H/U-N)/(N*P)
    k = N**2/(B*H**2)
    alpha = -(M-N)/(N*P)
    j = (alpha-N*k)/M
    return [sp.cancel(u) for u in (g,j,k)]


def column_limit():
    A,B,M,N,O,s = sp.symbols('A B M N O s')
    # In the rank-two chart the second member and the second column both scale.
    q = sp.Matrix([[A,s*B],[s*B,0]])
    r = sp.diag(B,1)
    J = sp.Matrix([[M,N],[N,O]])
    U = M*q.det()+N*A+O*B
    L = M*q+N*r
    t = B*J.det()/U
    g = (t-L[1,1])/L.det()
    alpha,beta = sp.Matrix([-L[1,1],s*L[0,1]])/(B*J.det())-g*sp.Matrix([M,N])/t
    j,k = J.inv()*sp.Matrix([alpha,beta])
    expected = coordinates(A,B,M,N,O)
    assert all(sp.cancel(v.subs(s,0)-w)==0 for v,w in zip((g,j,k),expected))
    d = sp.symbols('d')
    result = coordinates(A,B,s+d*s**3,s,O)
    expected = [-1/(B*O),-1/(B*O**2)-d/(A+B),1/(B*O**2)]
    assert all(sp.cancel(v.subs(s,0)-w)==0 for v,w in zip(result,expected))


def regular_point(A,B,M,N,O,g,j,k,change,rows):
    Q = z*z.T+A*x*x.T
    S = B*x*x.T+y*y.T
    V = x.row_join(sp.zeros(3,1))
    horiz = g*z*z.T+(M*j+N*k)*Q+(N*j+O*k)*S
    _,top = native(Q,S,V,horiz,k,j)
    top = top.subs({m:M,n:N,o:O})
    # New columns (X,Y,Z)=(y,z,x) in the source classification.
    perm = sp.eye(4)[:,[1,2,0,3]]
    basis = change*perm
    top = sp.kronecker_product(basis,basis)*top
    relations = matrix(rows)
    assert not relations.has(sp.Float) and not top.has(sp.Float)
    assert top.rank()==relations.row_join(top).rank()==6
    assert theta_ranks(DomainMatrix.from_Matrix(relations).convert_to(sp.QQ))==(44,41)


def witnesses():
    R = sp.Rational
    entries = [
        (1,8,5,-1,R(1,4),1,0,2,sp.diag(1,1,-1,1),forms(False,sp.S.One,0,2)),
        (1,2,R(-7,2),1,0,2,1,R(1,2),sp.eye(4),anisotropic(sp.Integer(2),1)),
        (1,1,R(2,3),R(4,3),R(-16,3),0,R(1,4),R(1,16),sp.diag(1,1,R(1,2),2),
         nondegenerate(False,2,1)),
        (0,1,2,1,1,0,-1,1,sp.eye(4),transverse(sp.Integer(1),0)),
        (0,1,0,0,1,-1,2,1,sp.eye(4),square_singular(2)),
        (1,-2,0,0,R(1,2),1,0,-2,sp.eye(4),null_first(0,2))]
    for A,B,M,N,O,g,j,k,change,rows in entries:
        if M:
            assert coordinates(*map(sp.sympify,(A,B,M,N,O)))==[g,j,k]
        else:
            d = -(A+B)*(j+1/(B*sp.sympify(O)**2))
            assert g==-1/(B*sp.sympify(O)) and j==-1/(B*sp.sympify(O)**2)-d/(A+B)
        regular_point(A,B,M,N,O,g,j,k,change,rows)


def ranks_of_columns(top, pair):
    pivots = list(top.rref()[1])
    assert len(pivots)==6
    assert theta_ranks(DomainMatrix.from_Matrix(top[:,pivots]).convert_to(sp.QQ))==pair


def uncoupled():
    v = sp.symbols('v')
    Q = x*x.T+y*y.T
    P = x*x.T+Q-v**2*y*y.T
    c = -2*(1+v**2)
    S = z*z.T+c*P
    k = -2*P[:2,:2].det()
    O = (1+v**2)/(c**2*P[:2,:2].det())
    assert (S.subs(v,0),k.subs(v,0),O.subs(v,0))==(z*z.T-4*x*x.T-2*y*y.T,-4,sp.Rational(1,8))
    horiz = x*x.T+Q+O*k*S
    _,top = native(Q,S,(v*y).row_join(sp.zeros(3,1)),horiz,k,1)
    top = top.subs({m:1,n:0,o:O}).subs(v,0)
    ranks_of_columns(top,(44,41))
    X,Y,Z,T = sp.eye(4).columnspace()
    w = sp.sqrt(-2)
    G = sp.Matrix.hstack(Z,X+Y,w*(X-Y),T)
    top = sp.kronecker_product(G,G)*top
    N,O,g = -1/(2*w),-3/(2*w),w
    assert N**2-O**2==1 and g*(g-O)!=0
    rows = [{'xy':1,'yx':1},{'xx':1,'yy':1,'zz':1,'tt':1},{'tz':1,'zt':-1},
            {'xy':1,'yx':-1,'tz':-g,'zt':-g},{'yz':1,'zy':-1,'tx':-O,'xt':-O,'ty':-N,'yt':-N},
            {'zx':1,'xz':-1,'tx':-N,'xt':-N,'ty':-O,'yt':-O}]
    assert top.row_join(matrix(rows)).rank()==6


def horizontal_and_ore():
    for A in (0,2):
        Q = sp.diag(A,1,1)
        S = x*y.T+y*x.T
        _,top = native(Q,S,x.row_join(y),-z*z.T/(A-1))
        ranks_of_columns(top.subs({m:1,n:0,o:1}),(44,41))
    Q = sp.Matrix([[2,3,0],[3,5,0],[0,0,0]])
    S = sp.Matrix([[7,11,0],[11,13,0],[0,0,0]])
    _,top = native(Q,S,x.row_join(y),sp.zeros(3),1)
    ranks_of_columns(top.subs({m:0,n:0,o:0}),(44,42))


if __name__=='__main__':
    column_limit()
    witnesses()
    uncoupled()
    horizontal_and_ore()
    print('PASS six rank-one graph rows, uncoupled, horizontal and Ore limits with ten tangent ranks')
