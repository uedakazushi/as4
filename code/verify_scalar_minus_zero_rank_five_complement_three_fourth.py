"""Three mixed entries at a primitive fourth root, including singular pivots."""
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,check_dimension,d,g,gamma,i,l,m,native_columns,p,t,u,
)
from verify_scalar_minus_zero_rank_five_complement_three_entry import (
    field_data,known_action,orbit,support,v,
)

I = sp.I
u0 = (1+I)/2
A,B,D,Q,M = sp.symbols("A B D Q M")
vec = v.subs(support)
off = sp.Matrix([[0,1],[1,0]])


def normalized(x):
    return sp.cancel(x,extension=I)


def clean(matrix):
    return matrix.applyfunc(normalized)


def data(bp,sign=1):
    return tuple(clean(entry) for entry in
                 field_data({R:I,beta:bp,gamma:0,u:sign*u0,t:sign/u0}))


def general_matrix():
    coefficient = u0*(M**2+beta)-I*M*beta/2
    return sp.Matrix([[0,0,-I*(M-beta/2),-I],
                      [0,0,-I,0],
                      [-I*(M-beta/2),-I,coefficient,M],
                      [-I,0,M,1-I]])


def special_matrix():
    return sp.Matrix([[1-A-I*B-D,-I*(A+D),-I*(B+M+3*I),B],
                      [-I*(A+D),A,B,D],
                      [-I*(B+M+3*I),B,Q,M],
                      [B,D,M,I*(B+I*D-1)]])


def special_charts():
    b0 = -I*(D+1+D**2/A)
    m0 = normalized(1-I+(b0-1)*D/A)
    q0 = normalized(1-I+D*(2+I-I*b0-I*m0)/A)
    return [
        {B:b0,M:m0,Q:q0},
        {A:0,B:1,D:0,M:-2*I},
        {A:0,B:-I,D:0,Q:(I*M**2-(2+2*I)*M+4)/(1+I)},
    ]


def residual(S,bp):
    ep,cp,col = data(bp)
    block = (S-vec*vec.T/u0).row_join(col[:4,:]).col_join(col.T)
    return clean((block-cp)*ep.inv()*block-ep.T)


def check_forced_columns(bp,top_size):
    ep,cp,col = data(bp)
    seq = orbit(ep,cp,col,top_size+1)
    X,Y = known_action(ep,seq,col,u0,top_size)
    pivot = clean(X[:top_size,:])
    expected = -2*I*(beta+4*I) if top_size==2 else 2
    assert normalized(pivot.det()-expected)==0
    bottom = clean(X[top_size:,:]*pivot.inv())
    Y = clean(Y*pivot.inv())
    free = (sp.Matrix([[Q,M],[M,p]]) if top_size==2 else
            sp.Matrix([[A,B,D],[B,Q,M],[D,M,p]]))
    lower_left = clean(Y[top_size:,:]-free*bottom)
    upper = clean(Y[:top_size,:]-lower_left.T*bottom)
    S = upper.row_join(lower_left.T).col_join(lower_left.row_join(free))
    trace = normalized(S[0,3]-S[1,2])
    pv = 1-I if top_size==2 else I*(B+I*D-1)
    assert normalized(trace+I*(p-pv))==0
    S = clean(S.subs(p,pv))
    if top_size==2:
        expected_matrix = general_matrix()
        expected_q = expected_matrix[2,2]
        expected_matrix[2,2] = Q
        assert clean(expected_matrix-S).is_zero_matrix
        T = residual(S,bp).as_mutable()
        assert normalized(T[2,2]-2*(Q-expected_q))==0
        T[2,2] = 0
        assert T.is_zero_matrix
    else:
        assert clean(special_matrix()-S).is_zero_matrix


def prove_special_charts():
    S = special_matrix()
    F = residual(S,-4*I)
    basis = sp.groebner(list(F),A,B,D,Q,M,extension=I)
    # These consequences are triangular away from A=0. On A=0 they give
    # D=0, the two roots of B, and the last free affine coordinate.
    polynomials = [
        A*B+I*A*D+I*A+I*D**2,
        A*M+A*(-1+I)-B*D+D,
        A*Q+A*(-1+I)+I*B*D+I*D*M+D*(-2-I),
        B**2+I*B*D+B*(-1+I)+I*D*M+D*(-1-2*I)-I,
        B*M+2*I*B-D*Q+I*M-2,
        B*Q+I*D*Q-Q+I*M**2-(2+2*I)*M+4,
    ]
    for eq in polynomials:
        assert basis.reduce(eq)[1]==0
    for chart in special_charts():
        assert clean(F.subs(chart,simultaneous=True)).is_zero_matrix


def sign_change():
    ep,cp,col = data(beta)
    em,cm,colm = data(beta,-1)
    J = sp.diag(1,1,1,1,-1)
    assert clean(em-J*ep*J).is_zero_matrix
    assert clean(cm+J*cp*J).is_zero_matrix
    assert clean(colm-J*col).is_zero_matrix


def native(S,bp,params,degree,dimension,sign):
    S = sign*S
    values = {**support,a:S[0,0],b:S[0,1],c:S[0,2],d:S[0,3],
              g:S[1,1],i:S[1,3],l:S[2,2],m:S[2,3],p:S[3,3],
              u:sign*u0,t:sign/u0,beta:bp,gamma:0}
    columns = native_columns(off,bp,0,I,values,params)
    check_dimension(columns,GaussianMultivariateFunctionField(*params),degree,dimension)


if __name__=="__main__":
    check_forced_columns(beta,2)
    check_forced_columns(-4*I,1)
    prove_special_charts()
    sign_change()
    _,line,parabola = special_charts()
    for sign in (1,-1):
        native(general_matrix(),beta,[beta,M],4,37,sign)
        native(special_matrix().subs(line),-4*I,[Q],5,57,sign)
        native(special_matrix().subs(parabola),-4*I,[M],4,37,sign)
    print("PASS: full fourth-root charts, with only the exceptional open surface left")
