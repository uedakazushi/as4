"""Both solutions at positive mixed ratio and zero cross-pairing have exponential growth."""
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_flags import C,E,h,s0,v
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,native_tensor,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_complement_three_entry import orbit
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows

L,z = sp.symbols("L z")
off = sp.Matrix([[0,1],[1,0]])
uv = 2*L*(R-1)/(R*(L**2-1))
bp = (L**2-1)/2
support = {f:1,k:1,o:1,r:1,t:0,u:uv,beta:bp,gamma:R**2*bp}
mid = R*(2*L**2*R**2-2*L**2*R+L**2-1)/(2*L*(R-1))
rad = R**4*(L**2-1)/(R-1)**2


def coefficients():
    shared = (R+1)*(L**2-1)/(2*L*R)
    return {**support,a:shared+g/R**2,b:(L**2-1)/(2*L)+g/R,
            c:-(R+1)*(L**2+1)/(2*L*R)+i/R**2,
            d:-L*R+(L**2-1)/(2*L)+i/R,
            l:shared+p/R**2,m:(L**2-1)/(2*L)+p/R}


def candidates():
    def ev(M):
        return M.subs(support,simultaneous=True).applyfunc(sp.factor)
    col = ev(h.col_join(sp.Matrix([s0])))
    ee,cc,vv = ev(E),ev(C),ev(v)
    seq = orbit(ee,cc,col,3)
    X = sp.Matrix.hstack(*[pt[:4,:] for pt in seq[1:3]])
    Y = sp.Matrix.hstack(*[(ee*seq[j+1])[:4,:]+vv*(vv.T*seq[j][:4,:])[0]/uv-col[:4,:]*seq[j][4]
                           for j in (1,2)])
    assert sp.factor(X[[0,2],:].det()+L*R**2*(L**2-1)**2/2)==0
    assert (X[0,:]/R+X[1,:]).applyfunc(sp.cancel).is_zero_matrix
    assert (X[2,:]/R+X[3,:]).applyfunc(sp.cancel).is_zero_matrix
    S = sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]]).subs(coefficients(),simultaneous=True)
    assert (S*X-Y).applyfunc(sp.cancel).is_zero_matrix
    A = (S-vv*vv.T/uv).row_join(col[:4,:]).col_join(col.T)
    residual = ((A-cc)*ee.inv()*A-ee.T).applyfunc(sp.factor)
    assert sp.cancel(residual[0,0]-2*L*(g-1/uv)/R**2)==0
    assert sp.cancel(residual[2,2]+2*L*(p-1/uv)/R**2)==0
    residual = residual.subs({g:1/uv,p:1/uv}).applyfunc(sp.factor)
    eq = (i-mid)**2-rad
    assert sp.cancel(residual[0,2]-(R-1)*eq/R**4)==0
    assert all(sp.cancel(sp.rem(expr,eq,i))==0 for expr in residual)


def growth():
    W = native_tensor(off,bp,R**2*bp,R,{**coefficients(),g:g,i:i,p:p})
    W = W.subs({g:1/uv,p:1/uv},simultaneous=True)
    root = sp.Symbol("root")
    W = W.subs(i,mid+R**2*root/(R-1))
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    C0 = sp.Matrix.hstack(*[(W[:,4*a+b]+W[:,4*b+a])/2 for a,b in pairs])
    K = GaussianMultivariateFunctionField(R,z)
    def value(expr):
        expr = sp.factor(expr).subs({L:(z+1/z)/2,root:(z-1/z)/2},simultaneous=True)
        return K.from_sympy(sp.factor(expr))
    table = [[value(e) for e in row] for row in C0.tolist()]
    ratio,one,zero = K.from_sympy(R),K.one,K.zero
    pt,other = [zero,zero,-ratio,one],[zero,zero,ratio,one]
    def tr(matrix):
        return list(map(list,zip(*matrix)))
    outgoing = nullspace(tr(product_rows(table,pt)),K)
    incoming = nullspace(tr(product_rows(table,pt,False)),K)
    assert len(outgoing)==len(incoming)==2
    products = [[dot(last,col) for col in zip(*product_rows(table,first))]
                for first in outgoing for last in incoming]
    theta, = nullspace(tr(products),K)
    assert theta[0]*theta[3]-theta[1]*theta[2]
    for x,y in [(pt,other),(other,pt)]:
        assert all(not dot(y,col) for col in zip(*product_rows(table,x)))


if __name__=="__main__":
    candidates()
    growth()
    print("PASS: all equal-mixed zero-cross candidates have exponential growth")
