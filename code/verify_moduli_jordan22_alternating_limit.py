"""All D1 tensors and the polynomial contraction of the J31 second row."""
import sympy as sp

from verify_quadruple31_quarter import coordinate_basis


def pair_matrix(expressions, letters):
    words = [a*b for a in letters for b in letters]
    return sp.Matrix([[expr.expand().coeff(w) for expr in expressions] for w in words])


def check():
    a,u,b,c = letters = sp.symbols("a u b c",commutative=False)
    k,s = sp.symbols("k s")
    comm = lambda x,y: x*y-y*x
    sym = lambda x,y: x*y+y*x
    w = b-s*u
    relations = [comm(a,L) for L in (u,b,c)] + [
        comm(u,b)-k*a*w,
        comm(c,b)+a*a-k*s*a*c+k*b*b/2-3*k*w*w/2,
        comm(u,c)-k*sym(b,u)+k*a*c+3*k*s*u*u/2]
    R = pair_matrix(relations,letters)
    r = R.subs(s,0)
    piv = list(r.T.rref()[1])
    assert sp.factor(r[piv,:].det()) in (-1,1)
    basis,_ = coordinate_basis((2,2),1)
    p = sp.zeros(basis.cols,1)
    for i,val in {0:1,12:-k,13:-1,15:k,16:1}.items():
        p[i] = val
    top = (basis*p).reshape(16,16)
    assert (r*(r[piv,:].inv()*top[piv,:])-top).applyfunc(sp.expand).is_zero_matrix
    assert sp.factor(top.extract(piv,piv).det()) in (-1,1)
    x,y,z,T = a,b/s,c/s,w
    j31 = [comm(x,L) for L in (y,z,T)] + [
        comm(y,T)-k*x*T,
        comm(z,T)+x*x/s-k*sym(y,T)/2,
        comm(y,z)-x*x/s**2+k*x*z-k*y*y/2+3*k*T*T/(2*s**2)]
    J = pair_matrix(j31,letters)
    assert sp.factor(R[piv,:].det()) in (-1,1)
    change = R[piv,:].inv()*J[piv,:]
    assert sp.factor(change.det()) != 0
    assert (R*change-J).applyfunc(sp.cancel).is_zero_matrix
    # On (a,u,b,c), D(u)=a, D(b)=sa, D(c)=b.
    D = sp.zeros(4)
    D[0,1],D[0,2],D[2,3] = 1,s,1
    assert D**3 == sp.zeros(4) and D**2 != sp.zeros(4)
    assert (D.subs(s,0))**2 == sp.zeros(4)
    induced = sp.kronecker_product(sp.eye(4),D)+sp.kronecker_product(D,sp.eye(4))
    v = induced*R
    assert (R*(R[piv,:].inv()*v[piv,:])-v).applyfunc(sp.expand).is_zero_matrix


if __name__ == '__main__':
    check()
    print("PASS: D1 is a specialization of Z_31,II over Q(k); the relation charts have constant rank.")
