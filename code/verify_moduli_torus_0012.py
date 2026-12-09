"""Weight 0012. Skew derivations, regular degenerations and four component ranks."""
import itertools

import sympy as sp

from verify_moduli_cy_external_components import check_tangent
from verify_moduli_torus_0013 import a,b,c,relations

q,s = sp.symbols("q s", nonzero=True)
p,r,d,e,L,H = sp.symbols("p r d e L H")
eye = sp.eye(2)
J = sp.Matrix([[0,1],[0,0]])
quantum = sp.Matrix([[0,-q],[1,0]])
jordan = sp.Matrix([[-1,-1],[1,0]])
ell = sp.Matrix([L,H])


def derivation(Q,alpha,beta,ell):
    return beta*Q*ell + alpha**2*Q.T*ell


def forms():
    alpha = sp.diag(a,b)
    assert derivation(quantum,alpha,sp.diag(d,e),ell).expand() == sp.Matrix([
        H*(a*a-q*d),L*(e-q*b*b)]).expand()
    g,h = a*(eye+p*J),b*(eye+r*J)
    answer = [(a*a-b)*H+(b*r-b-2*a*a*p-a*a)*L,(b-a*a)*L]
    assert derivation(jordan,g,h,ell).expand() == sp.Matrix(answer).expand()
    T = sp.Matrix([[a,p],[0,c]])
    S = sp.Matrix([[a*a,r],[0,d]])
    assert (T*S-S*T)[0,1].expand() == ((a-c)*r-(a*a-d)*p).expand()
    assert derivation(quantum.subs(q,1),T,S,sp.Matrix([0,1])).is_zero_matrix
    for i,j in [(-1,1),(1,-1),(-1,-1)]:
        Q = sp.diag(1,-1)
        T,S = a*sp.diag(1,i),b*sp.diag(1,j)
        assert derivation(Q,T,S,ell).expand() == sp.Matrix([
            (b+a*a)*L,-(j*b+a*a)*H]).expand()


def degenerations():
    # Multiplication z x - Q x z = x^2, and the two triangular maps.
    G = eye+J/s
    qnew=1+s
    Q=(G*quantum.subs(q,qnew)*G.T).applyfunc(sp.cancel)
    assert Q.subs(s,0)==jordan
    def shifted(x,y):
        return (G*sp.diag(x,y)*G.inv()).applyfunc(sp.cancel)
    xs = a*a/qnew
    T,S = shifted(a,a*(1+s*p)),shifted(xs,xs*(1+s*r))
    assert T.subs(s,0) == a*(eye+p*J)
    assert S.subs(s,0) == a*a*(eye+r*J)
    assert derivation(Q,T,S,sp.Matrix([0,1])).applyfunc(sp.cancel).is_zero_matrix
    S = shifted(xs,qnew*a*a)
    assert S.subs(s,0) == a*a*(eye+2*J)
    assert derivation(Q,a*eye,S,ell).applyfunc(sp.cancel).is_zero_matrix
    T,S = sp.Matrix([[a,p],[0,a-s*p]]),sp.Matrix([[a*a,r],[0,a*a-s*r]])
    assert (T*S-S*T).applyfunc(sp.cancel).is_zero_matrix
    assert derivation(quantum.subs(q,1),T,S,sp.Matrix([0,1])).is_zero_matrix


def tangent():
    source = relations(1,1)
    source[:,0] = sp.zeros(16,1)
    source[4,0],source[1,0] = 1,-q
    source[3,3],source[7,4] = -a*a/q,-q*a*a
    source[10,3],source[10,4] = -1,-1
    check_tangent("two tails",source.subs(c,a),{a:2,q:3},(44,44,14,2,16),field=sp.QQ)
    for i,j in [(-1,1),(1,-1),(-1,-1)]:
        source = relations(i,j).subs({b:-a*a,c:a})
        source[10,3] = -1
        check_tangent(f"extra sign {i},{j}",source,{a:2},(44,45,14,1,15),field=sp.QQ)


if __name__ == "__main__":
    bad = [w for w in itertools.product(range(3),repeat=3)
           if w.count(2)==1 and all(edge not in ((0,1),(1,2),(2,0))
                                      for edge in zip(w,w[1:]))]
    assert len(bad)==5
    forms()
    degenerations()
    tangent()
    print("PASS skew derivations, Jordan specializations, three-letter count.")
