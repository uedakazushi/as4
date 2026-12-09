"""Scalar quartics fixed by x->x+sa and y->y+tb: leading blocks and rank-six tails."""
from itertools import product
import sympy as sp
from verify_moduli_short_unipotent_spaces import unit, stacked_actions, cyclic_basis

pairs = list(product(range(4), repeat=2))
generators = [unit(2,0), unit(3,1)]


def coefficient_blocks(q):
    basis = cyclic_basis(q)
    blocks = {}
    for tensor in basis:
        w = next(iter(tensor))
        key = (w.count(0)+w.count(2), w.count(0), w.count(1))
        blocks.setdefault(key, []).append(tensor)
    leading, tail = [], []
    for (n,x,y), block in sorted(blocks.items()):
        kernel = stacked_actions(block,generators).to_DM().nullspace().to_Matrix()
        for row in range(kernel.rows):
            t = {w:c*v for source,v in zip(block,kernel.row(row)) if v for w,c in source.items()}
            first = t[min(t)]
            m = sp.Matrix([[sp.cancel(t.get(i+j,0)/first) for j in pairs] for i in pairs])
            assert x+y<=2
            (leading if x+y==2 else tail).append(m)
    return leading, tail


def cubic_span(equations, desired):
    """Certify membership even in the constant-linear span of displayed Schur entries."""
    polys = [sp.Poly(g,*c,extension=sp.I) for g in list(equations)+desired]
    mon = sorted({m for p in polys for m in p.monoms()})
    A = sp.Matrix([[p.coeff_monomial(m) for m in mon] for p in polys]).to_DM().to_field()
    assert A.rank()==A.extract(range(len(equations)),range(len(mon))).rank()


def run(q,eta,leading,tail):
    m = leading[1] + eta*leading[2]
    J = list(m.rref()[1])
    I = list(m[:,J].T.rref()[1])
    assert len(I)==len(J)==6
    kappa = eta if q==1 else -eta
    heads = [(0,1,kappa),(0,2,1),(0,3,kappa),(1,2,1/sp.sympify(kappa)),(1,3,1),(2,3,kappa)]
    standard = sp.zeros(16,6)
    for col,(l,r,factor) in enumerate(heads):
        standard[pairs.index((l,r)),col] = 1
        standard[pairs.index((r,l)),col] = -factor
    assert (m[:,J]*m[I,J].inv()-standard).is_zero_matrix
    M = m+sum((g*t for t,g in zip(tail,c)),sp.zeros(16))
    assert sp.expand(M[I,J].det()-m[I,J].det())==0
    R = (M[:,J]*M[I,J].inv()).applyfunc(sp.expand)
    schur = sorted({sp.expand(z) for z in M-R*M[I,:]}-{0},key=str)
    if q==1:
        sub = {c[2]:(eta-1)*c[3], c[9]:(eta-1)*c[10]}
    elif eta==1:
        sub = {c[2]:0, c[9]:0}
    else:
        sub = {c[2]:-2*c[3], c[9]:-2*c[10]}
    cubic_span(schur, [v-z for v,z in sub.items()])
    R = R.subs(sub).applyfunc(sp.expand)
    if eta==-1 and q==-1:
        L,u,v,w,t,N = (c[j] for j in (0,3,6,7,10,11))
        a,b=sp.symbols('a b')
        W=[sp.expand(sum(R[pairs.index(p),j]*s for p,s in
                         [((2,2),a*a),((2,3),a*b),((3,2),a*b),((3,3),b*b)])) for j in range(6)]
        P,Q,U,S=-W[1],-W[2],-W[3],-W[4]
        assert [P,Q,U,S]==[-L*b*b+3*u*a*b-v*a*a, v*a*b-u*b*b, -t*a*a+w*a*b, -N*a*a+3*t*a*b-w*b*b]
        C,D=t*a-w*b, v*a-u*b
        assert [R[pairs.index(pair),0] for pair in ((2,0),(3,0),(2,1),(3,1))] == [-t,w,-v,u]
        jac = lambda F,G: sp.Poly(P*G.diff(a)+Q*G.diff(b)-U*F.diff(a)-S*F.diff(b)-C*F-D*G,a,b)
        cubic_span(jac(P,U).coeffs()+jac(Q,S).coeffs(),
                   [L*w,N*v,3*L*t+2*u*w,3*N*u+2*t*v,L*N+8*t*u])
        return
    # Off-diagonal shifts kill the ba coefficients of [x,a] and [y,b].
    slopes=[sp.expand(R[pairs.index((3,2)),col]) for col in (1,4)]
    assert all(sp.cancel(a/b) in (1,-1,sp.I,-sp.I) for a,b in zip(slopes,(c[3],c[10])))
    shear={c[3]:0,c[10]:0}
    S=[p.subs(sub).subs(shear) for p in schur]
    removed={c[1]:0,c[4]:c[6]*c[7],c[8]:0}
    if q==1:
        removed.update({c[0]:0,c[11]:0})
    cubic_span(S,[v-z for v,z in removed.items()])
    R=R.subs(shear).subs(removed).applyfunc(sp.expand)
    if q==-1:
        cubic_span(S,[c[0]*c[7],c[11]*c[6],c[0]*c[11]])
        L,v,w,N = (c[j] for j in (0,6,7,11))
        corrections = [
            {(2,1):-v,(3,0):-w,(3,2):-c[5]}, {(2,2):v,(3,3):L},
            {(3,2):v}, {(3,2):-w}, {(2,2):N,(3,3):w}, {}
        ]
        expected = standard.copy()
        for col,terms in enumerate(corrections):
            for pair,coef in terms.items():
                expected[pairs.index(pair),col] += coef
        assert (R-expected).applyfunc(sp.expand).is_zero_matrix
        for a,b in [(0,11),(11,0)]:
            cut={c[b]:0,c[7 if a==0 else 6]:0}
            rel=R.subs(cut)
            # The commutators among three generators vanish after the sign twist.
            triple=(1,2,3) if a==0 else (0,2,3)
            signs=(1,-1,1,-1)
            for l,r in product(triple,repeat=2):
                z=sp.zeros(16,1)
                z[pairs.index((l,r))]+=signs[r]
                z[pairs.index((r,l))]-=signs[l]
                assert (z-rel*z[I,:]).applyfunc(sp.expand).is_zero_matrix
        R=R.subs({c[0]:0,c[11]:0})
    for col in range(6):
        weights={sum(i in (0,2) for i in w) for i0,w in enumerate(pairs) if sp.expand(R[i0,col])!=0}
        assert len(weights)==1


if __name__=='__main__':
    c=sp.symbols('c:12')
    lower=[pairs.index(z) for z in product((2,3),repeat=2)]
    upper=[pairs.index(z) for z in product((0,1),repeat=2)]
    middle=[i for i in range(16) if i not in upper+lower]
    A,B,C,D=sp.symbols('A B C D')
    for q in (1,-1,sp.I,-sp.I):
        leading,tail=coefficient_blocks(q)
        if q**2==-1:
            assert len(leading)==1 and leading[0][upper,lower].rank()==2 and leading[0][middle,middle].rank()==6
            continue
        assert len(leading)==4 and len(tail)==12
        m=sum((k*L for k,L in zip((A,B,C,D),leading)),sp.zeros(16))
        assert m[upper,lower]==sp.Matrix([[D,0,0,0],[0,C,B,0],[0,B,-q*C,0],[0,0,0,A]])
        m4=[0,3,4,7]; m2=[1,6]; n2=[2,5]
        mid=m[middle,middle]
        assert sp.expand(mid[m2,n2].det()-(B**2+q*C**2))==0
        assert sp.expand(mid[n2,m2].det()-(B**2+q*C**2))==0
        assert all(mid[i,j]==0 for i in m4 for j in m2+n2)
        h4=mid[m4,m4]
        assert h4[0,1] in (B,-B)
        assert sp.factor(h4.subs({B:0,C:0}).det()/(A*D)**2) in (1,9)
        for eta in ((sp.I,-sp.I) if q==1 else (1,-1)):
            run(q,eta,leading,tail)
    print('PASS all scalar characters, pivot minors, Schur linear constraints, Jacobi and homogeneous branches.')
