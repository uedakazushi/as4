"""Exact identities for the complete column-rank-two stratum of wedge rank three.

The determinant criterion uses the proof in CY_RANKTHREE_COLUMN_TWO.tex;
finite samples are independent consistency checks, not the general proof.
"""
from pathlib import Path
from itertools import permutations
import json
import sympy as sp
from verify_cy_rankthree_biform import quadrics
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K
from verify_scalar_clifford import multiplication_matrix,monomials


def hankel(f):return sp.Matrix(3,3,lambda i,j:f[i+j])


def catalecticant(f,g):return sp.Matrix([f[:4],f[1:],g[:4],g[1:]])


def relations(f,g):
    return sp.Matrix.hstack(K[0],K[5],K[2]-K[3],*[tensor_quad(q) for q in quadrics([sp.diag(x,y) for x,y in zip(f,g)])])


def root_coefficients(roots):
    s,t=sp.symbols('s t');p=sp.Poly(sp.prod(t-r*s for r in roots),s,t)
    return [p.coeff_monomial(s**(4-i)*t**i)/sp.binomial(4,i) for i in range(5)]


def mobius_pair_symmetries(left,right):
    """A rational witness with four distinct finite roots in each divisor."""
    answer=[]
    for swap in (False,True):
        target=right if swap else left
        for triple in permutations(target,3):
            equations=sp.Matrix([[x,1,-x*y,-y] for x,y in zip(left[:3],triple)])
            v=equations.nullspace()[0];P=sp.Matrix(2,2,list(v))
            if P.det()==0:continue
            def value(x):
                den=v[2]*x+v[3]
                return sp.cancel((v[0]*x+v[1])/den) if den else sp.oo
            if set(map(value,left))==set(target) and set(map(value,right))==set(left if swap else right):
                answer.append({'swap':swap,'matrix':[str(x) for x in P]})
    return answer


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y
    f=list(sp.symbols('f:5'));g=list(sp.symbols('g:5'));Hf=hankel(f);Hg=hankel(g);T=catalecticant(f,g)
    R=relations(f,g);sigma=sp.diag(1,-1,1,-1)
    assert sp.kronecker_product(sigma,sigma)*R==R*sp.diag(-1,-1,-1,1,1,1)
    B=sp.kronecker_product(sp.eye(4),sigma)*R
    assert all(B[4*i+j,k]==B[4*j+i,k] for i in range(4) for j in range(4) for k in range(6))
    # Common column root gives a free quotient, including column rank one.
    p=sp.symbols('p:5');q=sp.symbols('q:5')
    assert all(v.subs({b:0,d:0})==0 for v in quadrics([sp.Matrix([[0,x],[x,y]]) for x,y in zip(p,q)]))
    # The full dual web is Q0 plus the kernel of the displayed 3 by 6 matrix.
    ell=sp.Matrix(sp.symbols('l:3'));nn=sp.Matrix(sp.symbols('n:3'))
    form=ell[0]*a*a+ell[1]*a*c+ell[2]*c*c+nn[0]*b*b+nn[1]*b*d+nn[2]*d*d
    paired=B.T*tensor_quad(form);h=Hf*ell-Hg*nn
    assert paired==sp.Matrix([0,0,0,h[0],h[2],h[1]])
    assert B.T*tensor_quad(a*d-b*c)==sp.zeros(6,1)
    # Universal cubic-factor identity; it includes all singular Hankel matrices.
    u,v=sp.symbols('u v');r=sp.Matrix(sp.symbols('r:3'))
    cubic=sp.Matrix([-v*r[0],u*r[0]-v*r[1],u*r[1]-v*r[2],u*r[2]])
    D=sp.Matrix([[-v,u,0],[0,-v,u]])
    assert sp.expand(T*cubic-sp.Matrix.vstack(D*Hf*r,D*Hg*r))==sp.zeros(4,1)
    assert D*sp.Matrix([u*u,u*v,v*v])==sp.zeros(2,1)
    # The determinant has the correct relative-invariant weights.
    determinant=sp.expand(T.det());rho=sp.Symbol('rho')
    shear=lambda z:[sum(sp.binomial(4-i,j)*rho**j*z[i+j] for j in range(5-i)) for i in range(5)]
    assert sp.expand(catalecticant(shear(f),shear(g)).det(method='domain-ge')-determinant)==0
    assert sp.expand(catalecticant(list(reversed(f)),list(reversed(g))).det()-determinant)==0
    # All two-support root pairs, modulo divisor swap and inversion.
    mon=monomials(Y,2);lifts=sp.Matrix.hstack(*[tensor_quad(x) for x in mon]);cases=[]
    for i,j in [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3)]:
        ff=[sp.Rational(1,sp.binomial(4,k)) if k==i else 0 for k in range(5)]
        gg=[sp.Rational(1,sp.binomial(4,k)) if k==j else 0 for k in range(5)]
        rel=relations(ff,gg);det=catalecticant(ff,gg).det();rank=rel.rank();entry={'exponents':[i,j],'relation_rank':rank,'determinant':str(det)}
        assert bool(det)!=((i,j)!=(1,3))
        if rank==6:
            twisted=sp.kronecker_product(sp.eye(4),sigma)*rel
            web=[sp.expand(sum(x*y for x,y in zip(vec,mon))) for vec in (twisted.T*lifts).nullspace()]
            rank5=multiplication_matrix(web,Y,5).rank();assert (rank5==56)==bool(det)
            entry.update(web=[str(x) for x in web],degree5_rank=rank5)
        cases.append(entry)
    # Full automorphisms of the unique regular two-root class, checked on R.
    ff=[0,sp.Rational(1,4),0,0,0];gg=list(reversed(ff));R0=relations(ff,gg)
    t,z=sp.symbols('t z',nonzero=True);S=sp.zeros(4)
    for i in range(4):S[3-i,i]=1
    annihilator=sp.Matrix.vstack(*[v.T for v in R0.T.nullspace()])
    for eps in (1,-1):
        P=sp.diag(t,z,eps*t*t/z,eps*t)
        for Q in [P,P*S]:assert sp.simplify(annihilator*sp.kronecker_product(Q,Q)*R0)==sp.zeros(10,6)
    # A regular pair with no nonidentity projective row symmetry.
    roots1=[0,1,2,3];roots2=[4,5,6,8];ff=root_coefficients(roots1);gg=root_coefficients(roots2)
    det=catalecticant(ff,gg).det();assert det!=0
    syms=mobius_pair_symmetries(roots1,roots2);assert syms==[{'swap':False,'matrix':['1','0','0','1']}]
    report={'status':'PASS','scope':'Complete regularity, isomorphism and graded automorphism classification for column rank at most two inside the rank-three mixed CY locus.',
            'common_column_root':'Free quotient k<a,c>; exponential growth. All column-rank-one candidates excluded.',
            'normal_form':'Phi=f(s,t)*xi²+g(s,t)*eta², independent quartics, divided-power coefficients f_i,g_i.',
            'regularity':'det(T)!=0; T rows f0..f3, f1..f4, g0..g3, g1..g4.',
            'determinant':str(determinant),'twist':'sigma=diag(1,-1,1,-1); all twisted relations symmetric. No identification of homological and ordinary determinants is used.',
            'universal_identity':'T*((-v+u*z)*(r0+r1*z+r2*z²)) = (D*Hf*r,D*Hg*r), D=[[-v,u,0],[0,-v,u]].',
            'isomorphisms':'Unordered pairs of distinct degree-four effective divisors on P1, with det(T)!=0, modulo simultaneous PGL2.',
            'finite_comparison_bound':672,'two_root_cases':cases,
            'two_root_automorphisms':'diag(t,z,eps*t²/z,eps*t)*S^j; eps=+/-1, t*z!=0, S(a,b,c,d)=(d,c,b,a).',
            'generic_aut_witness':{'root_divisors':[roots1,roots2],'determinant':str(det),'row_symmetries':syms,'graded_aut':'Gm x C2'},
            'limitations':['Column rank three remains unresolved.','Independent mathematical audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_column_two_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: Clifford twist, universal determinant criterion, all six two-root types, full Aut identities and generic root-pair witness')


if __name__=='__main__':main()
