"""Exact CY recognition and Hamiltonian orbit certificate at four commutators."""
from itertools import combinations, product
from pathlib import Path
import json
import sympy as sp
from verify_scalar_large_commutators import S, K, PAIRS, WORDS, INDEX, product_basis, volume, cyclic, certificate

A,B,C = sp.symbols('a b c')
BASE = (A,B,C)


def quadratic_tensor(polynomial):
    pp=sp.Poly(sp.expand(polynomial),*BASE);v=sp.zeros(16,1)
    for i in range(3):
        v[5*i]=pp.coeff_monomial(BASE[i]**2)
        for j in range(i+1,3):
            v[4*i+j]=v[4*j+i]=pp.coeff_monomial(BASE[i]*BASE[j])/2
    return v


def relations(H):
    return sp.Matrix.hstack(*K[:4],K[4]+quadratic_tensor(sp.diff(H,C)),K[5]-quadratic_tensor(sp.diff(H,B)))


def transform(H,r,L,w,s):
    yy=sp.Matrix(w)*A+L.T*sp.Matrix([B,C])
    return sp.cancel(H.subs({A:r*A,B:yy[0],C:yy[1]},simultaneous=True)/(s*L.det()))


def mod_a_cube(H):
    return sp.expand(H-sp.Poly(H,A,B,C).coeff_monomial(A**3)*A**3)


def main():
    root=Path(__file__).resolve().parents[1];vol=volume();Cspace=product_basis()
    mixed=sp.Matrix.hstack(*[sp.kronecker_product(q,o)+sp.kronecker_product(o,q) for q,o in product(S,K)])
    basis=mixed.row_join(Cspace)
    matrix=sp.Matrix.hstack(*[cyclic(basis[:,j],1) for j in range(81)])
    kernel=sp.Matrix.hstack(*matrix.nullspace());assert kernel.shape==(81,46)
    assert kernel[60:,:].rank()==1
    assert Cspace*kernel[60:,:] == vol*(Cspace*kernel[60:,:])[INDEX[(0,1,2,3)],:]
    # The symmetric-square projection is absent here; the full alternating block is volume.
    omega_basis=sp.zeros(6,2);omega_basis[0,0]=omega_basis[1,1]=1
    pairing=sp.zeros(6)
    pairing[0,5]=pairing[5,0]=1;pairing[1,4]=pairing[4,1]=-1;pairing[2,3]=pairing[3,2]=1
    assert pairing.det()!=0 and pairing.inv()==pairing
    assert omega_basis.T*pairing*omega_basis==sp.zeros(2)
    omega1=sp.Matrix(sp.symbols('o:6'));omega2=sp.Matrix(sp.symbols('p:6'))
    def wedge(x,y):
        return x[0]*y[5]+x[5]*y[0]-x[1]*y[4]-x[4]*y[1]+x[2]*y[3]+x[3]*y[2]
    assert (omega1.T*pairing*omega2)[0]==wedge(omega1,omega2)
    D1,D2,U,V,T,E,F,G,J=sp.symbols('D1 D2 U V T E F G J')
    H=A*A*(D1*B+D2*C)+A*(U*B*B/2+V*B*C+T*C*C/2)+E*B**3/3+F*B*B*C+G*B*C*C+J*C**3/3
    q1=quadratic_tensor(sp.diff(H,B));q2=quadratic_tensor(sp.diff(H,C))
    potential=vol-sp.kronecker_product(q1,K[0])-sp.kronecker_product(K[0],q1)-sp.kronecker_product(q2,K[1])-sp.kronecker_product(K[1],q2)
    assert cyclic(potential,1)==sp.zeros(256,1)
    restricted=sp.Matrix.hstack(*[sp.kronecker_product(q,K[j])+sp.kronecker_product(K[j],q) for j in [0,1] for q in S])
    restricted_matrix=sp.Matrix.hstack(*[cyclic(restricted[:,j],1) for j in range(20)])
    assert restricted_matrix.rank()==11
    h_coordinates=sp.Matrix(list(q1)+list(q2)).jacobian([D1,D2,U,V,T,E,F,G,J])
    assert h_coordinates.rank()==9
    R=relations(H);flat=sp.Matrix(16,16,list(potential));ids=[4*i+j for i,j in PAIRS]
    assert (flat-R*R[ids,:].inv()*flat[ids,:]).applyfunc(sp.expand)==sp.zeros(16)
    flat_minor=sp.factor(flat[ids,ids].det());assert flat_minor in [1,-1]
    # Full parabolic covariance on the two derivation equations.
    r,s=sp.symbols('r s',nonzero=True);ell=sp.symbols('l:4');xx=sp.symbols('w:2')
    L=sp.Matrix(2,2,ell);ww=sp.Matrix(xx);Hprime=transform(H,r,L,ww,s)
    grad=sp.Matrix([sp.diff(H,B),sp.diff(H,C)])
    substituted=grad.subs({A:r*A,B:xx[0]*A+ell[0]*B+ell[2]*C,C:xx[1]*A+ell[1]*B+ell[3]*C},simultaneous=True)
    symplectic=sp.Matrix([[0,1],[-1,0]])
    check=s*L.T*symplectic*sp.Matrix([sp.diff(Hprime,B),sp.diff(Hprime,C)])-symplectic*substituted
    assert check.applyfunc(sp.cancel)==sp.zeros(2,1)
    # Extra scaling actions on the already classified affine Hamiltonian charts.
    bb,d1,d2,v,kap,tau,d=sp.symbols('beta d1 d2 v kappa tau d',nonzero=True)
    HA=(B**3+C**3)/3+A*bb*B*C+A*A*(d1*B+d2*C)
    expected=HA.subs({bb:kap*bb,d1:kap**2*d1,d2:kap**2*d2},simultaneous=True)
    assert sp.cancel(transform(HA,1,sp.eye(2)/kap,[0,0],1/kap)-expected)==0
    HB=B*B*C+A*v*C*C/2+A*A*(d1*B+d2*C)
    expected=HB.subs({v:kap*tau*v,d1:kap**2*d1/tau,d2:kap**2*d2},simultaneous=True)
    assert sp.cancel(transform(HB,kap,sp.diag(1,tau),[0,0],1)-expected)==0
    HC=B**3/3+A*C*C/2+A*A*d*B
    assert sp.cancel(transform(HC,kap**3,sp.diag(kap,1),[0,0],kap**2)-HC.subs(d,kap**4*d))==0
    # S3 invariants on beta=1 and projective invariants on beta=0.
    om=sp.Symbol('omega');reduce_omega=lambda f:sp.rem(sp.expand(f),om*om+om+1,om)
    invariants=[d1*d2,d1**3+d2**3]
    for inv in invariants:
        assert reduce_omega(inv.subs({d1:om*d1,d2:om**2*d2},simultaneous=True)-inv)==0
        assert sp.expand(inv.subs({d1:d2,d2:d1},simultaneous=True)-inv)==0
    HA1=HA.subs(bb,1)
    assert sp.cancel(transform(HA1,1,sp.Matrix([[0,1],[1,0]]),[0,0],-1)-HA1.subs({d1:d2,d2:d1},simultaneous=True))==0
    projective=d1**3/d2**3+d2**3/d1**3
    assert reduce_omega(sp.cancel(projective.subs({d1:om*d1,d2:om**2*d2},simultaneous=True)-projective).as_numer_denom()[0])==0
    assert sp.cancel(projective.subs({d1:d2,d2:d1},simultaneous=True)-projective)==0
    # Every listed representative has exactly rank two, uniformly in its parameters.
    unrestricted_d=sp.Symbol('d')
    normals=[('A1',HA.subs(bb,1)),('A2',(B**3+C**3)/3+A*A*(unrestricted_d*B+C)),
             ('A2_infinity',(B**3+C**3)/3+A*A*B),('A3',(B**3+C**3)/3),
             ('B1',B*B*C+A*C*C/2+A*A*(unrestricted_d*B+C))]
    for n,(vv,dd1,dd2) in enumerate([(1,1,0),(1,0,0),(0,1,1),(0,1,0),(0,0,1),(0,0,0)],2):
        normals.append((f'B{n}',B*B*C+A*vv*C*C/2+A*A*(dd1*B+dd2*C)))
    normals += [('C1_zero',B**3/3+A*C*C/2),('C1_one',B**3/3+A*C*C/2+A*A*B),
                ('C2',B**3/3+A*B*C),('C3',B**3/3+A*A*C),('D1',A*B*C),('D2',A*B*B/2+A*A*C)]
    mons=[A*A,A*B,A*C,B*B,B*C,C*C];normal_reports=[]
    for label,ham in normals:
        derivatives=sp.Matrix([[sp.Poly(sp.diff(ham,x),A,B,C).coeff_monomial(mon) for x in [B,C]] for mon in mons])
        minors=[(rows,sp.factor(derivatives[list(rows),:].det())) for rows in combinations(range(6),2)]
        rows,value=next((rows,value) for rows,value in minors if value!=0 and not value.free_symbols)
        normal_reports.append({'label':label,'Hamiltonian':str(ham),'derivative_minor_rows':list(rows),'minor':str(value)})
    excluded=[B**3/3+A*A*d1*B,A*B*B/2,A*A*(d1*B+d2*C),sp.Integer(0)]
    assert all(sp.Matrix([[sp.Poly(sp.diff(ham,x),A,B,C).coeff_monomial(mon) for x in [B,C]] for mon in mons]).rank()<=1 for ham in excluded)
    report={'status':'PASS','scope':'CY targets with exactly four independent actual commutator relations.',
            'universal_CY_zero_SS':{'kernel_dimension':46,'alternating_block_dimension':1,'rank_certificate':certificate(matrix)},
            'isotropic_plane':'omega1=a wedge b, omega2=a wedge c; wedge pairing verified exactly',
            'Hamiltonian_space':{'dimension':9,'restricted_linear_rank_certificate':certificate(restricted_matrix),'Hamiltonian':str(H)},
            'relation_space':'k[a,b,c][u;delta], delta(a)=0, delta(b)=H_c, delta(c)=-H_b',
            'constant_flattening_minor':str(flat_minor),'full_action':'Hprime=H(r a,w a+L^T X)/(s det L) modulo a^3',
            'normal_forms':normal_reports,'isomorphism_class_set':'k^2 disjoint union P^1 disjoint union k disjoint union thirteen points',
            'finite_parameters':{'A1':'(d1*d2,d1^3+d2^3)','A2':'projective j=(d1/d2)^3+(d2/d1)^3, infinity allowed','B1':'d^2'},
            'limitations':['Recognition, orbit completeness and geometric isotropic-plane argument are written proofs.',
                           'Uses the previously written kappa=0 Hamiltonian affine orbit classification.',
                           'Independent audit and novelty search pending; global classification incomplete.']}
    (root/'certificates/cy_four_commutators_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: universal CY decomposition, isotropic plane, nine Hamiltonians, full flag action and all orbit-table representatives')


if __name__=='__main__':main()
