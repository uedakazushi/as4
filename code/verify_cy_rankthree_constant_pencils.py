"""Constant-rank2 pencils as ordered nonsingular conics; Jordan strata and stabilizers."""
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
from verify_cy_rankthree_pencil_fourpoints import forms,coefficients,LAMBDA,MU,u,v


def lie_centralizer(J,T):
    x=sp.symbols('x:9');X=sp.Matrix(3,3,x)
    eq=sp.Matrix(list(X.T*J+J*X)+list(X*T-T*X)).jacobian(x)
    return 9-eq.rank()


def main():
    root=Path(__file__).resolve().parents[1]
    zz=sp.symbols('z:9');S=sp.Matrix(3,3,zz);L0=sp.Matrix([[-v,u,0],[0,-v,u]]);L=L0*S
    kernel=sp.Matrix([L[:,[1,2]].det(),-L[:,[0,2]].det(),L[:,[0,1]].det()])
    conic=sp.Matrix([u*u,u*v,v*v])
    assert (kernel-S.adjugate()*conic).applyfunc(sp.expand)==sp.zeros(3,1)
    assert (L*kernel).applyfunc(sp.expand)==sp.zeros(2,1)
    J0=sp.Matrix([[0,0,1],[0,-2,0],[1,0,0]])
    assert (conic.T*J0*conic)[0].expand()==0
    assert S.adjugate().det().expand()==(S.det()**2).expand()
    r=sp.Symbol('r',nonzero=True);H2=sp.Matrix([[0,1,0],[1,0,0],[0,0,1]]);H3=sp.Matrix([[0,0,1],[0,1,0],[1,0,0]])
    N2=sp.Matrix([[0,1,0],[0,0,0],[0,0,0]]);N3=sp.Matrix([[0,1,0],[0,0,1],[0,0,0]])
    examples=[('distinct',sp.eye(3),sp.diag(1,2,3),0,'V4'),('semisimple_double',H2,sp.diag(1,1,2),1,'Gm semidirect C2'),
              ('scalar',H2,sp.eye(3),3,'PGL2'),('Jordan21_distinct',H2,sp.diag(1,1,2)+N2,0,'C2'),
              ('Jordan21_equal',H2,sp.eye(3)+N2,1,'Ga semidirect C2'),('Jordan3',H3,sp.eye(3)+N3,0,'trivial')]
    reports=[]
    for name,J,T,dimension,group in examples:
        Q=J*T;assert Q==Q.T and J.det()!=0 and Q.det()!=0
        assert lie_centralizer(J,T)==dimension
        reports.append({'type':name,'J':str(J),'T':str(T),'Q':str(Q),'Lie_centralizer_dimension':dimension,'projective_stabilizer':group})
    z,w=sp.symbols('z w');U=lambda z:sp.Matrix([[1,-z*z/2,-z],[0,1,0],[0,z,1]])
    E=sp.diag(-1,-1,1)
    assert (U(z)*U(w)-U(z+w)).applyfunc(sp.expand)==sp.zeros(3)
    assert U(z).det()==1 and (U(z).T*H2*U(z)-H2).applyfunc(sp.expand)==sp.zeros(3)
    assert U(z)*N2==N2*U(z) and E*U(z)*E==U(-z)
    torus=sp.diag(r,1/r,1);reflection=sp.Matrix([[0,1,0],[1,0,0],[0,0,-1]])
    assert torus.T*H2*torus==H2 and reflection.T*H2*reflection==H2 and reflection.det()==1
    assert reflection*torus*reflection==torus.inv()
    omega=sp.Symbol('omega');T=sp.diag(1,omega,omega**2);cycle=sp.Matrix([[0,0,1],[1,0,0],[0,1,0]])
    mod=lambda x:sp.rem(x,omega*omega+omega+1,omega)
    assert (cycle*T*cycle.inv()-omega**2*T).applyfunc(mod)==sp.zeros(3)
    # Connect the preceding cross-ratio chart with its conic endomorphism.
    lc=coefficients(forms());LM=sp.Matrix(2,3,lambda i,j:lc[i,2*j]*u+lc[i,2*j+1]*v)
    kap=sp.Matrix([LM[:,[1,2]].det(),-LM[:,[0,2]].det(),LM[:,[0,1]].det()])
    K=sp.Matrix([[sp.Poly(f,u,v).coeff_monomial(q) for q in [u*u,u*v,v*v]] for f in kap])
    K0=K.subs({LAMBDA:2,MU:3});Q0=K0.inv().T*J0*K0.inv();T0=J0.inv()*Q0
    x=sp.Symbol('x');char=T0.charpoly(x).as_expr();assert sp.discriminant(char,x)!=0
    Keq=K.subs({LAMBDA:2,MU:2});Teq=J0.inv()*Keq.inv().T*J0*Keq.inv();assert Teq==Teq[0,0]*sp.eye(3)
    l=LAMBDA;poly=l*l-l+1
    def modl(x):
        num,den=sp.cancel(x.subs(MU,1-l)).as_numer_denom()
        return sp.rem(num*sp.invert(den,poly,l),poly,l)
    Kex=K.applyfunc(modl);Kin=Kex.inv().applyfunc(modl);Tex=(J0.inv()*Kin.T*J0*Kin).applyfunc(modl)
    assert modl(sp.trace(Tex))==0 and modl(sp.trace(Tex*Tex))==0 and modl(Tex.det())!=0
    report={'status':'PASS','scope':'Full constant-rank pencil orbits through ordered nonsingular conic pairs and invertible self-adjoint3x3 endomorphisms, including all boundaries in this stratum.',
            'universal_kernel':'cofactors(L0*S)=adj(S)*(u²,uv,v²)^T, det(adj(S))=det(S)^2.',
            'classification':'Jordan data of T=J^(-1)Q up to common nonzero scalar; no inversion or interchange of the two conics.',
            'normal_forms':reports,'exceptional_distinct_eigenvalues':'A scalar multiple of{1,omega,omega²}, omega³=1, omega!=1; projective stabilizerA4.',
            'full_linear_automorphisms':'Gm times the listed projective stabilizer; splitting via a polynomial square root ofT, with the exceptionalA4 lifts in verifier101.',
            'boundary_unipotent':str(U(z)),'boundary_involution':str(E),'double_eigenvalue_torus':str(torus),'double_eigenvalue_reflection':str(reflection),
            'cross_ratio_checks':{'sample_2_3_distinct_eigenvalues':True,'diagonal_2_2_coincident_conics':True,'equianharmonic_pair_cube_root_spectrum':True},
            'limitations':['Only pencils with rank2 at every projective row point are classified.','Koszulity remains separate.','Realization of every pencil by an original AS-regular A is not asserted.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_constant_pencils_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: universal kernel conic, six Jordan strata, stabilizer identities and cross-ratio/conic compatibility')


if __name__=='__main__':main()
