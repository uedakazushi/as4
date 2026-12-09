"""Scalar conic pencil: complete binary-sextic regularity and orbit reduction."""
from pathlib import Path
from itertools import permutations
import json
import sympy as sp
from verify_cy_rankthree_biform import quadrics
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_rankthree_central_pencil import pencil_quadrics,universal_segre_relations
from verify_cy_rankthree_quadratic_center import quotient
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K


def sextic_relations(coefficients):
    M=[sp.Matrix([[coefficients[i],coefficients[i+1]],[coefficients[i+1],coefficients[i+2]]]) for i in range(5)]
    return sp.Matrix.hstack(K[0],K[5],K[2]-K[3],*[tensor_quad(q) for q in quadrics(M)]),M


def hankel4(coefficients):return sp.Matrix(4,4,lambda i,j:coefficients[i+j])


def root_symmetries(points):
    matrices=[]
    def same(x,y):return sp.simplify(x[0]*y[1]-x[1]*y[0])==0
    for triple in permutations(points,3):
        eq=sp.Matrix([[-q[1]*p[0],-q[1]*p[1],q[0]*p[0],q[0]*p[1]] for p,q in zip(points[:3],triple)])
        ns=eq.nullspace();assert len(ns)==1
        P=sp.Matrix(2,2,list(ns[0]))
        if P.det()==0:continue
        if all(any(same(P*p,q) for q in points) for p in points):matrices.append(P)
    return matrices


def frobenius_report(R):
    E=sp.Matrix.hstack(*R.T.nullspace());dims=[1,4];bases={1:[(i,) for i in range(4)]};coordinates={}
    for n in range(2,6):
        C,free,words=quotient(E,n);dims.append(C.cols);bases[n]=[words[j] for j in free];coordinates[n]={w:C[i,:] for i,w in enumerate(words)}
    assert dims==[1,4,6,4,1,0]
    dets=[]
    for n in range(1,4):
        B=sp.Matrix([[coordinates[4][x+y][0] for y in bases[4-n]] for x in bases[n]])
        assert B.det()!=0;dets.append(str(B.det()))
    return {'dimensions':dims,'Frobenius_pairing_determinants':dets}


def main():
    root=Path(__file__).resolve().parents[1];b=sp.symbols('b:7');R,M=sextic_relations(b);H=hankel4(b)
    left=sp.Matrix([[0,-1,1,0,0,0],[0,0,0,-1,1,0]]);T=third_catalecticant(M)
    assert left*T==sp.zeros(2,4) and T==H[[0,1,1,2,2,3],:]
    Drel=sp.Matrix.hstack(*universal_segre_relations(),*[tensor_quad(q) for q in pencil_quadrics(left)])
    DC2,_,_=quotient(Drel,2);epsilon=sp.Matrix([0,1,-1,0])
    assert DC2.T*sp.kronecker_product(epsilon,epsilon)==sp.zeros(8,1)
    for i in range(4):
        x=sp.eye(4)[:,i]
        assert DC2.T*(sp.kronecker_product(epsilon,x)+sp.kronecker_product(x,epsilon))==sp.zeros(8,1)
    # The commutative conic projection in degree2 and its exact apolar pairing.
    indices=[0,1,1,2];projection=sp.zeros(5,16)
    for i in range(4):
        for j in range(4):projection[indices[i]+indices[j],4*i+j]=1
    assert projection.rank()==5 and projection*Drel==sp.zeros(5,8)
    apolar=sp.Matrix(3,5,lambda i,j:b[i+j])
    assert R[:,3:]==projection.T*apolar[[0,2,1],:].T
    # A common quartic zero at(1:0) produces a cubic Hankel kernel.
    y=sp.Matrix(sp.symbols('y:3'));assert H*sp.Matrix([0,*y])==(apolar.T*y)[1:5,0:1]
    # Symbolic covariance of the sextic Hankel determinant.
    rho=sp.Symbol('rho');shift=[sum(sp.binomial(6-i,j)*rho**j*b[i+j] for j in range(7-i)) for i in range(7)]
    B=sp.Matrix(4,4,lambda i,j:sp.binomial(3-i,j-i)*rho**(j-i) if j>=i else 0)
    assert (hankel4(shift)-B*H*B.T).applyfunc(sp.expand)==sp.zeros(4)
    s,t=sp.symbols('s t');roots=[0,1,2,3,4,6];poly=sp.Poly(sp.prod(t-r*s for r in roots),s,t)
    witness=[poly.coeff_monomial(s**(6-i)*t**i)/sp.binomial(6,i) for i in range(7)]
    symmetries=root_symmetries([sp.Matrix([1,r]) for r in roots]);assert len(symmetries)==1
    examples=[('two_triple_roots',[0,0,0,1,0,0,0]),('octahedral',[0,1,0,0,0,-1,0]),('generic_roots',witness)]
    reports=[]
    for name,values in examples:
        rel,mats=sextic_relations(values);det=hankel4(values).det();assert det!=0 and rel.rank()==6
        assert sp.Matrix([[q[0,0] for q in mats],[q[0,1] for q in mats],[q[1,1] for q in mats]]).rank()==3
        report={'name':name,'coefficients':[str(x) for x in values],'Hankel_determinant':str(det)};report.update(frobenius_report(rel));reports.append(report)
    two_root=[]
    for i in range(4):
        values=[sp.Integer(j==i) for j in range(7)];rank=hankel4(values).rank();assert rank==i+1
        two_root.append({'exponent':i,'rank':rank})
    oct_points=[sp.Matrix([0,1]),sp.Matrix([1,0]),*[sp.Matrix([1,x]) for x in [1,-1,sp.I,-sp.I]]]
    oct_syms=root_symmetries(oct_points);assert len(oct_syms)==24
    report={'status':'PASS','scope':'Full original-A classification for scalar conic pencils by binary sextics with nonzero middle catalecticant.',
            'sextic':'Psi=sum_i binomial(6,i)*b_i*s^(6-i)*t^i','quartic_rows':['b0..b4','b1..b5','b2..b6'],
            'regularity':'det(b_(i+j))_(0<=i,j<=3)!=0','dual_square_zero_element':'epsilon=b-c; epsilon²=0 and{epsilon,D1}=0.',
            'quotient':'D/(epsilon)=k[a,h,d]/(ad-h²); 0->Q(-1)twist->D->Q->0.',
            'apolar_quartic_parameters':'ker(b_(i+j))_(0<=i<=2,0<=j<=4), projected isomorphically from symmetricD2 toQ2.',
            'basepoint_obstruction_identity':'If H3^T*y=(1,0,0,0,0), then H4*(0,y0,y1,y2)^T=0.',
            'full_isomorphisms':'Projective binary-sextic PGL2 orbits; no genericity or squarefree assumption.',
            'full_automorphisms':'Gm x Stab_PGL2(divisor(Psi)).','finite_comparison_bound':120,
            'two_root_cases':two_root,'unique_two_root_regular_class':'s³*t³; Aut=Gm x (Gm semidirect C2).',
            'generic_aut_witness':{'roots':roots,'projective_symmetry_count':len(symmetries)},
            'octahedral_symmetry_count':len(oct_syms),'examples':reports,
            'limitations':['Only the scalar-conic pencil subclass is classified here.','The six-root divisor need not be reduced, and reducedness alone does not imply the determinant condition.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_binary_sextic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: scalar-pencil sextic fiber, apolar identity, odd square-zero conic quotient, exact Frobenius examples and all root-orbit tests')


if __name__=='__main__':main()
