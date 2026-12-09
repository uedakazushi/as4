"""Dual of the central quotient as the diagonal of two (1,2) relations."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_biform import coefficient_matrices,quadrics
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_rankthree_quadratic_center import quotient,prolongation,commutator_coordinates
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K
from verify_x_full22 import exact_hilbert_from_coefficients


def pencil_quadrics(left):
    a,b,c,d=Y;out=[]
    for i in range(left.rows):
        p=list(left[i,:])
        out.extend([p[0]*a*a+p[1]*a*c+p[2]*a*b+p[3]*(a*d+b*c)/2+p[4]*b*b+p[5]*b*d,
                    p[0]*a*c+p[1]*c*c+p[2]*(a*d+b*c)/2+p[3]*c*d+p[4]*b*d+p[5]*d*d])
    return out


def universal_segre_relations():
    def unit(i,j):return sp.eye(16)[:,4*i+j]
    return [unit(0,2)-unit(2,0),unit(1,3)-unit(3,1),unit(0,3)-unit(2,1),unit(3,0)-unit(1,2)]


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y;polys=[a*a,2*a*c,c*c,2*a*b,2*(a*d+b*c),2*c*d,b*b,2*b*d,d*d]
    z=sp.symbols('z:9');zz=tensor_quad(sum(x*y for x,y in zip(z,polys)));ll=sp.symbols('l:12');left=sp.Matrix(2,6,ll)
    four=pencil_quadrics(left);pairings=sp.Matrix([(zz.T*tensor_quad(q))[0] for q in four])
    assert sp.expand(pairings-sp.Matrix(list(left*prolongation(z))))==sp.zeros(4,1)
    # Segre image: rows are number of v's, followed by the ordered column word.
    segre=sp.zeros(12,16)
    for i in range(4):
        for j in range(4):segre[4*(i//2+j//2)+2*(i%2)+j%2,4*i+j]=1
    universal=sp.Matrix.hstack(*universal_segre_relations());assert segre.rank()==12 and segre*universal==sp.zeros(12,4)
    for row in range(2):
        p=list(left[row,:])
        for shift in range(2):
            expected=sp.zeros(12,1)
            for r in range(2):
                expected[4*(shift+r)]=p[r]
                expected[4*(shift+r)+1]=expected[4*(shift+r)+2]=p[2+r]/2
                expected[4*(shift+r)+3]=p[4+r]
            assert segre*tensor_quad(four[2*row+shift])==expected
    examples=[('generic_witness',[(-1)**i*(i+1) for i in range(15)]),('failure94',[1,1,1,1,1,0,1,1,1,0,1,0,0,1,0]),
              ('regular_Ore97',[0,1,0,0,1,0,0,0,0,1,0,0,1,0,0]),('late_failure98',[1,1,2,0,7,11,0,2,0,1,3,5,0,5,3])]
    reports=[]
    for name,values in examples:
        mats=coefficient_matrices(values);R=sp.Matrix.hstack(K[0],K[5],K[2]-K[3],*[tensor_quad(q) for q in quadrics(mats)])
        T=third_catalecticant(mats);left=sp.Matrix.vstack(*[v.T for v in T.T.nullspace()]);assert left.shape==(2,6)
        eq=sp.Matrix(list(left*prolongation(z))).jacobian(z);assert eq.rank()==4
        ff=sp.symbols('f:15');formal=sp.Matrix([ff[:4],ff[1:5],ff[5:9],ff[6:10],ff[10:14],ff[11:15]])
        fiber_equations=sp.Matrix(list(left*formal)).jacobian(ff);assert fiber_equations.rank()==8
        Brel=sp.Matrix.hstack(K[0],K[5],K[2]-K[3],*[tensor_quad(sum(x*y for x,y in zip(v,polys))) for v in eq.nullspace()])
        Drel=sp.Matrix.hstack(universal,*[tensor_quad(q) for q in pencil_quadrics(left)])
        assert Brel.rank()==Drel.rank()==8 and Brel.T*Drel==sp.zeros(8,8)
        Erel=sp.Matrix.hstack(*R.T.nullspace());added=R;centers=[]
        for j in range(Brel.cols):
            if added.row_join(Brel[:,j]).rank()>added.cols:added=added.row_join(Brel[:,j]);centers.append(Brel[:,j])
        C3,_,_=quotient(R,3);mu=C3.T*sp.Matrix.hstack(*[sp.kronecker_product(c,sp.eye(4)[:,i]) for c in centers for i in range(4)])
        added=Drel;dual_parameters=[]
        for j in range(Erel.cols):
            if added.row_join(Erel[:,j]).rank()>added.cols:added=added.row_join(Erel[:,j]);dual_parameters.append(Erel[:,j])
        DC3,_,_=quotient(Drel,3)
        central=all(commutator_coordinates(DC3,j,i)==sp.zeros(DC3.cols,1) for j in dual_parameters for i in range(4))
        assert len(centers)==len(dual_parameters)==2 and central==(mu.rank()==8)
        entry={'name':name,'parameters':values,'left_kernel':[[str(x) for x in row] for row in left.tolist()],
               'four_additional_dual_relations':[str(q) for q in pencil_quadrics(left)],'center_product_rank':mu.rank(),
               'dual_parameters_central':central,'D_degree3':DC3.cols,'fixed_pencil_linear_fiber_dimension':7}
        if name=='late_failure98':
            dims=[]
            for rel in [Brel,Drel]:
                coefficients=[[(i//4,i%4,sp.QQ.from_sympy(rel[i,j])) for i in range(16) if rel[i,j]] for j in range(rel.cols)]
                dims.append(exact_hilbert_from_coefficients(coefficients,sp.QQ,5)[0])
            assert dims==[[1,4,8,12,16,24],[1,4,8,12,16,20]]
            t=sp.Symbol('t');product=sp.expand(sum(x*t**i for i,x in enumerate(dims[0]))*sum(x*(-t)**i for i,x in enumerate(dims[1])))
            assert product.coeff(t,5)==4
            entry.update(B_dimensions=dims[0],D_dimensions=dims[1],Hilbert_product_degree5=4)
        reports.append(entry)
    report={'status':'PASS','scope':'Exact dual-pencil presentation and a conditional regularity reduction, without a general Koszulity claim for the pencil algebra.',
            'diagonal_presentation':'D=direct_sum_n [(k[u,v] tensor k<s,t>)/(L1,L2)]_(n,n), with L_j=(l0*u+l1*v)s²+(l2*u+l3*v)(st+ts)/2+(l4*u+l5*v)t².',
            'quadratic_generators':'a=u*s,b=u*t,c=v*s,d=v*t; universal Segre4 plus u*L_j,v*L_j.',
            'general_duality_lemma':'For central Z in A2, the additional quadratic parameters of (A/(Z))! -> A! are central iff Z tensor A1 -> A3 is injective.',
            'sufficient_regularities':'Assume E=A! is Frobenius14641, the8 central cubic products are independent, and D is Koszul with H=(1+t)^2/(1-t)^2. Then E is a central regular quadratic quotient of D and A is AS4.',
            'examples':reports,'limitations':['The sufficient condition still requires all-degree Koszulity and Hilbert series of D.','No necessity under an unstated domain assumption is used.','The late example has central dual parameters but D is not Koszul.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_central_pencil_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: symbolic pencil pairing/Segre identities, four dual presentations, dual centrality criterion and the late example reduction')


if __name__=='__main__':main()
