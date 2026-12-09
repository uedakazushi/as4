"""Universal cubic model and the symmetric quadratic center in wedge rank three."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_biform import coefficient_matrices,quadrics
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K
from verify_frobenius_nonkoszul_q212 import full_relations


def quotient(relations,degree):
    matrix,words=full_relations(relations,degree);ec,piv=matrix.rref(method='GJ');free=[j for j in range(4**degree) if j not in piv]
    C=sp.zeros(4**degree,len(free));E=ec.to_Matrix()
    for i,j in enumerate(free):C[j,i]=1
    for i,j in enumerate(piv):
        for k,col in enumerate(free):C[j,k]=-E[i,col]
    assert matrix.to_Matrix()*C==sp.zeros(matrix.shape[0],len(free))
    return C,free,words


def commutator_coordinates(C,z,i):
    return C.T*(sp.kronecker_product(z,sp.eye(4)[:,i])-sp.kronecker_product(sp.eye(4)[:,i],z))


def prolongation(z):
    return sp.Matrix([[z[3*j],z[3*j+1]] if row==0 else [z[3*j+1],z[3*j+2]] for j in range(3) for row in range(2)])


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y;W=sp.Matrix.hstack(K[0],K[5],K[2]-K[3]);C,free,words=quotient(W,3)
    reversal=sp.Matrix.vstack(*[C[words.index(tuple(reversed(words[j]))),:] for j in free])
    assert len(free)==40 and (sp.eye(40)-reversal).rank()==12
    polys=[a*a,2*a*c,c*c,2*a*b,2*(a*d+b*c),2*c*d,b*b,2*b*d,d*d]
    F=sp.Matrix.hstack(*[(-1)**row*commutator_coordinates(C,tensor_quad(polys[3*j+2*row]),2*(1-row)+out) for j in range(3) for row in range(2) for out in range(2)])
    assert F.rank()==12
    z=sp.symbols('z:9');Z=prolongation(z);poly=sum(x*y for x,y in zip(z,polys))
    for i in range(4):
        expected=(-1 if i<2 else 1)*F*sp.kronecker_product(Z[:,1-i//2],sp.eye(2)[:,i%2])
        assert sp.expand(commutator_coordinates(C,tensor_quad(poly),i)-expected)==sp.zeros(40,1)
    # The missing symmetric determinant component has incompatible column outputs.
    Delta=tensor_quad(a*d-b*c)
    DC=sp.Matrix.hstack(*[F.gauss_jordan_solve(commutator_coordinates(C,Delta,i))[0] for i in range(4)])
    expected=sp.zeros(12,4)
    for row in range(2):
        expected[4*0+2*row+1,2*row]=-1
        expected[4*1+2*row,2*row]=sp.Rational(1,2)
        expected[4*1+2*row+1,2*row+1]=-sp.Rational(1,2)
        expected[4*2+2*row,2*row+1]=1
    assert DC==expected
    reports=[]
    examples=[('generic_witness',[(-1)**i*(i+1) for i in range(15)]),('nonkoszul94',[1,1,1,1,1,0,1,1,1,0,1,0,0,1,0])]
    for name,values in examples:
        M=coefficient_matrices(values);R=sp.Matrix.hstack(W,*[tensor_quad(q) for q in quadrics(M)]);C2,free2,_=quotient(R,2);C3,free3,_=quotient(R,3)
        T=third_catalecticant(M);left=sp.Matrix.vstack(*[v.T for v in T.T.nullspace()]);equations=sp.Matrix(list(left*Z)).jacobian(z);assert equations.rank()==4
        for v in equations.nullspace():
            zz=tensor_quad(sum(x*y for x,y in zip(v,polys)))
            assert all(commutator_coordinates(C3,zz,i)==sp.zeros(20,1) for i in range(4))
        operator=sp.Matrix.vstack(*[sp.Matrix.hstack(*[commutator_coordinates(C3,sp.eye(16)[:,j],i) for j in free2]) for i in range(4)])
        assert operator.rank()==8
        entry={'name':name,'parameters':values,'catalecticant_rank':T.rank(),'prolongation_equation_rank':4,'symmetric_center_dimension':2,'full_center_operator_shape':list(operator.shape),'full_center_operator_rank':8}
        if name=='nonkoszul94':
            z1=sp.eye(16)[:,10];z2=sum((sp.eye(16)[:,j] for j in [4,6,12,14]),sp.zeros(16,1))
            assert all(commutator_coordinates(C3,zz,i)==sp.zeros(20,1) for zz in [z1,z2] for i in range(4))
            ell1=sp.Matrix([0,-1,0,-1]);ell2=sp.Matrix([1,2,1,2])
            assert C3.T*(sp.kronecker_product(z1,ell1)+sp.kronecker_product(z2,ell2))==sp.zeros(20,1)
            center_products=C3.T*sp.Matrix.hstack(*[sp.kronecker_product(zz,sp.eye(4)[:,i]) for zz in [z1,z2] for i in range(4)])
            assert center_products.rank()==7
            B=sp.Matrix.hstack(R,z1,z2);B3,_,_=quotient(B,3);assert B3.cols==13
            entry.update(center_basis=['c²','ba+bc+da+dc'],linear_syzygy='-c²*(b+d)+(ba+bc+da+dc)*(a+2b+c+2d)=0',central_product_rank=7,central_quotient_degree3=13)
        reports.append(entry)
    report={'status':'PASS','scope':'All symmetric quadratic central elements when rank(T)=4; dimension2 in column rank3 and dimension3 in column rank2. Generic full degree-two center has dimension2.',
            'universal_cubic_quotient_dimension':40,'universal_reversal_minus_dimension':12,'F_basis':'For colquad(a²,2ab,b²), [q,c],[q,d]; for(c²,2cd,d²), -[q,a],-[q,b], interleaved by column quadric.',
            'Delta_commutator_coordinates':[[str(v) for v in row] for row in DC.tolist()],
            'center_formula':'z in J=Sym²(row) tensor Sym²(column) is central iff im Z(z) subset im T; take the quotient by U. No symmetric central element has a nonzero determinant component.',
            'reversal_minus_A3':'(k6/im T) tensor k2, dimension2*(6-rank T)',
            'examples':reports,'limitations':['The full center is asserted to be two-dimensional only generically; additional reversal-odd centers at special points are not classified.','A two-dimensional central space need not be a regular sequence;94 has an explicit linear syzygy.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_quadratic_center_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: universal cubic model, central prolongation identities, generic full center2 and explicit central syzygy in94')


if __name__=='__main__':main()
