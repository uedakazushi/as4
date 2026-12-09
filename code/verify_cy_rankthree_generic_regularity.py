"""Finite certificates used in the generic-regularity proof via dual bar complexes.

All-degree Koszulity follows from the finite-flat-family lemma in the proof,
not from a finite prefix of Hilbert dimensions or bar homology.
"""
from pathlib import Path
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_biform import coefficient_matrices,quadrics
from verify_cy_rankthree_column_two import catalecticant
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K,cyclic
from verify_frobenius_nonkoszul_q212 import full_relations


def main():
    root=Path(__file__).resolve().parents[1];values=[0]*15;values[6]=values[14]=1
    omega=[K[0],K[5],K[2]-K[3]];q=[tensor_quad(f) for f in quadrics(coefficient_matrices(values))];R=sp.Matrix.hstack(*omega,*q)
    assert R.rank()==6 and catalecticant([0,1,0,0,0],[0,0,0,1,0]).det()==1
    top=sum((sp.kronecker_product(f,o)+sp.kronecker_product(o,f) for f,o in zip(q,omega)),sp.zeros(256,1))
    assert cyclic(top,1)==sp.zeros(256,1)
    assert [sp.Matrix(4**i,4**(4-i),list(top)).rank() for i in [1,2,3]]==[4,6,4]
    E=sp.Matrix.hstack(*R.T.nullspace());reports=[];bases={1:[(i,) for i in range(4)]};coordinates={}
    for degree,expected in [(2,6),(3,4),(4,1),(5,0)]:
        matrix,words=full_relations(E,degree);ec,piv=matrix.rref(method='GJ');free=[j for j in range(4**degree) if j not in piv];assert len(free)==expected
        idx={j:i for i,j in enumerate(free)};rows=ec.to_dod();coord={words[j]:{i:sp.QQ.one} for i,j in enumerate(free)}
        for i,j in enumerate(piv):coord[words[j]]={idx[k]:-v for k,v in rows[i].items() if k in idx and v}
        C=DomainMatrix({i:coord[w] for i,w in enumerate(words) if coord[w]},(4**degree,len(free)),sp.QQ)
        assert (matrix*C).is_zero_matrix
        bases[degree]=[words[j] for j in free];coordinates[degree]=coord
        reports.append({'degree':degree,'shape':list(matrix.shape),'rank':len(piv),'dimension':len(free),'free_words':[list(w) for w in bases[degree]],'pivot_columns':list(piv)})
    pairing_determinants=[]
    for degree in range(1,4):
        B=sp.Matrix([[sp.QQ.to_sympy(coordinates[4][x+y].get(0,sp.QQ.zero)) for y in bases[4-degree]] for x in bases[degree]])
        assert B.det()!=0;pairing_determinants.append(str(B.det()))
    # Seven independent tangent directions: projective scaling and two sl2 actions.
    values2=[(-1)**i*(i+1) for i in range(15)];M=coefficient_matrices(values2);s,t,x,y=sp.symbols('s t x y')
    phi=sp.expand(sum(sp.binomial(4,i)*s**(4-i)*t**i*(x*x*m[0,0]+2*x*y*m[0,1]+y*y*m[1,1]) for i,m in enumerate(M)))
    columns=[phi,s*sp.diff(phi,t),t*sp.diff(phi,s),s*sp.diff(phi,s)-t*sp.diff(phi,t),x*sp.diff(phi,y),y*sp.diff(phi,x),x*sp.diff(phi,x)-y*sp.diff(phi,y)]
    monomials=[s**(4-i)*t**i*x**(2-j)*y**j for i in range(5) for j in range(3)]
    J=sp.Matrix([[sp.Poly(col,s,t,x,y).coeff_monomial(m) for col in columns] for m in monomials]);minor=J[:7,:].det();assert minor==-548659200
    report={'status':'PASS','scope':'Finite data for all-degree generic AS-regularity of the15-parameter rank-three CY family, and generic moduli dimension8.',
            'regular_basepoint_parameters':values,'regular_basepoint_criterion':'Column rank two with f1=g3=1, det(T)=1; regularity proved in CY_RANKTHREE_COLUMN_TWO.',
            'flattening_ranks':[4,6,4],'dual_basepoint_dimensions':[1,4,6,4,1,0],'dual_basepoint_reports':reports,'Frobenius_pairing_determinants':pairing_determinants,
            'all_degree_argument':'On a nonempty open around the basepoint, the dual is a finite flat family of16-dimensional quadratic Frobenius algebras. In each internal degree, the normalized bar complex has constant chain dimensions. Exactness off the diagonal at the Koszul basepoint forces exactness over the function field by semicontinuity of ranks. Thus the generic dual and primal are Koszul.',
            'tangent_witness':{'parameters':values2,'columns':'Phi,s*d_t,t*d_s,s*d_s-t*d_t,x*d_y,y*d_x,x*d_x-y*d_y','row_monomials':[str(m) for m in monomials[:7]],'minor':int(minor)},
            'generic_moduli_dimension':'14 projective parameters minus6 orbit dimensions =8; a dimension statement, not full normal forms.',
            'regular_no_AS3_subalgebra':'At the geometric generic point the smooth-discriminant obstruction from92 holds together with AS-regularity.',
            'limitations':['No single finite test or Zariski-open set of all regular k-valued points is asserted.','Over uncountable algebraically closed fields the conclusion holds very generally; over arbitrary fields it is stated at the geometric generic point.','No regularity claim for the numerical tangent/smooth-net witness.','Independent audit pending; generic bar argument is a standard rank principle, not a claimed new general theorem.']}
    (root/'certificates/cy_rankthree_generic_regularity_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: regular specialization, finite-flat dual data, perfect pairings and nonzero7x7 orbit minor; all-degree argument in proof')


if __name__=='__main__':main()
