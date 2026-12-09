"""Rank-three CY biform model, dual Segre quotient, and an open subalgebra obstruction."""
from pathlib import Path
from itertools import product
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import S,K,cyclic,certificate
from verify_cy_three_commutators_reduction import Y,tensor_quad

H=sp.symbols('h:15')


def coefficient_matrices(h=H):
    return [sp.Matrix([[h[0],h[1]],[h[1],h[2]]]),sp.Matrix([[h[6],h[7]],[h[7],h[9]]]),
            sp.Matrix([[h[8],h[10]],[h[10],h[11]]]),sp.Matrix([[h[12],h[13]],[h[13],h[14]]]),
            sp.Matrix([[h[3],h[4]],[h[4],h[5]]])]


def quadrics(matrices):
    a,b,c,d=Y;X=sp.Matrix([a,b]);Z=sp.Matrix([c,d]);M=matrices
    def value(i):return sp.expand((X.T*M[i]*X+2*X.T*M[i+1]*Z+Z.T*M[i+2]*Z)[0])
    return [value(0),value(2),value(1)]


def monomials3(degree):return [(i,j,degree-i-j) for i in range(degree+1) for j in range(degree+1-i)]


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y;h=H;M=coefficient_matrices();q=quadrics(M)
    omega=[K[0],K[5],K[2]-K[3]]
    basis=sp.Matrix.hstack(*[sp.kronecker_product(f,o)+sp.kronecker_product(o,f) for o in omega for f in S])
    equations=sp.Matrix.hstack(*[cyclic(basis[:,j],1) for j in range(30)]);rank_certificate=certificate(equations);assert rank_certificate['rank']==15
    qt=[tensor_quad(f) for f in q];top=sum((sp.kronecker_product(f,o)+sp.kronecker_product(o,f) for f,o in zip(qt,omega)),sp.zeros(256,1))
    assert cyclic(top,1)==sp.zeros(256,1) and sp.Matrix.vstack(*qt).jacobian(h).rank()==15
    # Decomposable conic and its commuting pencil.
    x,y,z=sp.symbols('x y z');skew=sp.Matrix(4,4,list(x*omega[0]+y*omega[1]+z*omega[2]))
    pf=sp.expand(skew[0,1]*skew[2,3]-skew[0,2]*skew[1,3]+skew[0,3]*skew[1,2]);assert pf==x*y-z*z
    parameter=sp.Symbol('rho');v1=sp.Matrix([1,0,parameter,0]);v2=sp.Matrix([0,1,0,parameter])
    assert sp.kronecker_product(v1,v2)-sp.kronecker_product(v2,v1)==omega[0]+parameter*omega[2]+parameter**2*omega[1]
    # Row GL2 generators: shear, diagonal, swap.
    shifted=[sp.expand(f.subs({c:c+parameter*a,d:d+parameter*b},simultaneous=True)) for f in q]
    transformed=[shifted[0]+2*parameter*shifted[2]+parameter**2*shifted[1],shifted[1],shifted[2]+parameter*shifted[1]]
    newM=[sum((sp.binomial(4-i,j)*parameter**j*M[i+j] for j in range(5-i)),sp.zeros(2)) for i in range(5)]
    assert all(sp.expand(l-r)==0 for l,r in zip(transformed,quadrics(newM)))
    r,s=sp.symbols('r s');diag={a:r*a,b:r*b,c:s*c,d:s*d};newM=[r**(4-i)*s**i*M[i] for i in range(5)]
    assert all(sp.expand(l-rh)==0 for l,rh in zip([r*r*q[0].subs(diag,simultaneous=True),s*s*q[1].subs(diag,simultaneous=True),r*s*q[2].subs(diag,simultaneous=True)],quadrics(newM)))
    ref={a:c,b:d,c:a,d:b};assert all(sp.expand(l-rh)==0 for l,rh in zip([q[1].subs(ref,simultaneous=True),q[0].subs(ref,simultaneous=True),q[2].subs(ref,simultaneous=True)],quadrics(list(reversed(M)))))
    # Column GL2 acts by determinant times congruence.
    ll=sp.symbols('l:4');L=sp.Matrix(2,2,ll);sub={a:ll[0]*a+ll[2]*b,b:ll[1]*a+ll[3]*b,c:ll[0]*c+ll[2]*d,d:ll[1]*c+ll[3]*d}
    assert all(sp.expand(l-rh)==0 for l,rh in zip([L.det()*f.subs(sub,simultaneous=True) for f in q],quadrics([L.det()*L*mat*L.T for mat in M])))
    # Universal four relations in the quadratic dual.
    rel=sp.Matrix.hstack(*omega,*qt)
    def pair(i,j):v=sp.zeros(16,1);v[4*i+j]=1;return v
    dual_rel=[pair(0,2)-pair(2,0),pair(1,3)-pair(3,1),pair(0,3)-pair(2,1),pair(3,0)-pair(1,2)]
    assert rel.T*sp.Matrix.hstack(*dual_rel)==sp.zeros(6,4)
    # Segre presentation: row inversions swap, preserving the column word.
    rules={(2,0):(0,2),(3,1):(1,3),(2,1):(0,3),(3,0):(1,2)}
    for left,right in rules.items():
        assert [j%2 for j in left]==[j%2 for j in right]
        assert [j//2 for j in left]==[1,0] and [j//2 for j in right]==[0,1]
    assert not any(word[:2] in rules and word[1:] in rules for word in product(range(4),repeat=3))
    counts=[sum(all(word[i:i+2] not in rules for i in range(n-1)) for word in product(range(4),repeat=n)) for n in range(7)]
    assert counts==[(n+1)*2**n for n in range(7)]
    # Explicit geometrically smooth discriminant quartic: all degree7 forms lie in its Jacobian ideal.
    values=[(-1)**i*(i+1) for i in range(15)];subs=dict(zip(h,values));Q=[sp.Matrix(4,4,list(v.subs(subs))) for v in qt]
    f=sp.expand((x*Q[0]+y*Q[1]+z*Q[2]).det());degree7=monomials3(7);degree4=monomials3(4)
    cols=[]
    for derivative in [sp.diff(f,t) for t in [x,y,z]]:
        for exponents in degree4:
            poly=sp.Poly(derivative*x**exponents[0]*y**exponents[1]*z**exponents[2],x,y,z)
            cols.append([poly.coeff_monomial(x**i*y**j*z**k) for i,j,k in degree7])
    J=sp.Matrix.hstack(*[sp.Matrix(col) for col in cols]);assert J.shape==(36,45)
    prime=101;field=sp.GF(prime);dm=DomainMatrix.from_Matrix(J).convert_to(field);_,pivots=dm.rref();assert len(pivots)==36
    determinant=dm.extract(range(36),pivots).det();assert determinant!=0
    # Modular nonzero determinant certifies a nonzero integer minor, hence rank36 over Q.
    sample_relation=rel.subs(subs);assert sample_relation.rank()==6
    report={'status':'PASS','scope':'Rank-three mixed CY candidates as biforms of bidegree(4,2), full stabilizer action, universal dual Segre quotient, and an open obstruction to three-generator quadratic AS3 subalgebras. Regularity is not proved.',
            'wedge_basis':['a wedge b','c wedge d','a wedge d-b wedge c'],'decomposable_conic':'x*y-z²=0','commuting_pencil':'[a+rho*c,b+rho*d]=0',
            'coefficient_matrices':[[[str(v) for v in row] for row in mat.tolist()] for mat in M],'quadrics':[str(f) for f in q],
            'cyclic_rank_certificate':rank_certificate,'biform':'sum_(i=0)^4 binomial(4,i)*s^(4-i)*t^i*(xi,eta)*M_i*(xi,eta)^T',
            'full_stabilizer':'Image of GL2(row) x GL2(column) in GL4; projectively PGL2 x PGL2, preserving the ruling determined by W.',
            'action':'Row binary-quartic substitution; column M_i -> det(L)*L*M_i*L^T. Top tensors are projective.',
            'dual_universal_relations':['ac-ca','bd-db','ad-cb','da-bc'],
            'dual_segre_quotient':'Quadratic dual is a quotient of k[u,v] Segre k<s,t>; its four-relation presentation has dimensions(n+1)*2^n.',
            'segre_dimensions':counts,
            'smooth_net_witness':{'parameters':values,'quartic':str(f),'jacobian_matrix_shape':[36,45],'row_monomials':[list(v) for v in degree7],'column_multipliers':[list(v) for v in degree4],
                                  'column_order':'f_x, then f_y, then f_z, each with the listed degree4 monomials','minor_columns':list(pivots),'prime':prime,'minor_mod_prime':int(determinant)},
            'open_obstruction':'A smooth discriminant quartic is geometrically irreducible, so no two independent U-quadrics have a common kernel. For every3-plane T, dim(W intersect Lambda²T)<=1 and dim(U intersect Sym²T)<=1. Hence dim(R intersect T²)<=2, precluding any quadratic AS3 subalgebra generated byT.',
            'limitations':['No AS-regularity claim for rank three, including the smooth-net witness.','Does not exclude other methods or more general subalgebras.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_biform_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS:15-dimensional biform kernel, full row/column covariance, dual Segre relations, smooth quartic witness and open AS3-subalgebra obstruction')


if __name__=='__main__':main()
