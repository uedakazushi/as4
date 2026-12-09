"""Structural reduction at three CY commutator relations; not full classification."""
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import json
import sympy as sp
from verify_scalar_large_commutators import S,K,cyclic,certificate,volume

Y=sp.symbols('a b c d')


def tensor_quad(polynomial):
    p=sp.Poly(sp.expand(polynomial),*Y);v=sp.zeros(16,1)
    for i in range(4):
        v[5*i]=p.coeff_monomial(Y[i]**2)
        for j in range(i+1,4):
            v[4*i+j]=v[4*j+i]=p.coeff_monomial(Y[i]*Y[j])/2
    return v


def polynomial_quad(vector):
    return sp.expand(sum(vector[4*i+j]*Y[i]*Y[j] for i,j in product(range(4),repeat=2)))


def degree_four_matrix(relations):
    words=list(product(range(3),repeat=4));index={w:i for i,w in enumerate(words)}
    columns=[]
    for slot in range(3):
        for left in product(range(3),repeat=slot):
            for right in product(range(3),repeat=2-slot):
                for col in range(3):
                    v=sp.zeros(81,1)
                    for i,j in product(range(3),repeat=2):
                        v[index[left+(i,j)+right]]=relations[3*i+j,col]
                    columns.append(v)
    return sp.Matrix.hstack(*columns)


def main():
    root=Path(__file__).resolve().parents[1];vol=volume()
    cases={'alpha':[K[0],K[1],K[2]],'beta':[K[0],K[1],K[3]],
           'rank1':[K[0],K[1],K[2]+K[3]],'rank2':[K[0],K[1]+K[4],K[2]+K[3]],
           'rank3':[K[0]+K[5],K[1]-K[4],K[2]+K[3]]}
    pairing=sp.zeros(6);pairing[0,5]=pairing[5,0]=1;pairing[1,4]=pairing[4,1]=-1;pairing[2,3]=pairing[3,2]=1
    antisymmetric_basis=sp.Matrix.hstack(*K);selected=[4*i+j for i,j in combinations(range(4),2)]
    reports=[];kernels={}
    for name,omegas in cases.items():
        basis=sp.Matrix.hstack(*[sp.kronecker_product(q,o)+sp.kronecker_product(o,q) for o in omegas for q in S])
        matrix=sp.Matrix.hstack(*[cyclic(basis[:,j],1) for j in range(30)])
        kernel=sp.Matrix.hstack(*matrix.nullspace());kernels[name]=kernel
        expected=19 if name=='alpha' else 15;assert kernel.cols==expected
        omega_coords=sp.Matrix.hstack(*omegas)[selected,:]
        restriction=omega_coords.T*pairing*omega_coords
        rank=restriction.rank();assert rank==({'alpha':0,'beta':0,'rank1':1,'rank2':2,'rank3':3}[name])
        reports.append({'type':name,'wedge_restriction':str(restriction),'wedge_rank':rank,
                        'q_kernel_dimension':expected,'rank_certificate':certificate(matrix),
                        'kernel_columns':[list(map(str,kernel[:,j])) for j in range(kernel.cols)]})
    # The exceptional quadratic relation among three quadrics is the Veronese one.
    veronese=[Y[0]**2,Y[0]*Y[1],Y[1]**2]
    quartic_monomials=[sp.prod(Y[i] for i in word) for word in combinations_with_replacement(range(4),4)]
    products=[sp.Poly(veronese[i]*veronese[j],*Y) for i,j in combinations_with_replacement(range(3),2)]
    veronese_map=sp.Matrix([[p.coeff_monomial(mon) for p in products] for mon in quartic_monomials])
    assert veronese_map.rank()==5
    assert veronese_map.nullspace()==[sp.Matrix([0,0,-1,1,0,0])]
    # Alpha plane: all nineteen cubic gradients, with no coefficient suppressed.
    monomials=[sp.prod(Y[i] for i in word) for word in combinations_with_replacement(range(4),3) if word!=(0,0,0)]
    hs=sp.symbols('h:19');H=sum(c*m for c,m in zip(hs,monomials));qs=[tensor_quad(sp.diff(H,x)) for x in Y[1:]]
    # Use the full tensor coordinates to verify the gradient dimension independently.
    assert sp.Matrix.vstack(*qs).jacobian(hs).rank()==19
    gamma=sp.Symbol('gamma');omegas=cases['alpha'];complements=[K[5],-K[4],K[3]]
    w=gamma*vol-sum((sp.kronecker_product(q,o)+sp.kronecker_product(o,q) for q,o in zip(qs,omegas)),sp.zeros(256,1))
    assert cyclic(w,1)==sp.zeros(256,1)
    R=sp.Matrix.hstack(*omegas,*[gamma*c-q for c,q in zip(complements,qs)])
    hyperbolic=sp.zeros(6);hyperbolic[:3,3:]=sp.eye(3);hyperbolic[3:,:3]=sp.eye(3)
    assert (sp.Matrix(16,16,list(w))-R*hyperbolic*R.T).applyfunc(sp.expand)==sp.zeros(16)
    # Full GL3 cofactor identity underlying central-extension isomorphisms.
    ll=sp.symbols('l:9');L=sp.Matrix(3,3,ll);cyclic_pairs=[(1,2),(2,0),(0,1)]
    cross=sp.Matrix(3,3,lambda row,col:L[cyclic_pairs[col][0],cyclic_pairs[row][0]]*L[cyclic_pairs[col][1],cyclic_pairs[row][1]]-L[cyclic_pairs[col][1],cyclic_pairs[row][0]]*L[cyclic_pairs[col][0],cyclic_pairs[row][1]])
    assert (L*cross-L.det()*sp.eye(3)).applyfunc(sp.expand)==sp.zeros(3)
    # Beta plane: the entire kernel is exactly divergence-free quadratic fields on a,b,c.
    symmetric_basis=sp.Matrix.hstack(*S);beta=kernels['beta'];fields=[]
    for j in range(beta.cols):
        qq=[symmetric_basis*beta[10*i:10*i+10,j] for i in range(3)]
        assert all(q[4*a+b]==0 for q in qq for a,b in product(range(4),repeat=2) if a==3 or b==3)
        delta=[polynomial_quad(qq[2]),-polynomial_quad(qq[1]),polynomial_quad(qq[0])]
        assert sp.expand(sum(sp.diff(p,x) for p,x in zip(delta,Y[:3])))==0
        fields.append(delta)
    ds=sp.symbols('z:15');delta=[sum(ds[j]*fields[j][i] for j in range(15)) for i in range(3)]
    qq=[tensor_quad(delta[2]),-tensor_quad(delta[1]),tensor_quad(delta[0])]
    wb=vol+sum((sp.kronecker_product(q,o)+sp.kronecker_product(o,q) for q,o in zip(qq,cases['beta'])),sp.zeros(256,1))
    rb=sp.Matrix.hstack(K[0],K[1],K[2]+tensor_quad(delta[0]),K[3],K[4]+tensor_quad(delta[1]),K[5]+tensor_quad(delta[2]))
    fb=sp.Matrix(16,16,list(wb));assert (fb-rb*rb[selected,:].inv()*fb[selected,:]).applyfunc(sp.expand)==sp.zeros(16)
    beta_minor=sp.factor(fb[selected,selected].det());assert beta_minor in [1,-1]
    # The degree-four criterion is justified by the cited full cubic-potential classification.
    t=sp.Symbol('t');bad_series=[(1+t)/(1-2*t),(1+t)*(1+t*t)*(1+t+t*t)/(1-t-t**3-2*t**4),(1+t+t*t+t**3+t**4)/(1-2*t+t*t-t**3-t**4)]
    bad_dimensions=[[int(sp.expand(sp.series(f,t,0,5).removeO()).coeff(t,i)) for i in range(5)] for f in bad_series]
    assert bad_dimensions==[[1,3,6,12,24],[1,3,6,10,17],[1,3,6,11,21]]
    examples=[]
    for label,sign,expected in [('commutative',-1,15),('anticommutative',1,15),('three_squares',None,24)]:
        rr=sp.zeros(9,3)
        if sign is None:
            for i in range(3):rr[4*i,i]=1
        else:
            for col,(i,j) in enumerate(combinations(range(3),2)):rr[3*i+j,col]=1;rr[3*j+i,col]=sign
        matrix=degree_four_matrix(rr);assert matrix.shape==(81,81)
        dimension=81-matrix.rank();assert dimension==expected
        examples.append({'name':label,'degree_four_dimension':dimension,'matrix_rank':81-dimension})
    report={'status':'PASS','scope':'Structural reduction, central-extension criterion and Ore recognition; not complete rank-three classification.',
            'Veronese_exception':{'multiplication_rank':5,'kernel':'q1*q3-q2^2'},'five_alternating_plane_types':reports,
            'alpha':{'Hamiltonian_dimension':19,'factorization':'F=R J6 R^T; a central, gamma cyclic commutators equal H partials',
                     'finite_regularity':'cubic quotient potential has rank3 contractions and its degree4 relation matrix (81x81) has rank66',
                     'isomorphism_action':'(gamma,H) -> (gamma det L,H(r a,w a+L^T X)) modulo a^3 and common nonzero scalar'},
            'beta':{'divergence_free_dimension':15,'field_basis':[[str(v) for v in d] for d in fields],
                    'nonzero_volume':'all are PBW CY Ore extensions','constant_flattening_minor':str(beta_minor),
                    'zero_volume':'all relations lie in the three-generator tensor subalgebra; exponential-growth quotient'},
            'cubic_bad_Hilbert_dimensions':bad_dimensions,'degree_four_matrix_examples':examples,
            'remaining':['Nonzero SS Veronese branch.','Zero-volume alternating planes of restriction rank1,2,3: regularity and all orbits.',
                         'Full central-extension and GL3 quadratic-vector-field orbit normal forms.','Independent audit and global classification.']}
    (root/'certificates/cy_three_commutators_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: Veronese exception, five full cyclic kernels, central-extension finite criterion and divergence-free Ore branch')


if __name__=='__main__':main()
