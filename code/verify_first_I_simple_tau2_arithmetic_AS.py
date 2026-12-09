#!/usr/bin/env python3
"""Fresh exact F9 Koszul filtration and finite-flat quadratic-dual lift data.

No search/CAS during replay. Every ideal,full graded colon,source coefficient,
quadratic presentation and Frobenius pairing is checked. The DVR/bar-complex
lifting argument is given in the accompanying proof,not inferred numerically.
"""
import argparse,hashlib,itertools,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau2_F9_seed import F9
from first_I_simple_tau2_F9_Koszul_filtration import original_tensor,apolar
from first_I_simple_tau2_actual_cubic_ranks import source_relations,field_rank
from fixed_certificate_archive import write_new_archive
DISC='research_inputs/first_I_simple_tau2_arithmetic_Koszul_seed_discovery.json.gz'
CERT='certificates/first_I_simple_tau2_arithmetic_AS.json.gz'


def parse(text):
    ctx=fmpq_mpoly_ctx.get(('x',));D=fmpq_mpoly(text,ctx).to_dict();degree=max((int(m[0])for m in D),default=0);return fmpq_poly([D.get((j,),0)for j in range(degree+1)])


def check_filtration(F,basis,NF,mu,filtration):
    dims=[len(basis[d])for d in range(5)];spaces={0:()};ideals={0:[()for d in range(5)]}
    def canonical(rows):
        if not rows:return()
        A,r,_=F.rref([list(row)for row in rows]);return tuple(tuple(row)for row in A[:r])
    def product(d,a,e,b):
        if d+e>4:return()
        return NF[d+e][basis[d][a]+basis[e][b]]
    # Verify the full finite multiplication,not only generator products.
    for d,e,f in itertools.product(range(5),repeat=3):
        if d+e+f>4:continue
        for a,b,c in itertools.product(range(dims[d]),range(dims[e]),range(dims[f])):
            left=[0]*dims[d+e+f];right=left[:]
            for j,v in enumerate(product(d,a,e,b)):
                if v:
                    for k,w in enumerate(product(d+e,j,f,c)):left[k]=F.add(left[k],F.mul(v,w))
            for j,v in enumerate(product(e,b,f,c)):
                if v:
                    for k,w in enumerate(product(d,a,e+f,j)):right[k]=F.add(right[k],F.mul(v,w))
            assert left==right
    def right(degree,index,x):
        if degree==4:return()
        out=[0]*dims[degree+1]
        for a,c in enumerate(x):
            if c:
                for j,v in enumerate(mu[degree][index][a]):out[j]=F.add(out[j],F.mul(c,v))
        return out
    def reduce(v,S):
        v=list(v)
        for row in S:
            pivot=next(i for i,c in enumerate(row)if c);c=v[pivot]
            if c:v=[F.sub(a,F.mul(c,b))for a,b in zip(v,row)]
        return v
    for item in filtration['ideals']:
        n=item['ideal'];U=tuple(tuple(row)for row in item['linear_subspace_basis']);assert canonical(U)==U and n not in spaces;spaces[n]=U
        graded=[(),U]
        for degree in[2,3,4]:graded.append(canonical([right(degree-1,j,x)for x in U for j in range(dims[degree-1])]))
        assert list(map(len,graded))==item['graded_ideal_dimensions'];ideals[n]=graded
    reports=[]
    for item in filtration['ideals']:
        n=item['ideal'];j=item['parent'];k=item['colon'];x=tuple(item['new_generator']);U=spaces[n];J=spaces[j]
        assert len(U)==len(J)+1 and canonical(list(J)+[x])==U and any(reduce(x,J))
        colon_dims=[]
        for degree in range(5):
            target_space=()if degree==4 else ideals[j][degree+1]
            images=[reduce(right(degree,i,x),target_space)for i in range(dims[degree])]
            rank=0 if degree==4 else F.rref(images)[1];dimension=dims[degree]-rank
            assert dimension==len(ideals[k][degree]);colon_dims.append(dimension)
            # Direct full-degree containment,independent of the search's
            # generated-ideal argument and early dimension tests.
            for row in ideals[k][degree]:
                value=[0]*(0 if degree==4 else dims[degree+1])
                for i,c in enumerate(row):
                    if c:
                        for a,v in enumerate(right(degree,i,x)):value[a]=F.add(value[a],F.mul(c,v))
                assert not any(reduce(value,target_space))
        reports.append({'ideal':n,'parent':j,'colon':k,'full_degrees0_through4_colon_dimensions':colon_dims,'all_graded_colon_containments_exact':True})
    radical=filtration['radical_ideal'];assert len(spaces[radical])==4
    first=filtration['ideals'][0];assert first['colon']!=0 and len(ideals[first['colon']][1])>0
    return reports


def generic_tensor(g,h,values):
    Z=fmpq_poly([]);source=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qc=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1];C=[[Z for j in range(12)]for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),source['global_kernel_numerator']):
        out=Z
        for k,text in enumerate(row):
            for m,c in fmpq_mpoly(text,qc).to_dict().items():
                e=int(m[2])+b[k]+fw[i]+fw[j];assert e%2==0;out+=c*(2**(e//2))*values[k]
        C[i][j]=out%g;C[j][i]=-C[i][j]
    F=[[Z for j in range(16)]for i in range(12)];specs=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,1),(13,1),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,2),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,2),(10,1),(0,1),(2,fmpq(1,2)),(8,fmpq(1,2)),(6,1),(9,1)]]
    for i,row in enumerate(specs):
        for j,c in row:F[i][j]=fmpq_poly([c])
    gw=[0,1,0,1]
    for i,(a,bb)in enumerate(itertools.combinations(range(4),2),6):F[i][4*a+bb]=(2**((gw[a]+gw[bb]-fw[i])//2))*h;F[i][4*bb+a]=-F[i][4*a+bb]
    FC=[[sum((F[i][a]*C[i][j]for i in range(12)if F[i][a]),Z)%g for j in range(12)]for a in range(16)]
    return [[sum((FC[a][j]*F[j][bb]for j in range(12)if F[j][bb]),Z)%g for bb in range(16)]for a in range(16)]


def compute():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));saved=archive(DISC);coordinates=saved['integral_coordinates'];reflection=archive('research_inputs/first_I_simple_tau2_sextic_reflection_discovery.json.gz');g=parse(reflection['coefficient_field_polynomial']);theta=fmpq_poly([0,1]);q=4*parse(reflection['invariant_u_polynomial']);f=fmpq_poly(coordinates['q_minpoly']);assert f.degree()==3 and len(f.factor()[1])==1
    def compose(poly,value):
        out=fmpq_poly([])
        for c in reversed(poly.coeffs()):out=(out*value+c)%g
        return out
    assert not compose(f,q)and int(f(1).numerator)%3==0 and int(f.derivative()(1).numerator)%3!=0
    A=theta**3-fmpq(141,4)*theta**2-fmpq(4527,16)*theta-fmpq(261035,256);B=-56*theta**2+fmpq(5533,32)*theta+fmpq(202483,256);gg,iv,_=B.xgcd(g);h=(-A*iv/gg[0])%g;assert not(h*h+1)%g
    base=[fmpq_poly([1]),q,(q*q)%g,h,(q*h)%g,(q*q*h)%g];assert fmpq_mat([[p[j]for p in base]for j in range(6)]).rank()==6
    fixed=archive('certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz');maps=[parse(p)%g for p in fixed['all_coordinate_polynomial_maps']];R,meta=source_relations(g,h,maps);values=[parse(s)for s in meta['all_original12_top_polynomials']]
    F=F9();special=[]
    for text,row in zip(values,coordinates['coordinates']):
        coefficients=[fmpq(c)for c in row];assert all(int(c.denominator)%3 for c in coefficients)
        assert sum((c*v for c,v in zip(coefficients,base)),fmpq_poly([]))%g==text
        a=sum(F.scalar(c)for c in coefficients[:3])%3;b=sum(F.scalar(c)for c in coefficients[3:])%3;special.append(a+3*b)
    assert special==saved['F9_seed']['top'];W=original_tensor(F,special);basis,NF,mu,checks=apolar(F,W)
    stored=saved['F9_Koszul'];assert checks==stored['quadratic_apolar_checks']
    assert {str(d):[list(w)for w in words]for d,words in basis.items()}==stored['degree_basis_words']
    assert {str(d):[[list(v)for v in row]for row in rows]for d,rows in mu.items()}==stored['right_generator_multiplication']
    # Independently multiply every original quadratic source against the
    # complete apolar projection in degrees3 and4.
    relations=[]
    for word,v in NF[2].items():
        row={word:1}
        for w,c in zip(basis[2],v):row[w]=F.sub(row.get(w,0),c)
        row={w:c for w,c in row.items()if c}
        if row:relations.append(row)
    for d in[3,4]:
        for prefix in itertools.product(range(4),repeat=d-2):
            for relation in relations:
                out=[0]*len(basis[d])
                for w,c in relation.items():
                    for j,v in enumerate(NF[d][prefix+w]):out[j]=F.add(out[j],F.mul(c,v))
                assert not any(out)
    def coefficient(M,word):return M[4*word[0]+word[1]][4*word[2]+word[3]]
    for word in itertools.product(range(4),repeat=4):assert coefficient(W,word)==F.mul(3,coefficient(W,word[-1:]+word[:-1]))
    bad=[row[:]for row in W];bad[0][0]=F.add(bad[0][0],1);assert coefficient(bad,(0,0,0,0))!=F.mul(3,coefficient(bad,(0,0,0,0)))
    colons=check_filtration(F,basis,NF,mu,stored['filtration']);assert len(colons)==11
    generic=generic_tensor(g,h,values);rank=field_rank(generic,g);assert rank==6
    flat13=[[coefficient(generic,(a,)+w)for w in itertools.product(range(4),repeat=3)]for a in range(4)];flat31=[[coefficient(generic,w+(a,))for a in range(4)]for w in itertools.product(range(4),repeat=3)];assert[field_rank(flat13,g),rank,field_rank(flat31,g)]==[4,6,4]
    for word in itertools.product(range(4),repeat=4):assert(coefficient(generic,word)-h*coefficient(generic,word[-1:]+word[:-1]))%g==0
    assert F.rref(W)[1]==6
    pins=[DISC,'code/first_I_simple_tau2_F9_seed.py','code/first_I_simple_tau2_F9_Koszul_filtration.py','certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz','certificates/first_I_simple_tau2_sextic_isomorphisms.json.gz','certificates/first_I_simple_tau2_quadratic_candidates_nonAS.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json']
    result={'status':'ALL_SIX_SIMPLE_TAU2_SEXTIC_CANDIDATES_KOSZUL_AS_REGULAR_BY_ARITHMETIC_F9_FILTRATION_LIFT',
        'number_field_model':'Q(q,i),q^3-282q^2+811q-257939=0,i^2+1=0',
        'good_unramified_prime':'(3,q-1),residue F9','all12_top_coordinates_integral_at3':True,
        'generic_original_tensor_flattening_ranks':[4,6,4],'special_quadratic_Frobenius_dimensions':[1,4,6,4,1],
        'special_full_quadratic_degree3_through5_checks':checks,'all11_full_graded_colons':colons,
        'special_full_finite_algebra_associativity_and_Frobenius_pairings_exact':True,
        'generic_and_special_actual_right_cyclic_eigenvalue':'i','actual_changed_tensor_coefficient_rejected':True,
        'DVR_lift_dependencies':['Unit flattening minors give finite free apolar Frobenius pieces.','Quadraticity throughdegree5 at residue implies quadraticity and finite freeness over the DVR by Nakayama.','For each internaldegree,the finite free bar complex has exact offdiagonal residue terms;generic ranks imply Koszul.','Koszul finite Frobenius dual of topdegree4 implies original Koszul AS4 and H=(1-t)^-4.'],
        'all_six_candidates_AS_by_field_embeddings_and_actual_reflection':True,
        'full_fixed_Punit_boundary_classification':'three isomorphism classes per scalar sign;Aut=Gm;no nontrivial unipotent lifts',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['Only the fixed firstI coefficient x=y=1,t^2=2 Punit boundary is completed.','Other simple-root coefficients,other forms/spectra and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'arithmetic AS lift source/certificate mismatch'
