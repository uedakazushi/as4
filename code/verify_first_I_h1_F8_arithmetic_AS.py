#!/usr/bin/env python3
"""All ten F8 closed parameters:separating original-order places and full AS seed.

Fresh40dim order,degree10 irreducibility at3,all four13-adic components,
actual integral original tensors and full finite13 Koszul filtration.
120s/2GiB;no unsupported primitive-basis integrality/simple-root assumption.
"""
import argparse,functools,hashlib,itertools,json,signal,time
from flint import fmpq,fmpq_poly,nmod_poly
from first_I_h1_F8_arithmetic_place import compute as place_compute
from first_I_tau_line_h1_quadratic_tensor import construct
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau3_arithmetic_Koszul_seeds import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from verify_first_I_tau_line_exception_factors_irreducible import frobenius_irreducible
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_h1_F8_arithmetic_AS.json.gz'


def compute():
    start=time.monotonic();places=place_compute();assert places['all_components_have13_place']
    signal.alarm(max(1,int(120-(time.monotonic()-start))))
    f=fmpq_poly([fmpq(c)for c in places['parameter_factor']]);B,F,T,ii,s,u,z,C,W,R=construct()
    f3=nmod_poly([int(c.numerator)*pow(int(c.denominator),-1,3)%3 for c in f.coeffs()],3)
    assert f3.degree()==10;f3*=pow(int(f3[10]),-1,3);frobenius_irreducible(f3,3)
    chi=fmpq_poly([fmpq(c)for c in places['primitive_charpoly']]);product=fmpq_poly([1])
    for record in places['records']:
        g=fmpq_poly([fmpq(c)for c in record['irreducible_field_polynomial']]);assert g.degree()==10 and int(g[10].numerator)%13
        product*=g/g.leading_coefficient()
        tau,imag,kappa=[fmpq_poly([fmpq(c)for c in q])for q in record['T_i_k_polynomial_maps']]
        assert not(tau+imag+kappa-fmpq_poly([0,1]))%g
    assert product==chi
    # Each degree10 component contains a root of the irreducible degree10 f;
    # hence it is a field,without trusting an unverified factorization label.
    @functools.lru_cache(None)
    def pf(indices):
        if not indices:return F.one
        return sum(((-1 if j%2==0 else 1)*C[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),F.zero)
    P=pf(tuple(range(6)));assert P
    assert all(not pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2))
    def base_poly(q):
        d=q.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)])
    for entry in z+[c for row in C+W for c in row]:
        for c in[entry.a,entry.b]:assert base_poly(c.den).gcd(f).degree()==0
    pn=P.norm();pnum=base_poly(pn.real*pn.real+pn.imag*pn.imag);assert pnum.gcd(f).degree()==0
    assert all(f(t)!=0 for t in[0,2,3,4])
    special={};top={};p=13
    for imag in[5,8]:
        def evbase(c):
            def ev(q):
                out=0
                for m,a in q.to_dict().items():
                    assert int(a.denominator)%p
                    out+=int(a.numerator)*pow(int(a.denominator),-1,p)*pow(3,int(m[0]),p)
                return out%p
            denominator=ev(c.den);assert denominator,'actual original coefficient is integral at the declared order prime'
            return(ev(c.real)+imag*ev(c.imag))*pow(denominator,-1,p)%p
        def ev(c):
            a,b=evbase(c.a),evbase(c.b)
            return a # k_residue=0;both coefficient denominators were checked.
        top[imag]=[ev(c)for c in z]
        for row in C:
            for c in row:ev(c)
        special[imag]=[[ev(c)for c in row]for row in W]
    coefficient=lambda tensor,word:tensor[4*word[0]+word[1]][4*word[2]+word[3]]
    # The i=5 source is the opposite of the independently verified13-seed.
    seedW=[[0]*16 for _ in range(16)]
    for word in itertools.product(range(4),repeat=4):seedW[4*word[0]+word[1]][4*word[2]+word[3]]=-coefficient(special[5],tuple(reversed(word)))%p
    old=archive('research_inputs/first_I_simple_tau3_full_discovery.json.gz')['arithmetic_degree2'];assert seedW==old['tensor']and top[5]==old['top_residues']
    F13=PrimeField(13);basis,NF,mu,checks=apolar(F13,seedW);assert checks==old['quadratic_apolar_checks']
    reports=check_filtration(F13,basis,NF,mu,old['filtration']);assert len(reports)==11
    # The i=8 source is the actual generator reflection of that same seed.
    permutation=[3,2,1,0];scales=[1,pow(3,-1,p),1,pow(3,-1,p)];changed={}
    for word in itertools.product(range(4),repeat=4):
        value=coefficient(seedW,word)
        for a in word:value=value*scales[a]%p
        changed[tuple(permutation[a]for a in word)]=value
    pivot=next(word for word in changed if coefficient(special[8],word));ratio=changed[pivot]*pow(coefficient(special[8],pivot),-1,p)%p
    assert ratio and all(changed[word]==ratio*coefficient(special[8],word)%p for word in changed)
    bad=[row[:]for row in special[8]];bad[4*pivot[0]+pivot[1]][4*pivot[2]+pivot[3]]=(coefficient(bad,pivot)+1)%p
    assert any(changed[word]!=ratio*coefficient(bad,word)%p for word in changed)
    parent=archive('certificates/first_I_h1_uniform_Koszul_open.json.gz');D65=fmpq_poly([fmpq(c)for c in parent['exception_polynomial_coefficients']]);D55,remainder=divmod(D65,f);assert not remainder and D55.degree()==55 and D55.gcd(f).degree()==0
    assert D55.gcd(D55.derivative()).degree()==0 and D55(3)!=0
    pins=['code/first_I_h1_F8_arithmetic_place.py','code/first_I_tau_line_h1_quadratic_tensor.py','code/verify_first_I_h1_Koszul_open.py','certificates/first_I_h1_uniform_Koszul_open.json.gz','certificates/first_I_h1_uniform_open_isomorphisms.json.gz','code/first_I_simple_tau2_F9_Koszul_filtration.py','code/verify_first_I_simple_tau2_arithmetic_AS.py','research_inputs/first_I_simple_tau3_full_discovery.json.gz']
    report={'status':'ALL_TEN_F8_CLOSED_PARAMETERS_KOSZUL_AS4_AND_H1_EXCEPTION_DEGREE55',
        'original_finite_order_and_all_components':places,
        'parameter_factor_irreducibility':{'prime':3,'full_degree10_Frobenius_tests_exact':True,'monic_reduction':list(map(int,f3.coeffs()))},
        'all_source_coordinate_denominators_and_P_unit_on_F8':True,
        'all_original_source_coefficients_integral_at_every_declared13_place':True,
        'primitive_root_simple_assumption':False,'primitive_basis13_integrality_assumption':False,
        'full_original_order_residue_separation_proved':True,
        'actual13_source_top_residues':{str(im):top[im]for im in[5,8]},
        'fresh_original13_seed_tensor':seedW,'full_seed_quadratic_apolar_checks':checks,'all11_full_graded_seed_colons':reports,
        'source_i5_opposite_of_seed_exact':True,'source_i8_actual_generator_reflection_all256_entries_exact':True,
        'source_i8_generator_reflection_scalar':ratio,'actual_tensor_corruption_rejected':True,
        'new_D55_coefficients':list(map(str,D55.coeffs())),'new_exception_degree':55,'remaining_allowed_coefficient_roots_bound':52,
        'all_four_h1_points_per_F8_root_and_scalar_sign_AS':True,
        'full_constructed_isomorphisms_on_D55_open':'same(T,k),k^2=T(T-4)(T-3);two classes/sign except one atT3;AutGm;no unipotents',
        'DVR_lifting_proof':'Finite integral original order and separating linear form give a prime on every field component,including ramified primes.Unit original flattening minors give a finite-free apolar algebra;full13 filtration plus Nakayama and each internal-degree bar complex prove generic Koszul AS4.',
        'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
        'limits':['All roots of the selected F8 are solved;other D55 roots,h=±i,and original-candidate exhaustiveness remain OPEN.','No fullAS4 completeness claim.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();report=compute()
    if args.generate:write_new_archive(ROOT/CERT,report)
    else:assert report==archive(CERT),'F8 arithmetic AS replay mismatch'
