#!/usr/bin/env python3
"""All18 roots of F4/F9 by T1 finite seeds and separating original places.

600s whole,120s each nested stage,2GiB.All sources regenerated;unit-value
irreducibility uses every finite factor subset and every integer leading
divisor,not an inference of rational factors from finite degree patterns.
"""
import argparse,functools,hashlib,itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_poly,nmod_poly
from first_I_h1_tau1_arithmetic_places import compute as places_compute
from first_I_h1_tau1_finite_prime_geometry import compute as seed_compute
from first_I_tau_line_h1_quadratic_tensor import construct
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_tau_line_exception_factors_irreducible import frobenius_irreducible
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_h1_F4_F9_arithmetic_AS.json.gz'


def unit_value_irreducible(f):
    zz=f.numer();coeff=list(map(int,zz.coeffs()));assert math.gcd(*coeff)==1 and zz(3)==1
    L=int(zz.leading_coefficient());assert L in[4,16];leads=[a*sgn for a in range(1,L+1)if L%a==0 for sgn in[1,-1]];p=1019
    a=nmod_poly(coeff,p);assert a.degree()==f.degree();a*=pow(int(a[a.degree()]),-1,p);unit,factors=a.factor();product=nmod_poly([int(unit)],p)
    for q,e in factors:frobenius_irreducible(q,p);product*=q**int(e)
    assert product==a;tested=[]
    for exponents in itertools.product(*(range(int(e)+1)for q,e in factors)):
        h=nmod_poly([1],p)
        for j,(q,e)in zip(exponents,factors):h*=q**j
        if not(1<=h.degree()<=f.degree()//2):continue
        assert all(lead*int(h(3))%p!=1 for lead in leads),'unit-value criterion has not excluded a rational factor'
        tested.append({'factor_exponents':list(exponents),'degree':int(h.degree()),'value_at3':int(h(3))})
    return {'primitive_integer_coefficients':coeff,'integer_unit_value_at3':1,'all_signed_leading_divisors':leads,'prime':p,'full_monic_factors':[[list(map(int,q.coeffs())),int(e)]for q,e in factors],'every_proper_degree_monic_divisor_tested':tested,'all_Frobenius_tests_product_and_unit_value_exclusions_exact':True}


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    def nested(function,*args):
        assert time.monotonic()-start<480
        result=function(*args);signal.alarm(max(1,int(600-(time.monotonic()-start))));return result
    B,F,T,ii,s,u,z,C,W,R=construct()
    @functools.lru_cache(None)
    def pf(indices):
        if not indices:return F.one
        return sum(((-1 if j%2==0 else 1)*C[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),F.zero)
    P=pf(tuple(range(6)));assert P and all(not pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2))
    def poly(q):
        d=q.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)])
    pn=P.norm();pnum=poly(pn.real*pn.real+pn.imag*pn.imag)
    def source_residue(p,imag,kappa):
        def base(c):
            def ev(q):
                value=0
                for m,a in q.to_dict().items():assert int(a.denominator)%p;value+=int(a.numerator)*pow(int(a.denominator),-1,p)
                return value%p # T_residue=1.
            den=ev(c.den);assert den;return(ev(c.real)+imag*ev(c.imag))*pow(den,-1,p)%p
        def ev(c):return(base(c.a)+kappa*base(c.b))%p
        for c in z+[x for row in C for x in row]:ev(c)
        return[[ev(c)for c in row]for row in W]
    records=[];removed=fmpq_poly([1])
    for index,p,ci in[(4,769,1),(9,241,2)]:
        places=nested(places_compute,index,p,ci,1);assert places['all_components_have_declared_prime_place']
        f=fmpq_poly([fmpq(c)for c in places['parameter_factor']]);removed*=f;irred=unit_value_irreducible(f);chi=fmpq_poly([fmpq(c)for c in places['primitive_charpoly']]);product=fmpq_poly([1])
        for component in places['records']:
            g=fmpq_poly([fmpq(c)for c in component['irreducible_field_polynomial']]);assert g.degree()==f.degree()and int(g[g.degree()].numerator)%p;product*=g/g.leading_coefficient()
            tau,imag,kappa=[fmpq_poly([fmpq(c)for c in q])for q in component['T_i_k_polynomial_maps']];assert not(tau+ci*imag+kappa-fmpq_poly([0,1]))%g
        assert product==chi and pnum.gcd(f).degree()==0
        for c in z+[x for row in C+W for x in row]:
            for b in[c.a,c.b]:assert poly(b.den).gcd(f).degree()==0
        assert all(f(a)!=0 for a in[0,2,3,4]);seeds=[]
        roots=[x for x in range(p)if x*x%p==6];assert len(roots)==2
        for kappa in roots:
            seed=nested(seed_compute,p,kappa);imag=seed['i_residue'];special=source_residue(p,imag,kappa);other=source_residue(p,(-imag)%p,kappa);assert seed['actual_original_tensor']==special
            coefficient=lambda tensor,word:tensor[4*word[0]+word[1]][4*word[2]+word[3]]
            changed={tuple(3-a for a in word):coefficient(special,word)for word in itertools.product(range(4),repeat=4)}
            target={word:-coefficient(other,tuple(reversed(word)))%p for word in changed};pivot=next(word for word,v in target.items()if v);ratio=changed[pivot]*pow(target[pivot],-1,p)%p
            assert ratio and all(changed[word]==ratio*v%p for word,v in target.items())
            bad=dict(target);bad[pivot]=(bad[pivot]+1)%p;assert any(changed[word]!=ratio*v%p for word,v in bad.items())
            seeds.append({'k_residue':kappa,'full_actual_finite_Koszul_seed':seed,'both_i_residues_by_all256_actual_reflection_opposite_entries':True,'actual_reflection_scalar':ratio,'actual_tensor_corruption_rejected':True})
        records.append({'factor_index':index,'all_original_order_places':places,'parameter_irreducibility':irred,'all_four_components_are_fields_by_equal_degree':True,'both_k_finite_seeds':seeds,'all_original_coefficients_integral_and_Punit':True})
    parent=archive('certificates/first_I_h1_five_factors_arithmetic_AS.json.gz');D25=fmpq_poly([fmpq(c)for c in parent['new_D25_coefficients']]);D7,remainder=divmod(D25,removed);assert not remainder and D7.degree()==7 and removed.degree()==18 and D7.gcd(removed).degree()==0
    assert D7.gcd(D7.derivative()).degree()==0 and D7(3)!=0
    pins=['code/first_I_h1_tau1_arithmetic_places.py','code/first_I_h1_tau1_finite_prime_geometry.py','code/finite_quadratic_field_tower.py','code/first_I_tau_line_h1_quadratic_tensor.py','code/first_I_simple_tau2_F9_Koszul_filtration.py','code/verify_first_I_simple_tau2_arithmetic_AS.py','certificates/first_I_h1_five_factors_arithmetic_AS.json.gz','certificates/first_I_h1_uniform_Koszul_open.json.gz','certificates/first_I_h1_uniform_open_isomorphisms.json.gz']
    report={'status':'ALL18_F4_F9_H1_CLOSED_FIBERS_KOSZUL_AS4_AND_EXCEPTION_DEGREE7',
        'all_two_factor_proofs':records,'removed_coefficient_roots':18,'remaining_allowed_coefficient_roots_bound':4,'new_D7_coefficients':list(map(str,D7.coeffs())),'removed_factor_coefficients':list(map(str,removed.coeffs())),
        'full_constructed_isomorphisms_on_D7_open':'same(T,k),k^2=T(T-4)(T-3);two classes/sign except one atT3;AutGm;no unipotents',
        'DVR_and_finite_field_descent_proof':'Original-order separation and finite-free degreewise bar lemma of revision90;faithful flat descent of every full finite geometric seed.',
        'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
        'limits':['Only the four roots of F2,the original coordinate pole,remain besides0,2,4.','Original-candidate exhaustiveness,h=±i,other forms and fullAS4 remain OPEN.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();report=compute()
    if args.generate:write_new_archive(ROOT/CERT,report)
    else:assert report==archive(CERT),'F4/F9 closed arithmetic replay mismatch'
