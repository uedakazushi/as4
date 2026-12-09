#!/usr/bin/env python3
"""All30 closed roots of F1,F3,F5,F6,F7:actual finite seeds and all places.

600s whole,120s each nested arithmetic/finite seed,2GiB;no generic reverse
minor retry.No projective search over fields of order up to53^4.
"""
import argparse,functools,hashlib,itertools,json,signal,time,resource
from flint import fmpq,fmpq_poly,nmod_poly
from first_I_h1_more_arithmetic_places import compute as places_compute
from first_I_h1_finite_prime_geometry import compute as seed_compute
from first_I_tau_line_h1_quadratic_tensor import construct
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_tau_line_exception_factors_irreducible import frobenius_irreducible
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_h1_five_factors_arithmetic_AS.json.gz'


def irreducible(f,primes):
    possible=set(range(1,f.degree()));reports=[]
    for p in primes:
        assert all(int(c.denominator)%p for c in f.coeffs())
        a=nmod_poly([int(c.numerator)*pow(int(c.denominator),-1,p)%p for c in f.coeffs()],p);assert a.degree()==f.degree();a*=pow(int(a[a.degree()]),-1,p)
        unit,factors=a.factor();product=nmod_poly([int(unit)],p);degrees=[]
        for q,e in factors:frobenius_irreducible(q,p);product*=q**int(e);degrees.extend([int(q.degree())]*int(e))
        assert product==a;subset={0}
        for d in degrees:subset|={x+d for x in list(subset)}
        possible&=subset
        reports.append({'prime':p,'full_monic_factors':[[list(map(int,q.coeffs())),int(e)]for q,e in factors],'degree_pattern':degrees,'all_Frobenius_tests_and_product_exact':True})
    assert not possible,'irreducibility is not implied by these degree patterns'
    return reports


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    def nested(function,*args):
        assert time.monotonic()-start<480,'whole600 budget must leave nested120'
        result=function(*args);signal.alarm(max(1,int(600-(time.monotonic()-start))));return result
    B,F,T,ii,s,u,z,C,W,R=construct()
    @functools.lru_cache(None)
    def pf(indices):
        if not indices:return F.one
        return sum(((-1 if j%2==0 else 1)*C[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),F.zero)
    P=pf(tuple(range(6)));assert P and all(not pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2))
    def polynomial(q):
        d=q.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)])
    pn=P.norm();pnum=polynomial(pn.real*pn.real+pn.imag*pn.imag)
    def source_residue(p,imag):
        def base(c):
            def ev(q):
                value=0
                for m,a in q.to_dict().items():
                    assert int(a.denominator)%p
                    value+=int(a.numerator)*pow(int(a.denominator),-1,p)*pow(3,int(m[0]),p)
                return value%p
            den=ev(c.den);assert den;return(ev(c.real)+imag*ev(c.imag))*pow(den,-1,p)%p
        def ev(c):a,b=base(c.a),base(c.b);return a
        for c in z+[x for row in C for x in row]:ev(c)
        return[[ev(c)for c in row]for row in W]
    records=[];removed=fmpq_poly([1]);irreducibility_primes={1:[23],3:[3],5:[3],6:[23],7:[3]}
    for index,p in[(1,37),(3,193),(5,97),(6,53),(7,73)]:
        places=nested(places_compute,index,p);assert places['all_components_have_declared_prime_place']
        f=fmpq_poly([fmpq(c)for c in places['parameter_factor']]);removed*=f;irred=irreducible(f,irreducibility_primes[index]);chi=fmpq_poly([fmpq(c)for c in places['primitive_charpoly']]);product=fmpq_poly([1]);components=[]
        for component in places['records']:
            g=fmpq_poly([fmpq(c)for c in component['irreducible_field_polynomial']]);assert int(g[g.degree()].numerator)%p;product*=g/g.leading_coefficient()
            tau,imag,kappa=[fmpq_poly([fmpq(c)for c in q])for q in component['T_i_k_polynomial_maps']];assert not(tau+imag+kappa-fmpq_poly([0,1]))%g
            if g.degree()==f.degree():proof='contains a root of irreducible f of the same degree'
            else:assert index==3 and g.degree()==8;proof=irreducible(g,[3,11])
            components.append({'degree':int(g.degree()),'irreducibility_proof':proof})
        assert product==chi and pnum.gcd(f).degree()==0
        for c in z+[x for row in C+W for x in row]:
            for b in[c.a,c.b]:assert polynomial(b.den).gcd(f).degree()==0
        assert all(f(a)!=0 for a in[0,2,3,4])
        seed=nested(seed_compute,p);imag=seed['i_residue'];special=source_residue(p,imag);other=source_residue(p,(-imag)%p);assert seed['actual_original_tensor']==special
        coefficient=lambda tensor,word:tensor[4*word[0]+word[1]][4*word[2]+word[3]]
        permutation=[3,2,1,0];scales=[1,pow(3,-1,p),1,pow(3,-1,p)];changed={}
        for word in itertools.product(range(4),repeat=4):
            value=coefficient(special,word)
            for a in word:value=value*scales[a]%p
            changed[tuple(permutation[a]for a in word)]=value
        target={word:-coefficient(other,tuple(reversed(word)))%p for word in changed};pivot=next(word for word,v in target.items()if v);ratio=changed[pivot]*pow(target[pivot],-1,p)%p
        assert ratio and all(changed[word]==ratio*v%p for word,v in target.items())
        bad=dict(target);bad[pivot]=(bad[pivot]+1)%p;assert any(changed[word]!=ratio*v%p for word,v in bad.items())
        records.append({'factor_index':index,'all_original_order_places':places,'parameter_irreducibility':irred,'all_component_field_proofs':components,'full_actual_finite_Koszul_seed':seed,'opposite_i_actual_reflection_and_opposite_all256_entries_exact':True,'actual_reflection_scalar':ratio,'all_original_coefficients_integral_and_Punit':True,'actual_tensor_change_rejected':True})
    parent=archive('certificates/first_I_h1_F8_arithmetic_AS.json.gz');D55=fmpq_poly([fmpq(c)for c in parent['new_D55_coefficients']]);D25,remainder=divmod(D55,removed);assert not remainder and D25.degree()==25 and removed.degree()==30 and D25.gcd(removed).degree()==0
    assert D25.gcd(D25.derivative()).degree()==0 and D25(3)!=0
    pins=['code/finite_quadratic_field_tower.py','code/first_I_h1_finite_prime_geometry.py','code/first_I_h1_more_arithmetic_places.py','code/first_I_tau_line_h1_quadratic_tensor.py','code/first_I_simple_tau2_F9_Koszul_filtration.py','code/verify_first_I_simple_tau2_arithmetic_AS.py','certificates/first_I_h1_F8_arithmetic_AS.json.gz','certificates/first_I_h1_uniform_Koszul_open.json.gz','certificates/first_I_h1_uniform_open_isomorphisms.json.gz']
    report={'status':'ALL30_FIVE_FACTOR_H1_CLOSED_FIBERS_KOSZUL_AS4_AND_EXCEPTION_DEGREE25',
        'all_five_factor_proofs':records,'removed_coefficient_roots':30,'remaining_allowed_coefficient_roots_bound':22,
        'new_D25_coefficients':list(map(str,D25.coeffs())),'removed_factor_coefficients':list(map(str,removed.coeffs())),
        'full_constructed_isomorphisms_on_D25_open':'same(T,k),k^2=T(T-4)(T-3);two classes/sign except one atT3;AutGm;no unipotents',
        'finite_seed_descent':'Full finite field filtration proves Koszul after the declared finite extension;faithful flat field descent gives the original Fp seed,then all residue extensions.',
        'DVR_lifting_proof':'Apply the original-order separation lemma and degreewise finite-free apolar/bar proof from revision90 to every proved field component.',
        'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
        'limits':['The remaining factors are F2(degree4),F4(degree6),F9(degree12),besides0,2,4.','Original-candidate exhaustiveness,h=±i,other forms and fullAS4 remain OPEN.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();report=compute()
    if args.generate:write_new_archive(ROOT/CERT,report)
    else:assert report==archive(CERT),'five-factor h1 arithmetic replay mismatch'
