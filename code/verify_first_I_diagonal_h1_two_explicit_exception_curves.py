"""Global h1 all-closed AS outside two explicit curves,all52 atlas points.

Fresh alternative source charts,all24 scalar norm factorizations,positive
number-field Bezout fibers,and all third-chart unit norms.No fullAS4 claim.
600s/2GiB,120s stages;all retained coordinate/scalar caps unchanged.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_diagonal_h1_chart1_indexed_closed_Koszul_open import compute as chart1
from first_I_diagonal_h1_chart2_a3_rank_indexed_closed_Koszul_open import compute as chart2
from first_I_diagonal_h1_global_scalar_norm_factors_probe import run as norm_factors
from first_I_diagonal_h1_chart01_exception_fields import compute as exception_fields
from first_I_diagonal_h1_exception_norms_memoized import compute as exception_norms
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
OLD='certificates/first_I_diagonal_h1_indexed_closed_Koszul_open.json.gz'
CERT='certificates/first_I_diagonal_h1_two_explicit_exception_curves.json.gz'


def stable(x):
    if isinstance(x,dict):return{k:stable(v)for k,v in x.items()if k!='seconds'}
    if isinstance(x,list):return[stable(v)for v in x]
    return x


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=chart1();b=chart2();p1='work/first_I_diagonal_h1_fresh_chart1_for_global_theorem.json';(ROOT/p1).write_text(json.dumps(a,indent=2)+'\n');r0=norm_factors(OLD,'first_I_diagonal_h1_fresh_global_norms0.json');r1=norm_factors(p1,'first_I_diagonal_h1_fresh_global_norms1.json');f=exception_fields(r0,r1);ns=exception_norms(f,b);assert len(ns)==3 and sum(x['n_degree']for x in ns)*2==52
    for q in ns:assert q['all_units_nonzero']and all(p.get('nonzero',True)for p in q['all_final_coordinate_pole_norms'])
    B=fmpq_mpoly_ctx.get(('n','t'));n,t=B.gens();T=t*t;L=n+1-T;G=-T*T+(2*n*n-6*n+8)*T-9*n*n+30*n-25;A=n+T-7;Q=(n-3)**2+T*(T-4);R=2*n*n*T-9*n*n-4*n*T**3+42*n*T*T-146*n*T+174*n-4*T**4+60*T**3-343*T*T+876*T-841
    def polynomial(lit):return B.from_dict({tuple(m):fmpq(c)for m,c in lit})
    def key(p):return str(p/p.leading_coefficient())
    base=t*(n+1)*(n-3)*(T-4)*L*G*A;base_factors={key(p)for p,e in base.factor()[1]};summaries=[]
    for rr,source in[(r0,archive(OLD)),(r1,a)]:
        factors={}
        for record in rr['records']:
            for name in['QQ_norm_numerator_factors','denominator_factors']:
                for ff in record[name]:p=polynomial(ff['polynomial']);factors[key(p)]=p/p.leading_coefficient()
        for lit in source['all_regular_coordinate_denominator_polynomials']:
            p=polynomial(lit);unit,ff=p.factor();product=B.constant(unit)
            for q,e in ff:product*=q**int(e);factors[key(q)]=q/q.leading_coefficient()
            assert product==p
        extra=[p for k,p in factors.items()if k not in base_factors];assert len(extra)==3 and key(Q)in factors and key(R)in factors;E=next(p for p in extra if key(p)not in[key(Q),key(R)]);summaries.append({'extra_factor':[[list(map(int,m)),str(c)]for m,c in sorted(E.to_dict().items())],'all_unit_norms_and_final_poles_supported_on_base_and_E_Q_R':True,'extra_bidegree':list(map(int,E.degrees()))})
    assert [q['extra_bidegree']for q in summaries]==[[4,16],[4,6]]
    pins=[OLD,'code/first_I_diagonal_h1_chart1_direct_nil_planes.py','code/first_I_diagonal_h1_chart1_two_pairings.py','code/first_I_diagonal_h1_chart1_indexed_closed_Koszul_open.py','code/first_I_diagonal_h1_chart2_direct_nil_planes.py','code/first_I_diagonal_h1_chart2_small_two_pairings.py','code/first_I_diagonal_h1_chart2_a3_rank_indexed_closed_Koszul_open.py','code/first_I_diagonal_h1_global_scalar_norm_factors_probe.py','code/first_I_diagonal_h1_chart01_exception_fields.py','code/first_I_diagonal_h1_exception_norms_memoized.py','certificates/first_I_diagonal_h1_Aline_zero_all_closed_AS.json.gz','certificates/first_I_diagonal_h1_D1_zero_all_closed_AS.json.gz'];out={'status':'ALL_CLOSED_H1_PUNIT_AS_OUTSIDE_TWO_EXPLICIT_CURVES_AND_ALL52_AUXILIARY_EXCEPTIONS_RESOLVED','domain':'t(n+1)(n-3)(T-4)L*G!=0,T=t^2','Q':[[list(map(int,m)),str(c)]for m,c in sorted(Q.to_dict().items())],'R':[[list(map(int,m)),str(c)]for m,c in sorted(R.to_dict().items())],'all_closed_conclusion':'If Q*R!=0,all geometric points of the h1 flat length4 cover are KoszulAS4,on both Nakayama signs.No first-discriminant/M/H unit assumption.','old_source_dependency':'Original110 all kernel/pairing identities retained as fixed proof dependency,not freshly rerun here.','fresh_source_chart1':a,'fresh_source_chart2_coordinate3_minor':b,'both_exact_expanded_norm_factorizations':[r0,r1],'both_supports':summaries,'all_auxiliary_finite_intersection_fields':f,'all52_exact_third_chart_scalar_norm_certificates':ns,'removal_of_old_extra_base_conditions':'Finite-free coefficient modules suffice even when first discriminant=0;Punit for h1 needs only(T-4)L*G,not the other marked-root M/H factors.','Aline_zero_divisor_removed_by_entire_closed112_theorem':True,'remaining_support':'Only Q=0 or R=0 inside the Punit domain;the solved Aline and first-discriminant curve points are also retained.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This is the h1 constructed-cover AS theorem,not unconditional original-candidate exhaustion over the entire diagonal.','The two explicit curve complements,other marked roots/source opens,other forms and fullAS4remainOPEN.']};signal.alarm(0);print('PASS global h1 all-closed AS outside two explicit curves;all52 closed atlas exceptions resolved','seconds',time.monotonic()-start,flush=True);return stable(json.loads(json.dumps(out)))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'global h1 two-explicit-curve proof replay mismatch'
