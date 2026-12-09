#!/usr/bin/env python3
"""Fresh original relation/frame proof:quadratic two-point component NON-AS.

Exact A4 dimensions37/35 over all four field/sign records. No native CAS;
the degree3-border presentation includes every original quartic relation.
"""
import argparse,hashlib,itertools,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau2_actual_cubic_ranks import source_relations,field_rank
from first_I_simple_tau2_actual_quartic_border import calculate
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_simple_tau2_quadratic_candidates_nonAS.json.gz'
SOURCE='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'


def parse(text,d):
    ctx=fmpq_mpoly_ctx.get(('x',));D=fmpq_mpoly(text,ctx).to_dict();return fmpq_poly([D.get((j,),0)for j in range(d)])


def direct_original_check(g,h,R,meta):
    Z=fmpq_poly([]);O=fmpq_poly([1]);zero=(Z,Z);one=(O,Z)
    def add(a,b):return((a[0]+b[0])%g,(a[1]+b[1])%g)
    def mul(a,b):return((a[0]*b[0]+2*a[1]*b[1])%g,(a[0]*b[1]+a[1]*b[0])%g)
    def tp(e):return(fmpq_poly([2**(e//2)]),Z)if e%2==0 else(Z,fmpq_poly([2**(e//2)]))
    values=[parse(q,g.degree())for q in meta['all_original12_top_polynomials']];raw=archive(SOURCE);qc=fmpq_mpoly_ctx.get(('x','y','t'));weights=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1]
    def original_coefficient(text,l):
        result=zero
        for m,c in fmpq_mpoly(text,qc).to_dict().items():result=add(result,mul((c*values[l],Z),tp(int(m[2])+weights[l])))
        return result
    C=[[zero for j in range(12)]for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),raw['global_kernel_numerator']):
        c=zero
        for l,text in enumerate(row):c=add(c,original_coefficient(text,l))
        C[i][j]=c;C[j][i]=(-c[0],-c[1])
    F=[[zero for j in range(16)]for i in range(12)]
    halves=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,fmpq(1,2)),(13,fmpq(1,2)),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,1),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,1),(10,1),(0,1),(2,fmpq(1,2)),(8,fmpq(1,2))]]
    for i,row in enumerate(halves):
        for j,c in row:F[i][j]=(fmpq_poly([c]),Z)
    F[5][6]=F[5][9]=(Z,fmpq_poly([fmpq(1,2)]))
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):F[i][4*a+b]=(h,Z);F[i][4*b+a]=(-h,Z)
    gw=[0,1,0,1]
    for i in range(12):
        for j in range(16):F[i][j]=mul(F[i][j],tp(gw[j//4]+gw[j%4]))
    for j in range(6):
        for word in range(16):
            value=zero
            for i in range(12):value=add(value,mul(F[i][word],C[i][j]))
            value=mul(value,tp(fw[j]));assert not value[1]and value[0]==R[j][word]
    bad=[row[:]for row in R];bad[0][0]+=1;assert bad!=R
    L=zero
    for l,text in enumerate(raw['linear_rows'][1]):L=add(L,original_coefficient(text,l))
    return {'all96_original_relation_coefficients_exact':True,'original_t_square_root_eliminated_by_actual_generator_change':True,'original_L1_even_odd':[str(q)for q in L],'original_L1_is_zero':not any(L),'actual_relation_coefficient_change_rejected':True}


def compute():
    begin=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    fixed=archive('certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz');maps=[parse(q,8)for q in fixed['all_coordinate_polynomial_maps']]
    fields=[fmpq_poly([2,2,1]),fmpq_poly([54569318257,27869994632,3055631712,-47767296,124934144,-2310144,32768])/32768];theta=fmpq_poly([0,1]);records=[]
    for g in fields:
        if g.degree()==2:h=(theta+1)%g
        else:
            A=theta**3-fmpq(141,4)*theta**2-fmpq(4527,16)*theta-fmpq(261035,256);B=-56*theta**2+fmpq(5533,32)*theta+fmpq(202483,256)
            assert (A*A+B*B)*32768==g*32768
            gcd,inverse,_=B.xgcd(g);assert gcd.degree()==0;h=(-A*inverse/gcd[0])%g
        assert not(h*h+1)%g
        for sign in[1,-1]:
            signal.alarm(120);R,meta=source_relations(g,sign*h,[q%g for q in maps]);original=direct_original_check(g,sign*h,R,meta);r2=field_rank(R,g);assert r2==6
            ranks=calculate(g,R);expected=37 if g.degree()==2 else 35
            assert ranks['A4_dimension']==expected and original['original_L1_is_zero']==(g.degree()==6)
            records.append({'field_degree':g.degree(),'i_sign_relative_to_h':sign,'geometric_candidates_with_fixed_i':g.degree()//2,'relation_rank':r2,'original_check':original,'ranks':ranks,'AS_status':'EXCLUDED_BY_ACTUAL_A4_DIMENSION37'if g.degree()==2 else'AS_SUFFICIENCY_OPEN'})
    assert sum(q['geometric_candidates_with_fixed_i']for q in records)==8
    pins=[SOURCE,'certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz','code/first_I_simple_tau2_actual_cubic_ranks.py','code/first_I_simple_tau2_actual_quartic_border.py','research_inputs/first_I_simple_tau2_actual_quartic_border_discovery.json.gz']
    result={'status':'QUADRATIC_TWO_CANDIDATES_NONAS_AND_ORIGINAL_L1_NECESSARY_FOR_ALL_FIXED_TAU2_AS',
        'scope':'x=y=1,t^2=2,originalrank6/Punit,both scalar signs/all square roots',
        'all_four_field_sign_records':records,'excluded_geometric_candidates':2,'remaining_possible_AS_candidates':6,
        'original_L1_necessary_for_actual_AS':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['The six sextic candidates have A3dimension20 and A4dimension35;AS sufficiency is still OPEN.','No assumption of domain,noetherian or globalPBW is used.','Other simple-root coefficients and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'quadratic-candidate NONAS replay mismatch'
