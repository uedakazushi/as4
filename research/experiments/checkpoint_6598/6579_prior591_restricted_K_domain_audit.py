"""Exact closed domains for the ten-quadric proof and both PK curves."""
from pathlib import Path
import gzip,json,time
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));k,tau,_=ctx.gens();x=fmpq_poly([0,1]);F1=k*k-k*tau-2*k+1;F2=k**4-k**3*tau+2*k**3-6*k*k-k*tau+2*k+1;genericD=ctx.constant(1)
report=json.load(open('work/6553_general_K_small_quadric_integer_rows.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(report['source_functions_per_target'],report['targets'],report['all_rows_checked'])==(10,5,21)
for i in range(5):
    p=fmpq_mpoly(json.load(gzip.open('work/6553_general_K_small_quadric_integer_rows.target'+str(i)+'.literal.json.gz','rt'))['common_denominator'],ctx);assert p;genericD=genericD//genericD.gcd(p)*p
remaining=genericD;removed=[]
for f in[k,tau,k-1,k+1,tau-4,F1,F2]:
    power=0
    while remaining.total_degree()>0 and not remaining%f:remaining//=f;power+=1
    removed.append({'factor':str(f),'power':power})
assert remaining.total_degree()==0
frame=json.load(open('work/6552_general_K_small_quadric_frame.json'));assert frame['P_qhat_zero_exactly']and frame['Dq']=='k^2*tau'and frame['Dk']=='k^2 + 1/2*k'
curves=[]
for label,prefixes in [('F1',['6557_F1_PK_integer_rows','6565_F1_alternative_PK_integer_rows','6573_F1_golden_PK_integer_rows']),('F2',['6559_F2_PK_integer_rows','6566_F2_alternative_PK_integer_rows','6574_F2_golden_PK_integer_rows'])]:
    A=x if label=='F1'else x*(x*x+1);B=(x-1)**2 if label=='F1'else x**4+2*x**3-6*x*x+2*x+1;assert A.gcd(B).degree()==0
    degrees=[];g=fmpq_poly([]);checks=[]
    for prefix in prefixes:
        r=json.load(open('work/'+prefix+'.json'));assert r['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(r['source_functions_per_target'],r['targets'],r['all_rows_checked'])==(114,1,126)
        p=fmpq_mpoly(json.load(gzip.open('work/'+prefix+'.target0.literal.json.gz','rt'))['common_denominator'],ctx);d={}
        for e,c in p.to_dict().items():assert e[1:]==(0,0);d[int(e[0])]=c
        q=fmpq_poly([d.get(j,0)for j in range(max(d)+1)]);assert q;g=g.gcd(q);degrees.append(q.degree())
    # A cannot vanish anywhere on the finite coefficient curve, because
    # gcd(A,B)=1. The other factors are the stated k,tau,k±1,tau4,2k+1 units.
    known=x*(x*x-1)*(2*x+1)*B*(B-4*A)*A;rest=g;rounds=0
    while rest.degree()>0:
        q=rest.gcd(known)
        if q.degree()==0:break
        rest//=q;rounds+=1
    assert rest.degree()==0,(label,'UNCOVERED_ACTUAL_DENOMINATOR_ROOTS',str(rest))
    for builder in ['6554','6561','6570']:
        source=json.load(open('work/'+builder+'_'+label+'_PK_actual_frame.json'));assert source['parametrization_coefficient_gcd_degree']==0
        assert source['curve_tau_numerator_coefficients']==list(map(str,B.coeffs()))and source['curve_tau_denominator_coefficients']==list(map(str,A.coeffs()))
        checks.append({'builder':builder,'all_source_and_target_QQ_k_A_normalizations_recorded':True,'matrix_sha256':source['matrix_sha256']})
    curves.append({'curve':label,'A_coefficients':list(map(str,A.coeffs())),'B_coefficients':list(map(str,B.coeffs())),'A_B_coprime_exactly':True,'actual_three_D_degrees':degrees,'actual_D_gcd_coefficients':list(map(str,g.coeffs())),'remaining_bad_degree':rest.degree(),'base_unit_stripping_rounds':rounds,'source_normalizer_checks':checks})
r={'status':'PASS_FIXED_FLAT_SIX_K_NECESSARY_ALL_CLOSED_DECLARED_COEFFICIENT_BASE_GENERIC_21ROWS_AND_BOTH_CURVES_126ROWS','generic_actual_D':str(genericD),'generic_actual_D_allowed_factors':removed,'generic_remaining_factor_constant':str(remaining),'generic_qhat0_nonzero_unit':'k^2*tau','generic_P_qhat_zero':True,'curves':curves,'scope':'K necessity in the fixed explicit flat-six image with k*tau*(k^2-1)*(tau-4)*(2*k+1)unit. Original candidate flat-six containment is a separate assumption. Fresh all-source binding and real negatives are separate verified stages.','seconds':time.monotonic()-started}
Path('work/6576_all_closed_flat_six_K_domain_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
