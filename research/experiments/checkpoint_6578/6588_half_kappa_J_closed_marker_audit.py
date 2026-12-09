"""Close the coordinate exception k=-1/2 using global J, not normalized K."""
from pathlib import Path
import gzip,json,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau'));k,tau=pc.gens();old=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));V=list(old.gens()[:6]);kk,tt=old.gens()[6:];generic=json.load(open('work/6552_general_K_small_quadric_frame.json'));Kt=fmpq_mpoly(generic['Ktilde'],old);markers=json.load(open('work/5907_six_free_marker_tests.json'));M=[fmpq_mpoly(s,old)for s in markers['marker_linears']]
assert 8*kk*Kt==3*kk*kk*M[0]+M[1]-2*M[2]
coeff=[pc.constant(0)]*6
for e,c in Kt.to_dict().items():assert sum(e[:6])==1;j=next(i for i in range(6)if e[i]);coeff[j]+=pc.from_dict({e[-2:]:c})
assert coeff[5]==k # J=Kt/k is monic in v5 on the ENTIRE base.
half=json.load(open('work/6580_half_kappa_J_five_model.json'));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('tau',));W=list(ctx.gens()[:5]);t=ctx.gen(5);images=[fmpq_mpoly(s,ctx)for s in half['six_images']];assert images[:5]==W
assert not Kt.compose(*(images+[ctx.constant(fmpq(-1,2)),t]))
model=json.load(open('work/5906_conditional_six_free_model.json'));raw=model['quadrics']+model['Phi33']+[model['P']]+markers['marker_linears'];normalized=half['quadrics']+half['Phi33']+[half['P']]+half['marker_linears'];checks=[]
for i,(s,norm,unit)in enumerate(zip(raw,normalized,half['all_source_and_marker_normalizations_only_QQ_tau_units'])):
    p=fmpq_mpoly(s,old).compose(*(images+[ctx.constant(fmpq(-1,2)),t]));q=fmpq_mpoly(norm,ctx)
    if unit.get('zero_source_not_divided'):assert not p and not q;continue
    scale=fmpq(unit['QQscale']);shift=unit['tau_power_divided'];assert scale and shift>=0;assert q*t**shift==p*scale;checks.append({'index':i,'QQscale':str(scale),'tau_unit_power':shift})
assert fmpq_mpoly(half['P'],ctx)
uc=fmpq_mpoly_ctx.get(('k','tau','unused'));x=fmpq_poly([0,1]);ds=[]
for prefix in ['6585_half_marker_integer_rows','6586_half_marker_integer_rows']:
    r=json.load(open('work/'+prefix+'.json'));assert r['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(r['source_functions_per_target'],r['targets'],r['all_rows_checked'])==(59,2,70)
    D=fmpq_poly([1])
    for target in range(2):
        p=fmpq_mpoly(json.load(gzip.open('work/'+prefix+'.target'+str(target)+'.literal.json.gz','rt'))['common_denominator'],uc);d={}
        for e,c in p.to_dict().items():assert e[1:]==(0,0);d[int(e[0])]=c
        q=fmpq_poly([d.get(i,0)for i in range(max(d)+1)]);assert q;D=D//D.gcd(q)*q
    ds.append(D)
g=ds[0].gcd(ds[1]);g/=g.leading_coefficient();assert g==x*(x-4)**2
plane=json.load(open('work/6539_general_closed_marker_plane_audit.json'));assert plane['marker_rank3_minor']=='-192*k^3'and plane['G9_Pi9_equals_k_Pi_all36components']and plane['G6_Pi6_equals_k_Pi9_all27components']and plane['markers_Pi6_zero_all9components']
r={'status':'PASS_KAPPA_MINUS_HALF_ALL_CLOSED_TAU_UNIT_TAU_NOT4_FLAT_SIX_CANDIDATES_IN_ORIGINAL_AS_EXCLUDED_PLANE','global_polynomial_identity':'8*k*Ktilde=3*k^2*M0+M1-2*M2','global_J_equals_Ktilde_over_k_v5_coefficient_one':True,'half_five_kernel_free_identity_all_tau':True,'half_Ktilde_kernel_identity_exact':True,'all52_original_pullback_and_QQ_tau_unit_normalizations_checked':checks,'actual_half_two_D_degrees':[D.degree()for D in ds],'actual_half_D_gcd_coefficients':list(map(str,g.coeffs())),'half_marker_zero_implies_original_three_markers_zero_by_Ktilde':True,'original_plane_equality_and_unit_minor_already_checked_over_entire_base_including_half':True,'scope':'Fixed flat-six image only; no global original L/A necessity or chart exhaustion.','seconds':time.monotonic()-started}
Path('work/6588_half_kappa_J_closed_marker_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
