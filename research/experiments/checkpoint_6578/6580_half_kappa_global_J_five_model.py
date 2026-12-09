"""At k=-1/2 use the globally monic v5 form J=Ktilde/k.
No division by 2k+1 occurs; only QQ and tau monomials are removed.
"""
from pathlib import Path
import json,math,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();old=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('tau',));W=list(ctx.gens()[:5]);tau=ctx.gen(5);k=fmpq(-1,2);co=[ctx.constant(0),-tau/2+3,3*tau/2-5,tau-2,ctx.constant(-2)];images=W+[-sum((a*b for a,b in zip(co,W)),ctx.constant(0))]
model=json.load(open('work/5906_conditional_six_free_model.json'));markers=json.load(open('work/5907_six_free_marker_tests.json'));out=[];normalizers=[]
for s in model['quadrics']+model['Phi33']+[model['P']]+markers['marker_linears']:
    p=fmpq_mpoly(s,old).compose(*(images+[ctx.constant(k),tau]))
    if not p:out.append(p);normalizers.append({'zero_source_not_divided':True});continue
    den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));shift=int(min(e[5]for e in p.monoms()));p=ctx.from_dict({tuple(map(int,e[:5]))+(int(e[5])-shift,):c/g for e,c in p.to_dict().items()});out.append(p);normalizers.append({'QQscale':str(den)+'/'+str(g),'tau_power_divided':shift})
Q,Phi,P=out[:15],out[15:48],out[48];M=out[49:]
# Marker normalizations differ by recorded QQ/tau units. The exact J relation
# is separately inherited from its original primitive marker definitions.
assert P
report={'status':'EXACT_HALF_KAPPA_J_V5_KERNEL_FIVE_SOURCE_MODEL_ONLY_NOT_CLOSED_AS_PROOF','kappa':'-1/2','J_v5_coefficient':'1','J_v0_to_v4_coefficients':list(map(str,co)),'six_images':list(map(str,images)),'quadrics':list(map(str,Q)),'Phi33':list(map(str,Phi)),'P':str(P),'marker_linears':list(map(str,M)),'all_source_and_marker_normalizations_only_QQ_tau_units':normalizers,'seconds':time.monotonic()-started};Path('work/6580_half_kappa_J_five_model.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
