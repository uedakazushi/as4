from pathlib import Path
import json,gzip
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));polys=[]
for prefix in ['work/6485_five_marker_integer_rows','work/6486_five_marker_integer_rows']:
 r=json.load(open(prefix+'.json'));assert r['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(r['source_functions_per_target'],r['targets'],r['all_rows_checked'])==(59,2,70);D=fmpq_poly([1])
 for i in range(2):
  text=json.load(gzip.open(prefix+'.target'+str(i)+'.literal.json.gz','rt'))['common_denominator'];dd={}
  for e,c in fmpq_mpoly(text,ctx).to_dict().items():assert e[1:]==(0,0);dd[int(e[0])]=c
  q=fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)]);assert q;D=(D//D.gcd(q))*q
 polys.append(D)
g=polys[0].gcd(polys[1]);g/=g.leading_coefficient();remaining=g;x=fmpq_poly([0,1]);powers=[]
for f in [x,x-4]:
 e=0
 while not remaining%f:remaining//=f;e+=1
 powers.append(e)
assert remaining.degree()==0
r={'status':'PASS_EXACT_TWO_ACTUAL_ALL70_ROW_MARKER_INTEGER_CERTIFICATE_DOMAINS_COVER_ALL_TAU_OUTSIDE_ZERO_FOUR_SOURCE_BINDING_PENDING','frame_D_degrees':[p.degree()for p in polys],'gcd_coefficients':list(map(str,g.coeffs())),'removed_tau_and_tau_minus_four_powers':powers,'common_bad_outside_tau0_tau4_degree':remaining.degree(),'scope':'Only true actualintegeridentities two P*marker targets in conditionalfive-space. Originalsix/five sourcebinding/unitnormalizers, realnegatives, fullsixnecessity and planeidentification still obligations before originalASexclusion.'};Path('work/6487_two_five_marker_closed_cover.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
