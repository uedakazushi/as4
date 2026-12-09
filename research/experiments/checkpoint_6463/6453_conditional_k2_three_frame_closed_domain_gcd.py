from pathlib import Path
import json,gzip
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));x=fmpq_poly([0,1]);known=[x,x-2,x-4,2*x-9]
def denominator(rec):
 d=json.load(gzip.open(rec['literal_path'],'rt'));assert rec['target_key']==d['target_key'];p=fmpq_mpoly(d['common_denominator'],ctx);dd={}
 for e,c in p.to_dict().items():assert e[1:]==(0,0);dd[int(e[0])]=c
 q=fmpq_poly([dd.get(i,0)for i in range(max(dd,default=-1)+1)]);assert q;return q/q.leading_coefficient()
frames=[]
for name in ['work/6438_conditional_k2_exact_all_rows','work/6443_conditional_k2_alternative_exact_all_rows','work/6449_conditional_k2_all_pf_exact_all_rows']:
 data=json.load(open(name+'.json'));assert data['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(data['targets'],data['all_rows_checked'])==(3,183);D=fmpq_poly([1])
 for r in data['records']:q=denominator(r);D=(D//D.gcd(q))*q
 D=D//D.gcd(D.derivative())
 for q in known:
  while not D%q:D//=q
 D/=D.leading_coefficient();frames.append(D)
g=frames[0].gcd(frames[1]).gcd(frames[2]);g/=g.leading_coefficient();report={'status':'EXACT_CONDITIONAL_THREE_ADDITIONAL_A_THREE_FRAME_DENOMINATOR_CLOSED_COVER_ANALYSIS_NOT_SOURCE_BINDING_OR_FULL_EXCLUSION','outside_known_S_degrees':[p.degree()for p in frames],'common_outside_known_S_degree':g.degree(),'common_outside_known_S_coefficients':list(map(str,g.coeffs())),'common_outside_known_S_factors':[{'coefficients':list(map(str,p.coeffs())),'degree':p.degree(),'multiplicity':int(e)}for p,e in g.factor()[1]],'scope':'Only conditional nine-space residual identities on D1 or D2 open. Requires fresh nine-space embedding/contents, all312knownSunitprefix replays, actual negative, and any common closed fibres. Original construction L3 necessity is a separate lemma.'};Path('work/6453_conditional_k2_three_frame_closed_domain_gcd.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
