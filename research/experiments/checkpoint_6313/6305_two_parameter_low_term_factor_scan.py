from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();s=json.load(open('work/6300_two_parameter_double_root_original_source.json'));ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_all495_Pf8']];selected=sorted(((len(p),j,p)for j,p in enumerate(Phi)if p),key=lambda t:(t[0],t[1]))[:32];reports=[]
for label,j,p in [('Q',j,p)for j,p in enumerate(Q)]+[('Pf',j,p)for _,j,p in selected]:
 unit,factors=p.factor();product=ctx.constant(unit)
 for f,e in factors:product*=f**int(e)
 assert product==p,'FACTOR_PRODUCT_NOT_IDENTICAL_TO_ORIGINAL_SOURCE'
 report={'kind':label,'index':j,'terms':len(p),'unit':str(unit),'factors':[{'polynomial':str(f),'power':int(e),'terms':len(f),'top_degree':int(max(sum(ex[:12])for ex in f.monoms())),'k_degree':max(int(ex[12])for ex in f.monoms()),'tau_degree':max(int(ex[13])for ex in f.monoms())}for f,e in factors]};reports.append(report);print(label,j,'terms',len(p),'FACTORS',[(str(f),int(e))for f,e in factors],'seconds',time.monotonic()-st,flush=True)
out={'status':'PASS_NATIVE_TWO_PARAMETER_LOW_TERM_FACTOR_PRODUCTS_EXACTLY_REBUILT_DISCOVERY_ONLY','records':reports,'nonzero_Pf_count':sum(bool(p)for p in Phi),'min_Pf_terms':selected[0][0],'scope':'Products verifiedexactsourceidentities, but branchcoverage/necessityofindividualfactors notasserted. Parametersκτunits; doNOTassumeeachfactorzero. Usefieldpointzero-productbranchcoverifneeded. NoASclassificationclaimed.','seconds':time.monotonic()-st};Path('work/6305_two_parameter_low_term_factor_scan.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True)
