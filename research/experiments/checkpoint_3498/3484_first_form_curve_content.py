import json,gzip,time
from pathlib import Path
from flint import fmpq,fmpq_mpoly_ctx
D=json.loads(gzip.decompress(Path('work/3480_global_QQ_candidate_model.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');st=time.monotonic();co=[ctx.from_dict({tuple(t[:3]):fmpq(t[3])for t in row})for row in D['charpoly_coefficients']];h=co[-1];print('LEADING',len(h),h.total_degree(),flush=True)
for i,c in enumerate(co):
 if c:h=h.gcd(c);print('CONTENT_STEP',i,len(h),h.total_degree(),round(time.monotonic()-st,2),flush=True)
 if h.total_degree()==0:break
P=[c//h for c in co];print('FINAL',len(h),h.total_degree(),'TERMS',[len(c)for c in P],flush=True);Path('work/3484_primitive_curve_and_content.json').write_text(json.dumps({'content':str(h),'primitive_coefficients':list(map(str,P)),'seconds':time.monotonic()-st})+'\n')
