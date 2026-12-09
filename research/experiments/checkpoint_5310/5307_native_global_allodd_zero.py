from pathlib import Path
import json,gzip,sys,time,re
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();rows=[]
for label,path in [('Hcubic','work/5304_global_allodd_zero_Hcubic_0'),('E','work/5304_global_allodd_zero_E_0'),('Gamma','work/5306_reduced_allodd_Gamma_0')]:
 dat=json.load(open(path+'.json'));ctx=fmpq_mpoly_ctx.get(tuple(dat['variables']));sources=[fmpq_mpoly(q,ctx)for q in dat['sources']];text=Path(path+'.stdout').read_text();assert 'PASS_QQ'in text and'FAILED'not in text;coef=[]
 for line in text.splitlines():
  if line.startswith('COEF '):
   a,b,c=line.split(' ',2);coef.append({'source':int(b)-1,'coefficient':c})
 total=sum((sources[r['source']]*fmpq_mpoly(r['coefficient'],ctx)for r in coef),ctx.constant(0));assert total==ctx.constant(1),label
 rows.append({'chart':label,'variables':dat['variables'],'source_polynomials':dat['sources'],'identity':coef});print('PASS_FULL_QQ_UNIT_SUM',label,len(coef),sum(len(fmpq_mpoly(r['coefficient'],ctx))for r in coef),time.monotonic()-st,flush=True)
Path('work/5307_allodd_zero_literals.json.gz').write_bytes(gzip.compress(json.dumps({'records':rows},separators=(',',':')).encode(),mtime=0));print('ALL_LITERAL_THREE_EXACT_QQ_UNIT_IDENTITIES',time.monotonic()-st,flush=True)
