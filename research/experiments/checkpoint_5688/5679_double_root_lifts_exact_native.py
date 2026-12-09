from pathlib import Path
import time,json,gzip
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('s',)+tuple('w'+str(j)for j in range(7)));sv=ctx.gen(0);lit=json.load(open('work/5672_double_root_tau9_reduced_saturation.json'));P=fmpq_mpoly(lit['P'],ctx);I=[fmpq_mpoly(s,ctx)for s in lit['unique_generators']]+[ctx.constant(1)-sv*P];gg=[fmpq_mpoly(s,ctx)for s in Path('work/5678_double_full_G.txt').read_text().strip().split(',')];ts=Path('work/5678_double_full_T.txt').read_text().strip().split(',');assert len(gg)==11 and len(ts)==511*11 and len(I)==511;targets=[fmpq_mpoly(s,ctx)for s in json.load(open('work/5676_double_root_tau9_components.json'))['source_GB_polynomials']];out=[]
for k,target in enumerate(targets):
    hit=next(j for j,g in enumerate(gg)if g/g.leading_coefficient()==target/target.leading_coefficient());scale=gg[hit].leading_coefficient()/target.leading_coefficient();co=[fmpq_mpoly(ts[i*11+hit],ctx)/scale for i in range(511)];assert sum((a*b for a,b in zip(I,co)),ctx.constant(0))==target;out.append([{'index':i,'coefficient':str(c)}for i,c in enumerate(co)if c]);print('EXACT_DOUBLE_NECESSARY_IDEAL_LIFT',k+1,'source_terms',sum(len(c)for c in co),'source_generators_used',sum(bool(c)for c in co),'seconds',time.monotonic()-st,flush=True)
record={'status':'PASS_NATIVE_EXACT_ALL_SEVEN_DOUBLE_ROOT_NECESSARY_IDEAL_IDENTITIES','variables':list(ctx.names()),'necessary_polynomials':list(map(str,targets)),'sparse_lift_coefficients':out,'source_generator_count':len(I),'seconds':time.monotonic()-st}
with gzip.GzipFile('work/5679_double_seven_necessary_lifts.json.gz','wb',mtime=0)as f:f.write(json.dumps(record,separators=(',',':')).encode())
print(record['status'],record['seconds'],flush=True)
