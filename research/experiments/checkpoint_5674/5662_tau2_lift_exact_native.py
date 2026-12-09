from pathlib import Path
import time,json,gzip
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('s',)+tuple('w'+str(j)for j in range(8)));sv,*W=ctx.gens();lit=json.load(open('work/5658_triple_tau2_reduced_saturation.json'));Q=[fmpq_mpoly(s,ctx)for s in lit['Q']];P=fmpq_mpoly(lit['P'],ctx);I=Q+[ctx.constant(1)-sv*P];gg=[fmpq_mpoly(s,ctx)for s in Path('work/5661_tau2_Qonly_G.txt').read_text().strip().split(',')];ts=Path('work/5661_tau2_Qonly_T.txt').read_text().strip().split(',');assert len(gg)==9 and len(ts)==144
targets=[6*W[5]-W[6]-2*W[7],6*W[4]-W[6]-W[7],2*W[3]-W[6],W[2],W[1],W[0],W[6]**2-2*W[6]*W[7]+2*W[7]**2];out=[]
for k,target in enumerate(targets):
    scale=gg[k].leading_coefficient()/target.leading_coefficient();assert gg[k]==scale*target;co=[fmpq_mpoly(ts[i*9+k],ctx)/scale for i in range(16)];assert sum((a*b for a,b in zip(I,co)),ctx.constant(0))==target;out.append(list(map(str,co)));print('EXACT_QQ_NECESSARY_LIFT',k+1,'terms',sum(len(c)for c in co),'seconds',time.monotonic()-st,flush=True)
record={'status':'PASS_NATIVE_EXACT_ALL_SEVEN_NECESSARY_IDEAL_IDENTITIES','variables':list(ctx.names()),'necessary_polynomials':list(map(str,targets)),'lift_coefficients':out,'seconds':time.monotonic()-st}
with gzip.GzipFile('work/5662_tau2_seven_necessary_lifts.json.gz','wb',mtime=0)as f:f.write(json.dumps(record,separators=(',',':')).encode())
print(record['status'],record['seconds'],flush=True)
