from pathlib import Path
import json,gzip,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3504_three_latent_model.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');h,v4,v5,x,y,t=ctx.gens();bc=fmpq_mpoly_ctx.get(('hh','x','y','t'),ordering='lex');C=h**3-y*h**2+x*h-1;out=[];orig=[];contents=[];seen=set()
for i,s in enumerate(D['equations']):
 q=fmpq_mpoly(s,ctx)%C
 if not q:continue
 co={}
 for m,c in q.to_dict().items():co.setdefault(m[1:3],{})[(m[0],)+m[3:]]=c
 g=None
 for dd in co.values():
  pp=bc.from_dict(dd);g=pp if g is None else g.gcd(pp)
  if g.total_degree()==0:break
 gp=ctx.from_dict({(m[0],0,0)+m[1:]:c for m,c in g.to_dict().items()});qq,rr=divmod(q,gp);assert not rr;qq/=qq.leading_coefficient();key=str(qq)
 if key not in seen:seen.add(key);out.append(qq);orig.append(i);contents.append(str(g))
print('CUBIC_REDUCED_NONZERO_UNIQUE',len(out),'terms',sorted(map(len,out))[:20],time.monotonic()-st,flush=True)
report={'status':'CUBIC_AND_QUADRICS_CANDIDATE_NOT_ORIGINAL_PF_PROOF','cubic':str(C),'variables':['hh','v4','v5'],'quadrics':list(map(str,out)),'origins':orig,'removed_base_contents':contents,'seconds':time.monotonic()-st};Path('work/3505_cubic_quadratic_model.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()))
for i in sorted(range(len(out)),key=lambda j:len(out[j]))[:12]:print('SMALL_QUADRATIC',i,'CONTENT',contents[i],out[i],flush=True)
for char in ['0','1009']:
 lines=['ring r=('+char+',x,y,t),(v4,v5,hh),dp;','option(redSB);','ideal I='+','.join(map(str,[C]+out))+';','int t0=timer;','ideal G=std(I);','print("CUBIC_QUAD_GB_SIZE="+string(size(G)));','print("CUBIC_QUAD_GB_VDIM="+string(vdim(G)));','print("CUBIC_QUAD_GB_TIME="+string(timer-t0));','write("work/3505_GB_'+char+'.txt",G);','print("CUBIC_QUAD_GB_COMPLETE");','quit;'];Path('work/3505_cubic_quad_'+char+'.sing').write_text('\n'.join(lines)+'\n')
