from pathlib import Path
import json,gzip,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3505_cubic_quadratic_model.json.gz').read_bytes()));old=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');ctx=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');v4,v5,h,y,t=ctx.gens();pc=fmpq_mpoly_ctx.get(('hh','y','t'),ordering='lex');zero=ctx.constant(0);xh=1+y*h**2-h**3;out=[];orig=[];contents=[];seen=set()
for i,s in enumerate(D['quadrics']):
 q=fmpq_mpoly(s,old);terms=q.to_dict();maxx=max(m[3]for m in terms);qq=zero
 for m,c in terms.items():qq+=c*h**(m[0]+maxx-m[3])*v4**m[1]*v5**m[2]*xh**m[3]*y**m[4]*t**m[5]
 if not qq:continue
 co={}
 for m,c in qq.to_dict().items():co.setdefault(m[:2],{})[m[2:]]=c
 g=None
 for dd in co.values():
  pp=pc.from_dict(dd);g=pp if g is None else g.gcd(pp)
  if g.total_degree()==0:break
 gp=ctx.from_dict({(0,0)+m:c for m,c in g.to_dict().items()});qq,rr=divmod(qq,gp);assert not rr;qq/=qq.leading_coefficient();key=str(qq)
 if key not in seen:seen.add(key);out.append(qq);orig.append(i);contents.append(str(g))
print('RATIONAL_BASE_QUADRICS',len(out),'terms',sorted(map(len,out))[:20],time.monotonic()-st,flush=True)
report={'status':'RATIONAL_CUBIC_BASE_CHANGE_QUADRICS_NOT_ORIGINAL_PF_PROOF','free_parameters':['hh','y','t'],'original_parameter_x':'(1+y*hh^2-hh^3)/hh','coordinate_variables':['v4','v5'],'quadrics':list(map(str,out)),'origins_in_3505':orig,'removed_parameter_contents':contents,'seconds':time.monotonic()-st};Path('work/3506_rational_cubic_base_quadrics.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()))
for i in sorted(range(len(out)),key=lambda j:len(out[j]))[:8]:print('BASE_QUAD',i,'terms',len(out[i]),out[i]if len(out[i])<65 else str(out[i])[:150],flush=True)
for char in ['0','1009']:
 lines=['ring r=('+char+',hh,y,t),(v4,v5),dp;','option(redSB);','ideal I='+','.join(map(str,out))+';','int t0=timer;','ideal G=std(I);','print("BASE_QUAD_GB_SIZE="+string(size(G)));','print("BASE_QUAD_GB_VDIM="+string(vdim(G)));','print("BASE_QUAD_GB_TIME="+string(timer-t0));','write("work/3506_GB_'+char+'.txt",G);','print("BASE_QUAD_GB_COMPLETE");','quit;'];Path('work/3506_rational_base_'+char+'.sing').write_text('\n'.join(lines)+'\n')
