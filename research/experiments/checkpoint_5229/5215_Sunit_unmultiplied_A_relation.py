from pathlib import Path
import json,sys,time,functools,itertools
sys.path.insert(0,'code')
import sympy as S
from sympy.polys.rings import ring
from exact_polynomial_span_blocks import modular_members_by_blocks
st=time.monotonic();data=json.load(open('work/5193_Sunit_original_setup.json'));R,*gg=ring(','.join(data['variables']),S.QQ);A,H,C,D,f,j,p,w,x,y=gg;vs=gg[:8]
Q=[R.from_expr(S.sympify(q.replace('^','**')))for q in data['sources'][:15]];Phi=[R.from_expr(S.sympify(q.replace('^','**')))for q in data['sources'][15:30]];P=R.from_expr(S.sympify(data['P'].replace('^','**')))
@functools.cache
def rm(a,b):
 if a<2 or b<2:return{(a,b):S.QQ.one}
 out={}
 for co,aa,bb in[(8,a+1,b-2),(8,a-2,b+1),(-70,a-1,b-1),(343,a-2,b-2)]:
  for e,c in rm(aa,bb).items():out[e]=out.get(e,S.QQ.zero)+co*c
 return{e:c for e,c in out.items()if c}
def red(q):
 out={}
 for es,co in q.items():
  for e,c in rm(es[-2],es[-1]).items():m=es[:-2]+e;out[m]=out.get(m,S.QQ.zero)+co*c
 return R.from_dict({m:c for m,c in out.items()if c})
weights=[2,4,4,2,1,5,3,0,2,4]
def wt(q):
 ww={sum(a*b for a,b in zip(weights,m))%6 for m in q};assert len(ww)==1,ww;return next(iter(ww))
qw=[wt(q)for q in Q];phw=[wt(q)for q in Phi];pw=wt(P);tw=2;targets=[red(A-2*H*y+4*H*H+2*D)]
for d in[2,4,6]:
 sources=[];keys=[];params=[(a,b)for a in range(d+1)for b in range(d+1-a)]
 for typ,pols,ws,maxd in [('Q',Q,qw,2),('Phi',Phi,phw,0)]:
  for i,q in enumerate(pols):
   for deg in range(maxd+1):
    for inds in itertools.combinations_with_replacement(range(8),deg):
     base=q;ww=ws[i]+sum(weights[k]for k in inds)
     for k in inds:base*=vs[k]
     for a,b in params:
      if(ww+2*a+4*b)%6==tw:sources.append(red(base*x**a*y**b));keys.append([typ,i,list(inds),a,b])
 print('SUNIT_UNMULTIPLIED_A_RELATION_READY',d,len(sources),len({m for q in sources+targets for m in q}),time.monotonic()-st,flush=True)
 mem,blocks=modular_members_by_blocks(sources,targets,65537);print('SUNIT_UNMULTIPLIED_A_RELATION_MODULAR_MEMBER',d,mem,time.monotonic()-st,flush=True)
 Path('work/5215_Sunit_quintic_span_d'+str(d)+'.json').write_text(json.dumps({'degree':d,'modular_members':mem,'blocks':blocks,'source_count':len(sources),'seconds':time.monotonic()-st},indent=2)+'\n')
 if mem:break
