from pathlib import Path
import sys,json,time,itertools,functools
sys.path.insert(0,'code')
import sympy as S
from sympy.polys.rings import ring
from exact_polynomial_span_blocks import modular_members_by_blocks
st=time.monotonic();data=json.load(open('work/5208_Sunit_full_even_module_AD_65537.json'));R,H,C,x,y,f,j,p=ring('H,C,x,y,f,j,p',S.QQ);gg=[H,C,x,y,f,j,p];weights=[4,4,2,4,1,5,3]
def parse(q):return R.from_expr(S.sympify(q))
mons=[f**a*j**b*p**c for a,b,c in data['basis']]
source=[];sourcekeys=[]
for i,(vec,key)in enumerate(zip(data['sources'],data['source_keys'])):
 if key[0]=='Gamma':continue
 source.append(sum((parse(q)*m for q,m in zip(vec,mons)),R.zero));sourcekeys.append(i)
target=sum((parse(q)*m for q,m in zip(data['target'],mons)),R.zero)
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
  for (a,b),c in rm(es[2],es[3]).items():m=es[:2]+(a,b)+es[4:];out[m]=out.get(m,S.QQ.zero)+co*c
 return R.from_dict({m:c for m,c in out.items()if c})
def wt(q):
 ww={sum(a*b for a,b in zip(weights,m))%6 for m in q};assert len(ww)==1,ww;return next(iter(ww))
sw=[wt(q)for q in source];tw=wt(target);target=red(target)
for d in[2,4,6]:
 sources=[];keys=[];monlist=[(a,b,c,e)for a in range(d+1)for b in range(d+1-a)for c in range(d+1-a-b)for e in range(d+1-a-b-c)]
 for i,q in enumerate(source):
  for a,b,c,e in monlist:
   if(sw[i]+4*a+4*b+2*c+4*e)%6==tw:sources.append(red(q*H**a*C**b*x**c*y**e));keys.append([sourcekeys[i],a,b,c,e])
 print('AD_HCUBIC_BOUNDED_READY',d,len(sources),len({m for q in sources+[target]for m in q}),time.monotonic()-st,flush=True)
 mem,blocks=modular_members_by_blocks(sources,[target],65537);print('AD_HCUBIC_BOUNDED_MEMBER',d,mem,time.monotonic()-st,flush=True)
 Path('work/5216_AD_Hcubic_bounded_d'+str(d)+'.json').write_text(json.dumps({'degree':d,'member':mem,'blocks':blocks,'source_count':len(sources),'seconds':time.monotonic()-st},indent=2)+'\n')
 if mem:break
