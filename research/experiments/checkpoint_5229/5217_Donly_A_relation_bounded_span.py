from pathlib import Path
import sys,json,time,itertools,functools
sys.path.insert(0,'code')
import sympy as S
from sympy.polys.rings import ring
from exact_polynomial_span_blocks import modular_members_by_blocks
st=time.monotonic();data=json.load(open('work/5208_Sunit_full_even_module_D_0.json'));R,A,H,C,x,y,f,j,p=ring('A,H,C,x,y,f,j,p',S.QQ);gg=[A,H,C,x,y,f,j,p];weights=[2,4,4,2,4,1,5,3]
def parse(q):return R.from_expr(S.sympify(q))
mons=[f**a*j**b*p**c for a,b,c in data['basis']]
source=[];sourcekeys=[]
for i,(vec,key)in enumerate(zip(data['sources'],data['source_keys'])):
 if key[0]=='Gamma':continue
 source.append(sum((parse(q)*m for q,m in zip(vec,mons)),R.zero));sourcekeys.append(i)
target=A-2*H*y+4*H*H-2*H*C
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
  for (a,b),c in rm(es[3],es[4]).items():m=es[:3]+(a,b)+es[5:];out[m]=out.get(m,S.QQ.zero)+co*c
 return R.from_dict({m:c for m,c in out.items()if c})
def wt(q):
 ww={sum(a*b for a,b in zip(weights,m))%6 for m in q};assert len(ww)==1,ww;return next(iter(ww))
sw=[wt(q)for q in source];tw=wt(target);target=red(target)
for d in[2,4]:
 sources=[];keys=[];monlist=[(v,a,b,c,e)for v in range(d+1)for a in range(d+1-v)for b in range(d+1-v-a)for c in range(d+1-v-a-b)for e in range(d+1-v-a-b-c)]
 for i,q in enumerate(source):
  for v,a,b,c,e in monlist:
   if(sw[i]+2*v+4*a+4*b+2*c+4*e)%6==tw:sources.append(red(q*A**v*H**a*C**b*x**c*y**e));keys.append([sourcekeys[i],v,a,b,c,e])
 print('DONLY_A_RELATION_BOUNDED_READY',d,len(sources),len({m for q in sources+[target]for m in q}),time.monotonic()-st,flush=True)
 mem,blocks=modular_members_by_blocks(sources,[target],65537);print('DONLY_A_RELATION_BOUNDED_MEMBER',d,mem,time.monotonic()-st,flush=True)
 Path('work/5217_AD_Hcubic_bounded_d'+str(d)+'.json').write_text(json.dumps({'degree':d,'member':mem,'blocks':blocks,'source_count':len(sources),'seconds':time.monotonic()-st},indent=2)+'\n')
 if mem:break
