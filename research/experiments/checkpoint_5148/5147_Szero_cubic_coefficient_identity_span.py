from pathlib import Path
import json,sys,time,functools,itertools
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from sympy.polys.rings import ring
from exact_polynomial_span_blocks import modular_members_by_blocks
st=time.monotonic();data=json.load(open('work/5133_global_Szero_chart_polynomial_setup.json'));R,*gg=ring('A,B,C,D,f,j,p,w,x,y',S.QQ);nv=8;odd={0,1,2,3,7};vs=gg[:8];x,y=gg[-2:]
def homogenize(text,degree):
 p=R.from_expr(S.sympify(text,locals={str(v.as_expr()):v.as_expr()for v in gg}));out={}
 for es,co in p.items():
  e=list(es);dv=sum(e[:8]);assert not e[7]and dv<=degree;e[7]=degree-dv;out[tuple(e)]=co
 return R.from_dict(out)
Q=[homogenize(q,2)for q in data['Q15']];P=homogenize(data['P'],3)
@functools.cache
def reduce_monom(a,b):
 if a<2 or b<2:return{(a,b):S.QQ.one}
 out={}
 for co,aa,bb in[(8,a+1,b-2),(8,a-2,b+1),(-70,a-1,b-1),(343,a-2,b-2)]:
  for e,c in reduce_monom(aa,bb).items():out[e]=out.get(e,S.QQ.zero)+co*c
 return{e:c for e,c in out.items()if c}
def remG(poly):
 out={}
 for es,co in poly.items():
  for e,c in reduce_monom(es[-2],es[-1]).items():
   m=es[:-2]+e;out[m]=out.get(m,S.QQ.zero)+co*c
 return R.from_dict({e:c for e,c in out.items()if c})
assert remG(x*x*y*y-8*x**3-8*y**3+70*x*y-343)==R.zero
parities=[]
for q in Q:
 ee={sum(es[j]for j in odd)%2 for es in q};assert len(ee)==1;parities.append(next(iter(ee)))
assert{sum(es[j]for j in odd)%2 for es in P}=={1}
Omega=(x*y-17)*(x*y-33);target=remG(P*Omega)
for d in[4,6]:
 pm=[x**a*y**b for a in range(d+1)for b in range(d+1-a)];sources=[];keys=[]
 for i,q in enumerate(Q):
  for j,v in enumerate(vs):
   if(parities[i]+int(j in odd))%2!=1:continue
   for a,b in[(a,b)for a in range(d+1)for b in range(d+1-a)]:
    sources.append(remG(q*v*x**a*y**b));keys.append([i,j,a,b])
 print('S0_CUBIC_SOURCE_READY',d,len(sources),len({m for p in sources+[target]for m in p}),time.monotonic()-st,flush=True)
 members,blocks=modular_members_by_blocks(sources,[target],65537);print('S0_CUBIC_MODULAR_MEMBER',d,members,time.monotonic()-st,flush=True)
 Path('work/5147_Szero_cubic_span_d'+str(d)+'.json').write_text(json.dumps({'d':d,'member_GF65537':bool(members),'blocks':blocks,'sources':len(sources),'seconds':time.monotonic()-st},indent=2)+'\n')
 if members:
  from exact_polynomial_span import certify_polynomial_span
  cert=certify_polynomial_span(sources,[target],max_primes=8,prefer_sparse=True);Path('work/5147_Szero_cubic_QQ_identity.json').write_text(json.dumps({'status':'PASS_EXACT_QQ_SZERO_CUBIC_OMEGA_IDENTITY_MOD_GAMMA','degree_bound':d,'source_keys':keys,'span_certificate':cert,'seconds':time.monotonic()-st},indent=2)+'\n');break
