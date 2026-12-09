from pathlib import Path
import json,sympy as s,time,sys,itertools
from flint import nmod_mat,fmpq
from sympy.polys.modulargcd import _integer_rational_reconstruction
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();mode=sys.argv[1]if len(sys.argv)>1 else'original';xi,eta=s.symbols('xi eta',real=True);data=json.loads(Path('work/2840_canonical_full_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row[:11]]for row in data['canonical_kernel']]);h=s.symbols('h0:11')
if mode=='adapted':
 p,q,z=h[8:];vv=s.Matrix([xi*(z-p)+h[0],p+2*q-2*z+h[1],p+q-z+h[2],-p-q+z+h[3],(p+h[4])/2,(xi-1)*(p+q)+z+h[5],p+q+(xi-1)*z+h[6],p+2*q+h[7],p,q,z]);T=vv.jacobian(h);assert s.factor(T.det())==s.Rational(1,2);N=N*T
nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();P=nn['SS'];L=g[7]if mode=='adapted'else g[7]-g[8]-2*g[9];power=int(sys.argv[2])if len(sys.argv)>2 else 1;target=g[-1]**power*P*L*L;sources=[(ix,p)for ix,p in nn['sources']if sum(j<6 for j in ix)>=5];prime=1000000007;points=[(2,3)];mons=[]
for ix in itertools.combinations_with_replacement(range(11),5):
 m=[0]*11
 for j in ix:m[j]+=1
 mons.append(tuple(m))
col={m:j for j,m in enumerate(mons)};inverse={}
def ev(poly,xx,ee):
 px=[pow(xx,j,prime)for j in range(30)];pe=[pow(ee,j,prime)for j in range(30)];out={}
 for m,c in poly.to_dict().items():
  d=int(c.denominator)
  if d not in inverse:inverse[d]=pow(d,-1,prime)
  co=int(c.numerator)*inverse[d]*px[m[-2]]*pe[m[-1]]%prime;k=m[:11];out[k]=(out.get(k,0)+co)%prime
 return {m:co for m,co in out.items()if co}
unknowns=11*len(sources);A=nmod_mat(len(mons),unknowns+1,prime);xx,ee=points[0]
for j,(ix,poly)in enumerate(sources):
 for m,co in ev(poly,xx,ee).items():
  for k in range(11):mm=list(m);mm[k]+=1;A[col[tuple(mm)],11*j+k]=co
for m,co in ev(target,xx,ee).items():A[col[m],unknowns]=co
RR,rk=A.rref();piv=[];j=0
for i in range(rk):
 while not RR[i,j]:j+=1
 piv.append(j);j+=1
assert piv[-1]<unknowns;witness=[]
for i,j in enumerate(piv):
 co=int(RR[i,unknowns])
 if co:
  ix,pf=sources[j//11];witness.append({'source_index':j,'Pfaffian_indices':list(ix),'compact_multiplier':j%11,'GF_coefficient':co})
print('ONE_POINT_GF_L7_WITNESS_SUPPORT',mode,rk,len(witness),time.monotonic()-start,flush=True);Path('work/2864_GF_sparse_L7_witness_'+mode+'.json').write_text(json.dumps({'status':'ONE_POINT_GF_WITNESS_DISCOVERY_ONLY','mode':mode,'point':[xx,ee],'prime':prime,'rank':rk,'eta_target_power':power,'witness_support':witness,'pivot_sources':piv,'seconds':time.monotonic()-start},indent=2)+'\n')
