from pathlib import Path
import json,sympy as s,time,sys,itertools
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);data=json.loads(Path('work/2840_canonical_full_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row[:11]]for row in data['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();P=nn['SS'];L=[g[0]+g[-2]*g[8]-g[-2]*g[10],g[1]-g[8]-2*g[9]+2*g[10],g[2]-g[8]-g[9]+g[10],g[3]+g[8]+g[9]-g[10],2*g[4]-g[8],g[5]-(g[-2]-1)*(g[8]+g[9])-g[10],g[6]-g[8]-g[9]-(g[-2]-1)*g[10],g[7]-g[8]-2*g[9]];print('NATIVE_GENERIC_495_PFAFFIANS_READY',time.monotonic()-start,flush=True)
prime=1009;xx,ee=2,3;px=[pow(xx,j,prime)for j in range(20)];pe=[pow(ee,j,prime)for j in range(20)];mons=[]
for ix in itertools.combinations_with_replacement(range(11),5):
 m=[0]*11
 for j in ix:m[j]+=1
 mons.append(tuple(m))
col={m:j for j,m in enumerate(mons)}
def ev(poly):
 out={}
 for m,c in poly.to_dict().items():
  k=m[:11];co=int(c.numerator)*pow(int(c.denominator),-1,prime)*px[m[-2]]*pe[m[-1]]%prime;out[k]=(out.get(k,0)+co)%prime
 return {m:co for m,co in out.items()if co}
base=[(ix,ev(p))for ix,p in nn['sources']];rows=[]
for ix,d in base:
 for k in range(11):
  r=[0]*len(mons)
  for m,co in d.items():
   mm=list(m);mm[k]+=1;r[col[tuple(mm)]]=co
  rows.append(r)
print('NUMERIC_EVALUATE_BASE_FIRST_MATRIX_READY',len(rows),len(mons),time.monotonic()-start,flush=True);matrix=nmod_mat(rows,prime);rank=matrix.rank();print('EXACT_NUMERIC_GF_SOURCE_RANK',rank,time.monotonic()-start,flush=True)
targets=[P*g[10]*l for l in L];rr=[]
for poly in targets:
 r=[0]*len(mons)
 for m,co in ev(poly).items():r[col[m]]=co
 rr.append(r)
extra=nmod_mat(rows+rr,prime).rank();print('EXACT_NUMERIC_GF_FULL_TARGETS_RANK',extra,rank==extra,time.monotonic()-start,flush=True)
Path('work/2852_fast_canonical_zero_chart_degree5.json').write_text(json.dumps({'status':'NUMERIC_GF_DEGREE5_FULL_SOURCE_SCREEN_ONLY','xi':xx,'eta':ee,'prime':prime,'sources':len(rows),'columns':len(mons),'source_rank':rank,'augmented_rank':extra,'all8targets_in_span':rank==extra,'seconds':time.monotonic()-start},indent=2)+'\n')
