from pathlib import Path
import json,sympy as s,time,sys,itertools
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2861_adapted_zero_chart_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);N=N.extract(range(66),list(range(7))+[8,9,10]);nn=native_pfaffians(N,(xi,eta),(eta,));g=nn['context'].gens();P=nn['SS'];prime=1009;xx,ee=2,3;mons=[]
for ix in itertools.combinations_with_replacement(range(10),5):
 m=[0]*10
 for j in ix:m[j]+=1
 mons.append(tuple(m))
col={m:j for j,m in enumerate(mons)};px=[pow(xx,j,prime)for j in range(30)];pe=[pow(ee,j,prime)for j in range(30)];inverse={}
def ev(poly):
 out={}
 for m,c in poly.to_dict().items():
  den=int(c.denominator)
  if den not in inverse:inverse[den]=pow(den,-1,prime)
  co=int(c.numerator)*inverse[den]*px[m[-2]]*pe[m[-1]]%prime;k=m[:10];out[k]=(out.get(k,0)+co)%prime
 return {m:co for m,co in out.items()if co}
results=[]
for minimum in [6,5]:
 rows=[]
 for ix,p in nn['sources']:
  if sum(j<6 for j in ix)<minimum:continue
  for k in range(10):
   row=[0]*len(mons)
   for m,co in ev(p).items():mm=list(m);mm[k]+=1;row[col[tuple(mm)]]=co
   rows.append(row)
 rank=nmod_mat(rows,prime).rank();ans=[]
 for k in range(7):
  target=P*g[k]**2;row=[0]*len(mons)
  for m,co in ev(target).items():row[col[m]]=co
  ans.append(nmod_mat(rows+[row],prime).rank()==rank)
 print('CONDITIONAL_L7_ZERO_SQUARE_SUBSET_SCREEN',minimum,rank,ans,time.monotonic()-start,flush=True);results.append({'minimum_S_overlap':minimum,'rank':rank,'square_targets_l0_to_l6':ans})
Path('work/2863_conditional_square_chain_screen.json').write_text(json.dumps({'status':'CONDITIONAL_L7_ZERO_NUMERIC_GF_DISCOVERY_ONLY','assumption':'L7=0, not yet globally proved','point':[xx,ee],'results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
