from pathlib import Path
import json,time,sys,itertools,sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);j=json.loads(Path('work/2865_reduced_L7_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in j['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));g=nn['context'].gens();P=nn['SS'];div=[];descriptors=[]
for ix,p in nn['sources']:
 if not p:continue
 val=int(min(m[7]for m in p.to_dict()))
 if val>=2:
  for k in range(11):div.append((p*g[k])//(g[7]**2));descriptors.append([list(ix),k,2])
 elif val==1:div.append(p//g[7]);descriptors.append([list(ix),7,2])
mons=[]
for ix in itertools.combinations_with_replacement(range(11),3):
 m=[0]*11
 for k in ix:m[k]+=1
 mons.append(tuple(m))
col={m:k for k,m in enumerate(mons)};prime=1009;xx,ee=2,3

def row(p):
 r=[0]*len(mons)
 for m,c in p.to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(xx,m[-2],prime)*pow(ee,m[-1],prime)%prime;k=col[m[:11]];r[k]=(r[k]+co)%prime
 return r
rows=[row(p)for p in div];rank=nmod_mat(rows,prime).rank();aug=nmod_mat(rows+[row(P)],prime).rank();print('L7_DIVISIBLE_SOURCE_CUBIC_SCREEN',len(div),len(mons),rank,aug,rank==aug,time.monotonic()-start,flush=True);Path('work/2870_L7_divisible_source_screen.json').write_text(json.dumps({'status':'NUMERIC_GF_DIVISIBLE_SOURCE_SCREEN_ONLY','source_count':len(div),'rank':rank,'augmented_rank':aug,'target_in_span':rank==aug,'source_descriptors':descriptors,'seconds':time.monotonic()-start},indent=2)+'\n')
