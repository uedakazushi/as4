import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product,permutations
from functools import lru_cache
source=Path('work/2035_diagonal_zero_point_scheme.py').read_text().split('p=s.symbols',1)[0];ns={};exec(source,ns);R=ns['R'];q1=s.zeros(16,1);q1[4]=1;q1[11]=4*s.I/7;q1[14]=-s.I/14;q2=s.zeros(16,1);q2[7]=1;q2[8]=-11*s.I/5;q2[9]=s.I/5;Q=R.row_join(q1).row_join(q2);field=s.QQ_I;report=[]
for order in permutations(range(4)):
 rank={j:k for k,j in enumerate(order)};words=sorted(product(range(4),repeat=2),key=lambda w:(rank[w[0]],rank[w[1]]),reverse=True);M=s.Matrix([[Q[4*j+k,col] for j,k in words] for col in range(8)]);rr,piv=M.rref();assert len(piv)==8;rules={words[p]:{words[j]:s.cancel(-rr[k,j]) for j in range(p+1,16) if rr[k,j]} for k,p in enumerate(piv)}
 @lru_cache(None)
 def reduceword(word):
  for i in range(len(word)-1):
   if word[i:i+2] in rules:
    out={}
    for mid,co in rules[word[i:i+2]].items():
     for target,cc in reduceword(word[:i]+mid+word[i+2:]).items():out[target]=s.expand(out.get(target,0)+co*cc)
    return {w:co for w,co in out.items() if co}
  return {word:s.Integer(1)}
 def nf(p):
  out={}
  for word,co in p.items():
   for target,cc in reduceword(word).items():out[target]=s.expand(out.get(target,0)+co*cc)
  return {w:co for w,co in out.items() if co}
 good=True;critical=[]
 for i,j,k in product(range(4),repeat=3):
  if (i,j) not in rules or (j,k) not in rules:continue
  overlap={}
  for w,co in rules[i,j].items():overlap[w+(k,)]=overlap.get(w+(k,),0)+co
  for w,co in rules[j,k].items():overlap[(i,)+w]=overlap.get((i,)+w,0)-co
  if nf(overlap):good=False;break
  critical.append([i,j,k])
 if good:report.append({'order':order,'leads':[list(w) for w in rules],'critical':critical});print('NORMAL_QUOTIENT_PBW',report[-1],flush=True)
Path('work/2055_diagonal_zero_normal_quotient_PBW.json').write_text(json.dumps(report,indent=2)+'\n')
