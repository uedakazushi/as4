from pathlib import Path
import json,sys,time,itertools
import sympy as s
sys.path.insert(0,'code')
import exact_multivariate_hilbert as HILB
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
start=time.monotonic();v,e=s.symbols('v eta',real=True);B=GaussianMultivariateFunctionField(v,e);data=json.loads(Path('work/2833_canonical_weak_surface_relations.json').read_text());R=[[B.from_sympy(s.sympify(c,locals={'v':v,'eta':e}))for c in row]for row in data['R']]
def cost(c):
 deg=[p.degrees()for p in[c.real,c.imag,c.den]if p];return(max(d[1]for d in deg),sum(max(0,d[1])for d in deg),max(d[0]for d in deg),sum(len(p)for p in[c.real,c.imag,c.den]))
def quotient(data,ncols,K):
 active=[dict(row)for row in data.values()if row];piv=[];rows=[]
 while active:
  smallest=min(map(len,active));candidates=[j for j,row in enumerate(active)if len(row)==smallest];choices=[]
  for j in candidates[:12]:
   col=min(active[j],key=lambda c:cost(active[j][c]));choices.append((cost(active[j][col]),j,col))
  _,ind,col=min(choices);row=active.pop(ind);value=row[col];row={j:v/value for j,v in row.items()};piv.append(col);rows.append(row);new=[]
  for other in active:
   c=other.get(col,K.zero)
   if c:
    other=dict(other)
    for j,v in row.items():
     value=other.get(j,K.zero)-c*v
     if value:other[j]=value
     else:other.pop(j,None)
   if other:new.append(other)
  active=new
 free=[i for i in range(ncols)if i not in piv];coord={j:{i:K.one}for i,j in enumerate(free)}
 for col,row in reversed(list(zip(piv,rows))):
  out={}
  for j,v in row.items():
   if j==col:continue
   for k,c in coord[j].items():out[k]=out.get(k,K.zero)-v*c
  coord[col]={j:v for j,v in out.items()if v}
 for i,j in enumerate(free):assert coord[j]=={i:K.one}
 for row in data.values():
  out={}
  for j,v in row.items():
   for k,c in coord[j].items():out[k]=out.get(k,K.zero)+v*c
  assert all(not v for v in out.values())
 return coord,free,piv
HILB.quotient=quotient;relations=[[(i,j,R[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if R[4*i+j][k]]for k in range(6)];H,steps=HILB.hilbert(relations,B,6);Path('work/2834_weak_surface_growth.json').write_text(json.dumps({'status':'EXACT_GENERIC_CANONICAL_WEAK_SURFACE_H_WITH_ADAPTIVE_PIVOTS','H':H,'steps':steps,'seconds':time.monotonic()-start},indent=2)+'\n');print('EXACT_ADAPTIVE_WEAK_SURFACE_H',H,time.monotonic()-start,flush=True)
