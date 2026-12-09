from pathlib import Path
import json,gzip,time,itertools
from flint import fmpq,fmpq_poly
st=time.monotonic();raw=json.load(gzip.open('work/5820_polynomial_unit_prefix_state.json.gz','rt'));dec=lambda cs:fmpq_poly([fmpq(c)for c in cs]);enc=lambda p:list(map(str,p.coeffs()));zero=fmpq_poly([]);one=fmpq_poly([1]);R={int(i):{int(j):dec(p)for j,p in row.items()}for i,row in raw['R'].items()};rhs={int(i):[dec(p)for p in row]for i,row in raw['rhs'].items()};ops=[];pivots=0;reason='no_unit_or_primitive_row'
for count in range(210):
 for i,row in R.items():
  g=zero
  for p in list(row.values())+rhs[i]:g=g.gcd(p)
  if g and g.degree()>0:
   R[i]={j:p//g for j,p in row.items()};rhs[i]=[p//g for p in rhs[i]];ops.append({'kind':'row_divide','row':i,'g':enc(g)})
 columns={}
 for row in R.values():
  for c in row:columns[c]=columns.get(c,0)+1
 choices=[((len(row)-1)*(columns[c]-1),len(row),i,c)for i,row in R.items()for c,p in row.items()if p.degree()==0]
 if not choices:
  candidate=None
  for i,row in sorted(R.items(),key=lambda v:(len(v[1]),min((p.degree()for p in v[1].values()),default=999))):
   g=zero
   for p in row.values():g=g.gcd(p)
   if g and g.degree()==0:candidate=i;break
  if candidate is None:break
  i=candidate;cp=min(R[i],key=lambda j:R[i][j].degree())
  for cq in sorted([j for j in R[i]if j!=cp],key=lambda j:R[i][j].degree()):
   p,q=R[i][cp],R[i][cq];g,a,b=p.xgcd(q)
   if g.degree()>=p.degree():continue
   pd,qd=p//g,q//g
   for row in R.values():
    x,y=row.get(cp,zero),row.get(cq,zero);xx=a*x+b*y;yy=-qd*x+pd*y
    if xx:row[cp]=xx
    elif cp in row:del row[cp]
    if yy:row[cq]=yy
    elif cq in row:del row[cq]
   ops.append({'kind':'column_gcd','p':cp,'q':cq,'a':enc(a),'b':enc(b),'pd':enc(pd),'qd':enc(qd)})
   if g.degree()==0:break
  assert R[i][cp].degree()==0;r,c=i,cp
 else:_,_,r,c=min(choices)
 pivot=R[r][c][0];pr=R[r].copy();pb=rhs[r][:];affected=[]
 for i,row in R.items():
  if i==r or c not in row:continue
  scale=row[c]/pivot;affected.append([i,enc(scale)])
  for j,p in pr.items():
   value=row.get(j,zero)-scale*p
   if value:row[j]=value
   elif j in row:del row[j]
  rhs[i]=[a-scale*b for a,b in zip(rhs[i],pb)]
 ops.append({'kind':'pivot','row':r,'column':c,'pivot':str(pivot),'coefficients':{str(j):enc(p)for j,p in pr.items()},'rhs':[enc(p)for p in pb],'eliminations':affected});del R[r];del rhs[r];pivots+=1
 if count%15==0:
  terms=sum(len(p)for row in R.values()for p in row.values());degree=max((p.degree()for row in R.values()for p in row.values()),default=-1);print('GCD_POLYNOMIAL_UNIT_PREFIX',pivots,'remainingrows',len(R),'terms',terms,'maxdegree',degree,'seconds',time.monotonic()-st,flush=True)
  if terms>800000 or degree>160 or time.monotonic()-st>55:reason='complexity_guard';break
out={'status':'PARTIAL_GCD_UNIT_POLYNOMIAL_ELIMINATION_NOT_FINAL_MEMBERSHIP','unit_pivots':pivots,'remaining_rows':len(R),'remaining_columns':len({j for row in R.values()for j in row}),'operation_count':len(ops),'stop_reason':reason,'seconds':time.monotonic()-st};Path('work/5824_gcd_unit_prefix_report.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True);state={'column_contents':raw['column_contents'],'target_content':raw['target_content'],'R':{str(i):{str(j):enc(p)for j,p in row.items()}for i,row in R.items()},'rhs':{str(i):[enc(p)for p in row]for i,row in rhs.items()},'operations':ops}
with gzip.GzipFile('work/5824_gcd_unit_prefix_state.json.gz','wb',mtime=0)as f:f.write(json.dumps(state,separators=(',',':')).encode())
