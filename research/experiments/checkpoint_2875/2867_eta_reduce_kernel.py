from pathlib import Path
import json,time,sympy as s
from sympy.polys.matrices import DomainMatrix as DM
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);data=json.loads(Path('work/2865_reduced_L7_kernel.json').read_text());K=s.QQ.frac_field(xi);R=K.poly_ring(eta);X=R.gens[0];cols=[[R.from_sympy(s.cancel(eta*s.sympify(row[j],locals={'xi':xi,'eta':eta})))for row in data['canonical_kernel']]for j in range(11)];T=[[R.one if i==j else R.zero for i in range(11)]for j in range(11)];steps=[]
def deg(col):return max(p.degree()if p else -1 for p in col)
for iteration in range(40):
 dd=list(map(deg,cols));others=[j for j in range(11)if j!=7];candidates=[]
 for selected,forced in [(others,None),([j for j in others if dd[j]<=dd[7]]+[7],7)]:
  leading=DM([[cols[j][i].get((dd[j],),K.zero)for j in selected]for i in range(66)],(66,len(selected)),K);relations=leading.nullspace().to_list()
  for rel in relations:
   support=[j for j,c in zip(selected,rel)if c]
   if forced is not None:
    if not rel[-1]:continue
    pivot=forced
   else:pivot=max(support,key=lambda j:(dd[j],-j))
   value=rel[selected.index(pivot)];co={j:c/value for j,c in zip(selected,rel)if c and j!=pivot};bad=sum(len(c.denom)>1 for c in co.values());cost=sum(len(c.numer)+len(c.denom)for c in co.values());candidates.append(((bad,cost,-dd[pivot],pivot),pivot,co))
 if not candidates:break
 _,pivot,co=min(candidates,key=lambda t:t[0]);old=dd[pivot];new=list(cols[pivot]);newT=list(T[pivot])
 for j,c in co.items():
  factor=R.convert(c,K)*X**(old-dd[j]);new=[a+factor*b for a,b in zip(new,cols[j])];newT=[a+factor*b for a,b in zip(newT,T[j])]
 assert deg(new)<old,(pivot,old,deg(new));cols[pivot]=new;T[pivot]=newT;assert all(T[j][7]==(R.one if j==7 else R.zero)for j in range(11));steps.append({'pivot':pivot,'old_degree':old,'new_degree':deg(new),'coefficients':{str(j):str(K.to_sympy(c))for j,c in co.items()}});print('PRESERVE_L7_KERNEL_COLUMN_REDUCTION',iteration,pivot,old,deg(new),'degrees',list(map(deg,cols)),time.monotonic()-start,flush=True)
newN=s.Matrix([[s.cancel(R.to_sympy(cols[j][i])/eta)for j in range(11)]for i in range(66)]);tt=s.Matrix([[R.to_sympy(T[j][i])for j in range(11)]for i in range(11)]);oldN=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in data['canonical_kernel']]);assert all(s.cancel(c)==0 for c in newN-oldN*tt);det=s.cancel(tt.det());assert det==1
out={'status':'EXACT_UNIMODULAR_REDUCTION_PRESERVING_L7_COORDINATE','canonical_kernel':[[str(c)for c in row]for row in newN.tolist()],'compact_change':[[str(c)for c in row]for row in tt.tolist()],'determinant':str(det),'preserved_target_variable':7,'new_eta_cleared_degrees':list(map(deg,cols)),'steps':steps,'denominators':sorted({str(s.factor(c.as_numer_denom()[1]))for c in newN}),'seconds':time.monotonic()-start};Path('work/2867_eta_reduced_L7_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_REDUCED_L7_KERNEL_PASS',list(map(deg,cols)),time.monotonic()-start,flush=True)
