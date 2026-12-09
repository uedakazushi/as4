from pathlib import Path
import json,importlib,time
from flint import fmpq_poly,fmpq
m=importlib.import_module('8218_univariate_quotient_lift');data=json.load(open('work/8285_primitive_linear_rows_large_numerators.json'));start=time.monotonic()
def uni(p):
 assert all(b==0 for a,b in p.to_dict());d=p.to_dict();return fmpq_poly([d.get((a,0),0)for a in range(max((a for a,b in d),default=0)+1)])
def quotient_numerator(p,A,B):
 degree=max((b for a,b in p.to_dict()),default=0);result=fmpq_poly([])
 for(a,b),q in p.to_dict().items():result+=fmpq_poly([0]*a+[q])*(-B)**b*A**(degree-b)
 return result,degree
out=[]
for w in sorted({r['word']for r in data['records']}):
 rr=[r for r in data['records']if r['word']==w];by={r['source']:r for r in rr};nc=m.poly(by[178]['N']);d=nc.to_dict();A=fmpq_poly([d.get((a,1),0)for a in range(3)]);B=fmpq_poly([d.get((a,0),0)for a in range(3)]);gg,u,v=A.xgcd(B);assert gg.degree()==0
 images=[quotient_numerator(f,A,B)[0]for f in m.SF];assert all(images)
 G=fmpq_poly([]);steps=[]
 rr.sort(key=lambda r:(len(r['N']),r['source']))
 for r in rr:
  if r['source']==178:continue
  F,degree=quotient_numerator(m.poly(r['N']),A,B)
  if not F:continue
  new=G.gcd(F)
  if G and new==G:continue
  G=new;rest=G;strips=[]
  for i,P in enumerate([A]+images):
   if P.degree()<=0:continue
   count=0
   while rest.degree()>=P.degree():
    q,rem=divmod(rest,P)
    if rem:break
    rest=q;count+=1
   strips.append([i-1,count])
  # Image polynomials can split; saturate by gcd, not only whole-polynomial divisibility.
  saturated=G
  changed=True
  while changed:
   changed=False
   for P in [A]+images:
    gg=saturated.gcd(P)
    if gg.degree()>0:saturated=divmod(saturated,gg)[0];changed=True
  item=dict(source=r['source'],N_terms=len(r['N']),tau_degree=degree,quotient_degree=F.degree(),gcd_degree=G.degree(),gcd=str(G),saturated_gcd_degree=saturated.degree(),saturated_gcd=str(saturated));steps.append(item)
  print('LINEAR_QUOTIENT_STEP',w,r['source'],degree,F.degree(),G.degree(),saturated.degree(),flush=True)
  if saturated.degree()==0:break
 out.append(dict(word=w,carrier=178,carrier_N=by[178]['N'],A=str(A),B=str(B),ordinary_coprime=True,steps=steps,unit_ideal_detected=bool(steps and steps[-1]['saturated_gcd_degree']==0)))
Path('work/8286_general_linear_quotient_diagnostic.json').write_text(json.dumps(dict(status='DIAGNOSTIC_EXACT_UNIVARIATE_QUOTIENT_GCD_EXPLICIT_R_LIFTS_PENDING',input_raw_sha256=data['input_raw_sha256'],rows=out,seconds=time.monotonic()-start,matrix_operation_applied=False),indent=2,default=lambda a:int(a))+'\n')
