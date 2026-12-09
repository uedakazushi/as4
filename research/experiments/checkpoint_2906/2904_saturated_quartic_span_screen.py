from pathlib import Path
import json,time,sys,itertools,sympy as s
from flint import fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta,t,rho=s.symbols('xi eta t rho',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];prime=1009;xx,ee=2,3;mons=[]
for ix in itertools.combinations_with_replacement(range(12),4):
 m=[0]*12
 for j in ix:m[j]+=1
 mons.append(tuple(m))
where={m:k for k,m in enumerate(mons)};inverse={}
def ev(poly):
 out={}
 for m,c in poly.to_dict().items():
  den=int(c.denominator)
  if den not in inverse:inverse[den]=pow(den,-1,prime)
  co=int(c.numerator)*inverse[den]*pow(xx,m[-2],prime)*pow(ee,m[-1],prime)%prime;k=m[:12];out[k]=(out.get(k,0)+co)%prime
 return {m:co for m,co in out.items()if co}
base=[];ss=[]
for ix,p in nn['sources']:
 row=[0]*len(mons)
 for m,co in ev(p).items():row[where[m]]=co
 base.append(row)
 if ix[:6]==tuple(range(6)):ss.append(row)
new=[]
for p in cubics:
 vv=ev(p)
 for k in range(12):
  row=[0]*len(mons)
  for m,co in vv.items():mm=list(m);mm[k]+=1;row[where[tuple(mm)]]=co
  new.append(row)
model=json.loads(Path('work/2887_reduced_B_model.json').read_text());P=ev(nn['SS']);targets=[];labels=[]
for j in range(12):
 if j in[0,9,11]:continue
 expr=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));a=s.diff(expr,t).subs({xi:xx,eta:ee});b=expr.subs({t:0,xi:xx,eta:ee});a=int(a.p)*pow(int(a.q),-1,prime)%prime;b=int(b.p)*pow(int(b.q),-1,prime)%prime;row=[0]*len(mons)
 for m,co in P.items():
  for k,value in[(j,1),(9,-a),(11,-b)]:mm=list(m);mm[k]+=1;col=where[tuple(mm)];row[col]=(row[col]+co*value)%prime
 targets.append(row);labels.append(j)
results=[]
for label,rows in [('SS15_plus_cubic_multiples',ss+new),('full495_plus_cubic_multiples',base+new)]:
 rank=nmod_mat(rows,prime).rank();aug=nmod_mat(rows+targets,prime).rank();answers=[True]*len(targets)if rank==aug else[nmod_mat(rows+[v],prime).rank()==rank for v in targets];print('SATURATED_QUARTIC_POINT_SPAN',label,len(rows),rank,aug,answers,time.monotonic()-start,flush=True);results.append({'source':label,'rows':len(rows),'rank':rank,'augmented_rank':aug,'target_labels':labels,'target_in_span':answers})
Path('work/2904_saturated_quartic_span_screen.json').write_text(json.dumps({'status':'NUMERIC_GF_SATURATED_QUARTIC_TARGET_SCREEN_ONLY','point':[xx,ee],'prime':prime,'results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
