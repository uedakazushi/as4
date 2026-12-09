from pathlib import Path
import json,time,sys,itertools,sympy as s
from flint import fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta,t,rho=s.symbols('xi eta t rho',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];prime=1009;xx,ee=3,5;mons=[]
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
extra=json.loads(Path('work/2945_compact5_priority_QQ_Buchberger.json').read_text());extra_rows=[]
for rec in extra['nonzero_chart_equations']:
 poly=fmpq_mpoly(rec['divided_equation'],ctx)
 if rec['compact_degree']!=4:continue
 row=[0]*len(mons)
 for m,co in ev(poly).items():row[where[m]]=co
 extra_rows.append(row)
print('EXTRA_QUARTIC_SPARSE_LIFTS',len(extra_rows),flush=True)
model=json.loads(Path('work/2887_reduced_B_model.json').read_text());P=ev(nn['SS']);targets=[];labels=[]
for j in range(12):
 if j in[0,9,11]:continue
 expr=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));a=s.diff(expr,t).subs({xi:xx,eta:ee});b=expr.subs({t:0,xi:xx,eta:ee});a=int(a.p)*pow(int(a.q),-1,prime)%prime;b=int(b.p)*pow(int(b.q),-1,prime)%prime;row=[0]*len(mons)
 for m,co in P.items():
  for k,value in[(j,1),(9,-a),(11,-b)]:mm=list(m);mm[k]+=1;col=where[tuple(mm)];row[col]=(row[col]+co*value)%prime
 targets.append(row);labels.append(j)
E,rank=nmod_mat(base+new+extra_rows,prime).rref();piv=[];j=0
for i in range(rank):
 while not E[i,j]:j+=1
 piv.append(j);j+=1
Et=nmod_mat(E.tolist()[:rank],prime);BT=nmod_mat(targets,prime);coeff=nmod_mat([[int(BT[i,j])for j in piv]for i in range(len(targets))],prime);res=BT-coeff*Et;RR,rr=res.transpose().rref();targetpiv=[];j=0
for i in range(rr):
 while not RR[i,j]:j+=1
 targetpiv.append(j);j+=1
from sympy.polys.modulargcd import _integer_rational_reconstruction
print('AUGMENTED_QUARTIC_RANK',rank,'target_obstruction_rank',rr,flush=True)
vectors=[]
for f in range(len(targets)):
 if f in targetpiv:continue
 co=[0]*len(targets);co[f]=1
 for i,j in enumerate(targetpiv):co[j]=-int(RR[i,f])%prime
 rec=[_integer_rational_reconstruction(c,prime,s.ZZ)if c else s.QQ.zero for c in co];print('MODEL_LINEAR_COMBINATION_POINT_IN_QUARTIC_SPAN',xx,ee,labels,[str(c)for c in rec],flush=True);vectors.append({'GF_coefficients':co,'rational_proposals':[str(c)for c in rec]})
Path('work/2948_resumed_lift_quartic_target_intersection_'+str(xx)+'_'+str(ee)+'.json').write_text(json.dumps({'status':'POINT_GF_DISCOVERY_ONLY_NO_GLOBAL_NECESSITY','point':[xx,ee],'prime':prime,'labels':labels,'source_rank':rank,'target_obstruction_rank':rr,'target_combinations':vectors,'seconds':time.monotonic()-start},indent=2)+'\n')
