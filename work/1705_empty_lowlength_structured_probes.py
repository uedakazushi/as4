import sys,json,sympy as s,time
from pathlib import Path
from itertools import combinations,product
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
start=time.monotonic();a,b,c,d=Y;models={
'empty_lopsided':[a*a,b*b,c*c,d*d,a*b,a*c],
'empty_crosssum':[a*a,b*b,c*c,d*d,a*b+c*d,a*c+b*d],
'empty_tiltedCI':[a*a+b*c,b*b+c*d,c*c+a*d,d*d+a*b,a*b,a*c],
'empty_crossgeneral':[a*a,b*b,c*c,d*d,a*b+2*c*d,a*c+3*b*d],
'one_monomial':[a*b,a*c,a*d,b*b,c*c,d*d],
'one_coupled':[a*b+b*c,a*c+b*d,a*d+c*d,b*b+c*d,c*c+b*d,d*d+b*c],
'one_other':[a*b+c*c,a*c+b*b,a*d+c*d,b*c,b*d,d*d],
'reduced2_A_m':[a*b+c*c,a*c,a*d+c*c,b*c,b*d,d*d],
'reduced2_A_mp':[a*b+c*c,a*c,a*d+c*c,b*c,b*d+c*c,d*d],
'reduced2_A_nq':[a*b+c*c,a*c,a*d+c*d,b*c,b*d+c*d,d*d],
'reduced2_A_mq':[a*b+c*c,a*c,a*d+c*c,b*c,b*d+c*d,d*d],
'fat2_A_mq':[b*b+c*c,a*c,a*d+c*c,b*c,b*d+c*d,d*d]}
def hilbert(qs):
 G=s.groebner(qs,*Y,order='grevlex',domain=s.QQ);leads=[tuple(p.LM(order=G.order).exponents)for p in G.polys];return[sum(sum(mon)==n and not any(all(x>=y for x,y in zip(mon,lm))for lm in leads)for mon in product(range(n+1),repeat=4))for n in range(6)]
def affine_lengths(qs):
 out=[]
 for x in Y:
  vs=[y for y in Y if y!=x];G=s.groebner([s.expand(q.subs(x,1))for q in qs],*vs,order='grevlex',domain=s.QQ)
  if len(G.polys)==1 and G.polys[0].as_expr()==1:out.append(0);continue
  if not G.is_zero_dimensional:out.append('positive');continue
  leads=[tuple(p.LM(order=G.order).exponents)for p in G.polys];bounds=[min(mon[j]for mon in leads if mon[j]and all(mon[k]==0 for k in range(3)if k!=j))for j in range(3)];out.append(sum(not any(all(x>=y for x,y in zip(mon,lm))for lm in leads)for mon in product(*(range(b)for b in bounds))))
 return out
out=[];folder=Path('work/1705_empty_lowlength_structured_probes');folder.mkdir(exist_ok=True);ss=[j for j,(a,b)in enumerate(combinations(range(12),2))if b<6]
for name,qs in models.items():
 H=hilbert(qs);geometry=affine_lengths(qs);D=reconstruct(qs,False);N=D['kernel'];P=s.factor(D['SS_Pfaffian']);r={'model':name,'quadrics':list(map(str,qs)),'commutative_H0through5':H,'affine_chart_lengths':geometry,'full_kernel_dimension':N.cols,'SSimage_rank':N[ss,:].rank(),'SS_Pfaffian':s.sstr(P),'kernel':[[str(co)for co in row]for row in N.tolist()]};(folder/(name+'.json')).write_text(json.dumps(r,indent=2)+'\n');out.append({k:v for k,v in r.items()if k!='kernel'});print('EXACT_PROBE',name,'H',H,'CHARTS',geometry,'KERNEL',N.cols,'SSIMAGE',r['SSimage_rank'],'PFZERO',P==0,'SEC',time.monotonic()-start,flush=True);Path('work/1705_empty_lowlength_structured_probes_report.json').write_text(json.dumps(out,indent=2)+'\n')
