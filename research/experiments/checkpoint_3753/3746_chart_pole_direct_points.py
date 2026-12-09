from pathlib import Path
import json,itertools,sympy as sp
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.rings import ring
results=[]
def analyze(K,kval,rr):
 z0,o=K.zero,K.one;ii=K.from_sympy(sp.I);up=[z0,o,ii,z0];um=[z0,o,-ii,z0]
 def mm(v):return[[sum((rr[4*i+j][col]*v[j]for j in range(4)),z0)for i in range(4)]for col in range(6)]
 mu=mm(up);A=DM(mu,(6,4),K);assert A.rank()==3;ann=A.transpose().nullspace().to_list();assert len(ann)==3
 constraints=[[sum((v[col]*sum((rr[4*i+k][col]*um[i]for i in range(4)),z0)for col in range(6)),z0)for k in range(4)]for v in ann];E,piv=DM(constraints,(3,4),K).rref();rows=E.to_list();rank=len(piv);rec={'k':kval,'mixed_constraint_rank':rank,'constraint_rref':[[str(K.to_sympy(c))for c in row]for row in rows[:rank]]};print('CLOSED_MIXED_PLANE',rec,flush=True)
 if rank!=1:results.append(rec);return
 n=rows[0];assert not n[1]and not n[2]
 if n[3]:rho=-n[0]/n[3];point=[{(0,0):o},{(1,0):o},{(0,1):o},{(0,0):rho}];rec['chart']='a1'
 else:assert n[0];point=[{},{(1,0):o},{(0,1):o},{(0,0):o}];rec['chart']='a0_d1'
 def add(a,b):
  out=dict(a)
  for m,c in b.items():
   v=out.get(m,z0)+c
   if v:out[m]=v
   elif m in out:del out[m]
  return out
 def mul(a,b):
  out={}
  for ma,ca in a.items():
   for mb,cb in b.items():
    m=(ma[0]+mb[0],ma[1]+mb[1]);v=out.get(m,z0)+ca*cb
    if v:out[m]=v
    elif m in out:del out[m]
  return out
 def scale(a,c):return{m:v*c for m,v in a.items()if v*c}
 M=[[{}for j in range(6)]for i in range(4)]
 for i in range(4):
  for j in range(6):
   for l in range(4):M[i][j]=add(M[i][j],scale(point[l],rr[4*i+l][j]))
 wedge={():{(0,0):o}}
 for i in range(4):
  out={}
  for cc in itertools.combinations(range(6),i+1):
   q={}
   for k,j in enumerate(cc):
    if wedge.get(cc[:k]+cc[k+1:])and M[i][j]:q=add(q,scale(mul(wedge[cc[:k]+cc[k+1:]],M[i][j]),K.convert(-1 if(i+k)%2 else 1)))
   if q:out[cc]=q
  wedge=out
 polys=list(wedge.values());mons=sorted({m for p in polys for m in p},key=lambda m:(-sum(m),-m[0],-m[1]));EM,ps=DM([[p.get(m,z0)for m in mons]for p in polys],(len(polys),len(mons)),K).rref();basis=[{m:c for m,c in zip(mons,row)if c}for row in EM.to_list()if any(row)];rec['minor_polynomial_count']=len(polys);rec['minor_span_rank']=len(ps);rec['monomial_count']=len(mons)
 linear=[p for p in basis if all(sum(m)<=1 for m in p)]
 if any(p.get((0,0))and len(p)==1 for p in linear):rec['status']='POINT_CHART_EMPTY_BY_CONSTANT_MINOR_SPAN';results.append(rec);print('DIRECT_POINT_RESULT',rec,flush=True);return
 lines=[p for p in linear if p.get((1,0))or p.get((0,1))]
 if not lines:rec['status']='NO_LINEAR_POINT_EQUATION_FOUND';results.append(rec);print('DIRECT_POINT_RESULT',rec,flush=True);return
 line=lines[0]
 if not line.get((1,0)):
  polys=[{(b,a):c for(a,b),c in p.items()}for p in polys];line={(b,a):c for(a,b),c in line.items()};rec['swap_b_c']=True
 else:rec['swap_b_c']=False
 ell0=-line.get((0,0),z0)/line[(1,0)];ell1=-line.get((0,1),z0)/line[(1,0)];PR,zz=ring('zz',K);G=PR.zero
 for p in polys:
  out={}
  for (a,b),c in p.items():
   for u in range(a+1):out[b+u]=out.get(b+u,z0)+c*K.convert(sp.binomial(a,u))*ell0**(a-u)*ell1**u
  q=PR.from_dict({(j,):c for j,c in out.items()if c})
  if q:G=q if not G else G.gcd(q)
 G=G.monic()if G else G;rec['status']='DIRECT_POINT_CHART_GCD';rec['gcd_degree']=G.degree()if G else None;rec['ell0']=[str(c)for c in ell0.to_list()];rec['ell1']=[str(c)for c in ell1.to_list()];rec['gcd_coefficients']={str(m[0]):[str(q)for q in c.to_list()]for m,c in G.to_dict().items()}if G else{};rec['field_minpoly']=[str(c)for c in K.mod.to_list()];results.append(rec);print('DIRECT_POINT_RESULT',rec,flush=True)
s=Path('work/3743_chart_pole_closed_degree3.py').read_text();s=s.replace("records.append(record);print('CLOSED_CHART_POLE_DEGREE3',record,flush=True)","records.append(record);analyze(K,kval,rr)");exec(compile(s,'closed_original_relation_models','exec'));Path('work/3746_chart_pole_direct_points.json').write_text(json.dumps({'status':'EXACT_DIRECT_CLOSED_POINT_CONDITIONS','records':results},indent=2)+'\n')
