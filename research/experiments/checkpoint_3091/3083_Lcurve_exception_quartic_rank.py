from pathlib import Path
p=Path('work/3068_raw_Lcurve_unit_module.py').read_text();exec(compile(p[:p.index('pending=[')],'Lcurve_sources','exec'))
from flint import nmod_mat
parent=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());extraQ=[(i,transform_polynomial(fmpq_mpoly(q['divided_equation'],ctx)))for i,q in enumerate(parent['nonzero_chart_equations'])if q['compact_degree']==4];X=g[-2];S=g[11];P=transform_polynomial(nn['SS']);forms=[g[3]-g[5],g[1]-g[10]+(3-X)*g[9]+2*(2*X-1)*S,g[4]-g[10]+2*g[9]+(2*X-1)*S,g[7]-g[10]-2*g[9]-3*X*S,g[8]-(X-3)*g[9]+(X+2)*S,g[9]+(X-1)*S];targets=[P*f for f in forms];polys=[r.p for r in sources]+[q for i,q in extraQ]+targets;dds=[q.to_dict()for q in polys];mons=sorted(set(m[:12]for dd in dds for m in dd));prime=1000000007;results=[]
def pivots(E,rank):
 out=[];j=0
 for i in range(rank):
  while not E[i,j]:j+=1
  out.append(j);j+=1
 return out
for xx in [3,391346636,285739304]:
 invs={};power=[pow(xx,i,prime)for i in range(1+max(int(m[-2])for dd in dds for m in dd))];rows=[]
 for dd in dds:
  d={}
  for m,c in dd.items():
   den=int(c.denominator)
   if den not in invs:invs[den]=pow(den,-1,prime)
   mon=m[:12];d[mon]=(d.get(mon,0)+int(c.numerator)*invs[den]*power[int(m[-2])])%prime
  rows.append([d.get(m,0)for m in mons])
 n=len(sources);A=nmod_mat(rows[:n],prime);E,rank=A.rref();cols=pivots(E,rank);B=nmod_mat([[int(E[i,j])for j in range(len(mons))]for i in range(rank)],prime);Q=nmod_mat(rows[n:n+len(extraQ)],prime);T=nmod_mat(rows[-6:],prime)
 def reduce(M):return M-nmod_mat([[int(M[i,j])for j in cols]for i in range(M.nrows())],prime)*B
 RQ=reduce(Q);RT=reduce(T);EQ,qr=RQ.transpose().rref();inds=pivots(EQ,qr);A2=nmod_mat(rows[:n]+[rows[n+i]for i in inds],prime);E2,r2=A2.rref();cols2=pivots(E2,r2);B2=nmod_mat([[int(E2[i,j])for j in range(len(mons))]for i in range(r2)],prime);res=T-nmod_mat([[int(T[i,j])for j in cols2]for i in range(6)],prime)*B2;rec={'xi_mod_prime':xx,'prime':prime,'old_rank':int(rank),'additional_global_quartic_rank':int(qr),'new_rank':int(r2),'old_target_residual_rank':int(RT.rank()),'new_target_residual_rank':int(res.rank()),'selected_additional_global_quartic_indices':[extraQ[i][0]for i in inds]};results.append(rec);print('LQUARTIC_EXCEPTION_RANK',rec,time.monotonic()-start,flush=True);Path('work/3083_Lcurve_exception_quartic_rank.json').write_text(json.dumps({'status':'GF_DIAGNOSTIC_ONLY_NOT_CURVE_PROOF','results':results},indent=2)+'\n')
