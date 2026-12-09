from pathlib import Path
import json,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('u','t'),ordering='lex');u,t=ctx.gens();z=ctx.constant(0);o=ctx.constant(1)
r=json.load(open('work/5452_main_finite_exception_bound.json'));sets=[[fmpq_mpoly(f,ctx)for f in fs]for fs in r['bad_factor_sets']]
gg={};exec(Path('work/5452_main_finite_exception_bound.py').read_text().split('badsets=')[0],gg);forbidden_t=[fmpq_mpoly(s,ctx)for s in gg['allowedset']if fmpq_mpoly(s,ctx).degrees()[0]==0]
def univar(q):
 assert q.degrees()[0]<=0;d=q.to_dict();return fmpq_poly([d.get((0,j),0)for j in range(int(q.degrees()[1])+1)])
def to_mp(q):return ctx.from_dict({(0,j):co for j,co in enumerate(q.coeffs())if co})
def lc(q):du=int(q.degrees()[0]);return ctx.from_dict({(0,int(ex[1])):co for ex,co in q.to_dict().items()if int(ex[0])==du})
def allowed(q):return any(not divmod(p,to_mp(q))[1]for p in forbidden_t)
cases=[];coverage=[];skips=[]
for fi,f in enumerate(sets[0]):
 jj=next(j for j in [1,2,3]if str(f)not in [str(g)for g in sets[j]])
 coverage.append({'f':str(f),'alternate_model':jj,'g_factors':[str(g)for g in sets[jj]]})
 for gi,g in enumerate(sets[jj]):
  if f.degrees()[0]==0 or g.degrees()[0]==0:
   q=univar(f if f.degrees()[0]==0 else g);q/=q.leading_coefficient()
   if allowed(q):continue
   h=(g if f.degrees()[0]==0 else f)%to_mp(q)
   while h and not divmod(h,u)[1]:h=h//u
   if h.degrees()[0]<=0:skips.append([fi,gi,'vertical_no_u_root']);continue
   # The leading coefficient is nonzero modulo q by construction.
   disc=h.resultant(h.derivative(0),0);etale=bool(univar(disc).gcd(q).degree()==0)
   cases.append({'kind':'vertical','q':list(map(str,q.coeffs())),'h':str(h),'etale':etale,'source':[fi,jj,gi]});continue
  res=f.resultant(g,0);assert res
  for q,mul in univar(res).factor()[1]:
   if q.degree()==0 or allowed(q):continue
   q/=q.leading_coefficient();qm=to_mp(q);ff=f%qm;ggg=g%qm
   while ff and not divmod(ff,u)[1]:ff=ff//u
   while ggg and not divmod(ggg,u)[1]:ggg=ggg//u
   rr=ff.resultant(ggg,0)
   if not rr:
    cases.append({'kind':'unresolved_identical_reduction','q':list(map(str,q.coeffs())),'f':str(ff),'g':str(ggg),'source':[fi,jj,gi]});continue
   qq=univar(rr);valuation=0
   while qq and not (rem:=divmod(qq,q)[1]):qq=qq//q;valuation+=1
   if valuation==0:skips.append([fi,gi,'no_finite_u_over_q',int(q.degree())]);continue
   cases.append({'kind':'simple'if valuation==1 else'multiple','q':list(map(str,q.coeffs())),'f':str(ff),'g':str(ggg),'resultant_valuation':valuation,'source':[fi,jj,gi]})
 print('SOURCE_COMPONENT_ENUMERATED',fi,'cumulativecases',len(cases),time.monotonic()-st,flush=True)
out={'status':'EXACT_FINITE_CLOSED_EXCEPTION_CASE_ENUMERATION','coverage':coverage,'cases':cases,'skips':skips,'case_count':len(cases),'kind_counts':{k:sum(c['kind']==k for c in cases)for k in set(c['kind']for c in cases)},'max_q_degree':max(len(c['q'])-1 for c in cases),'seconds':time.monotonic()-st};Path('work/5466_main_closed_exception_cases.json').write_text(json.dumps(out,indent=2)+'\n');print(out['kind_counts'],'maxq',out['max_q_degree'],time.monotonic()-st,flush=True)
