"""Three exceptional original fibers via exact P-linear closure identities.

Replay the original kernel/global seventeen cubics, then all supplied QQ
polynomial identities. No sampling, Dixon solve, Groebner calculation or scratch
cache is used. Prior all-closed AS, full moduli and zero-chart theorems are pinned.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys,sympy as s
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_eta1_three_exceptional_fibers'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['strict_cubic_verifier','strict_cubic_input','family_input','proved_AS_dependency','proved_moduli_dependency','zero_chart_dependency','witness_bundle']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
for key in ['proved_AS_dependency','proved_moduli_dependency','zero_chart_dependency']:assert json.loads((ROOT/literal[key]).read_text())['status'].startswith('PASS')
with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:witness=json.load(st)
cp=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_strict_second_saturation_certificate.json';previous=cp.read_bytes()
try:v=runpy.run_path(str(ROOT/literal['strict_cubic_verifier']))
finally:cp.write_bytes(previous)
base=v['v'];raw=[p for ix,p in base['native']['sources']];rawC=[b.p for b in base['B']]+[base['decode'](v['witness']['expected_cubic']).p];assert len(rawC)==17;family=json.loads((ROOT/literal['family_input']).read_text());results=[]
for case in witness['points']:
 point=fmpq(case['point'][0]);assert case['point'][1]=='1'and point in [fmpq(2),fmpq(-2),fmpq(-5,2)];ctx=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(12)),ordering='lex')
 def atpoint(p):
  d={}
  for m,c in p.to_dict().items():mon=m[:12];d[mon]=d.get(mon,fmpq(0))+c*point**m[-2]
  return ctx.from_dict(d)
 pfs=[atpoint(p)for p in raw];cubics=[atpoint(p)for p in rawC];P=atpoint(base['native']['SS']);embedding=fmpq_mat(12,12,[int(i==j)for i in range(12)for j in range(12)]);S_zero=False;identities=0
 for stage in case['iterations']:
  n=embedding.ncols();gens=ctx.gens();assert n==stage['compact_variables'];assert P;source=[];desc=[];seen=set()
  for i,p in enumerate(pfs):
   if not p:continue
   co=p.leading_coefficient();q=p/co
   if str(q)not in seen:source.append(q);desc.append(['original_Pf',i,str(co)]);seen.add(str(q))
  for i,p in enumerate(cubics):
   if not p:continue
   for j in range(n):
    q=p*gens[j];co=q.leading_coefficient();q=q/co
    if str(q)not in seen:source.append(q);desc.append(['global_cubic_times_variable',i,j,str(co)]);seen.add(str(q))
  assert desc==stage['source_descriptors']and len(source)==stage['source_count'];L=[];pivots=[]
  for rec in stage['planes']:
   lam=[fmpq(q)for q in rec['linear_coefficients']];assert len(lam)==n;form=sum((q*gens[j]for j,q in enumerate(lam)),ctx.constant(0));answer=ctx.constant(0)
   for j,qs in rec['source_witness']:assert 0<=j<len(source);answer=answer+fmpq(qs)*source[j]
   assert answer==P*form;L.append(lam);pivots.append(next(j for j,q in enumerate(lam)if q));identities+=1
  assert len(L)==stage['plane_count']and pivots==sorted(set(pivots));assert all(L[i][j]==int(i==k)for i in range(len(L))for k,j in enumerate(pivots));assert all(all(not L[i][j]for j in range(pivots[i]))for i in range(len(L)))
  if n-1 in pivots:
   i=pivots.index(n-1);assert L[i]==[fmpq(0)]*(n-1)+[fmpq(1)];S_zero=True;break
  free=[j for j in range(n)if j not in pivots];E=fmpq_mat(n,len(free))
  for j,f in enumerate(free):E[f,j]=1
  for i,pivot in enumerate(pivots):
   for j,f in enumerate(free):E[pivot,j]=-L[i][f]
  embedding=embedding*E;newctx=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(len(free))),ordering='lex');gg=newctx.gens();linear=[sum((E[i,j]*gg[j]for j in range(len(free))),newctx.constant(0))for i in range(n)];pfs=[p.compose(*linear)for p in pfs];cubics=[p.compose(*linear)for p in cubics];P=P.compose(*linear);ctx=newctx
 assert [[str(embedding[i,j])for j in range(embedding.ncols())]for i in range(12)]==case['final_embedding'];assert all(embedding[11,j]==int(j==embedding.ncols()-1)for j in range(embedding.ncols()))
 if point==2:assert S_zero;conclusion='NO_ORIGINAL_P_S_UNIT_CANDIDATE'
 elif point==-2:assert not P;conclusion='NO_ORIGINAL_P_S_UNIT_CANDIDATE'
 else:
  assert embedding.ncols()==1 and P and not any(pfs)and not any(cubics);assert P.degrees()==(3,);values=s.Matrix([s.Rational(str(embedding[i,0]))for i in range(12)]);u=base['T'].subs(base['xi'],s.Rational(-5,2))*values;x,r=s.symbols('x r',real=True);known=s.Matrix([s.cancel(s.sympify(q,locals={'x':x,'r':r}).subs({x:-s.Rational(5,2),r:-s.Rational(3,2)}))for q in family['u']]);assert u==known and known[11]==1;delta=s.cancel((r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8)).subs({x:-s.Rational(5,2),r:-s.Rational(3,2)}));assert delta==-2592;conclusion='UNIQUE_ORIGINAL_PROJECTIVE_CANDIDATE_IS_PROVED_B_MINUS5OVER2_MINUS3OVER2'
 results.append({'x':str(point),'y':'1','necessary_plane_stages':[stage['plane_count']for stage in case['iterations']],'exact_QQ_membership_identities':identities,'conclusion':conclusion,'AS_isomorphism_classes':1 if point==fmpq(-5,2)else 0,'Aut_gr':'Gm'if point==fmpq(-5,2)else None});print('ORIGINAL_EXCEPTIONAL_FIBER_QQ_PASS',str(point),identities,time.monotonic()-start,flush=True)
assert len(results)==3;report={'status':'PASS_COMPLETE_THREE_ORIGINAL_ETA1_EXCEPTIONAL_AS_FIBERS','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'original_Pfaffians_rebuilt':495,'globally_valid_cubics_used':17,'DLC_units_not_assumed':True,'points':results,'unique_family_canonical_invariants':['5/3','-27/8'],'nonzero_family_delta':'-2592','zero_chart_AS_excluded_by':'proved global u11zero theorem, since x is nonzero at all three points','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['These are exactly three original projection fibers, not the full eta=1 line or the three entire boundary curves.','Original general nonzero-chart coverage, independent audit, novelty research and global AS4 classification remain open.'],'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'])
