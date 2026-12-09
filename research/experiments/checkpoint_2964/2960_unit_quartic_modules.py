from pathlib import Path
import json,time,sys,sympy as s
from flint import fmpq,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();raw=[p for ix,p in nn['sources']];zero=[];norm=[]
for p in raw:
 z=ctx.from_dict({m:c for m,c in p.to_dict().items()if m[11]==0});ep=int(min(m[-1]for m in z.to_dict()));z=z//g[-1]**ep;lc=z.leading_coefficient();zero.append(z/lc);norm.append((ep,lc))
K=max(a for a,b in norm);full=[p*g[-1]**(K-ep)/lc for p,(ep,lc)in zip(raw,norm)]
class Laurent:
 __slots__=('p','x','e','cache')
 def __init__(self,p,x=0,e=0):
  self.cache=None
  if not p:self.p=p;self.x=0;self.e=0;return
  content=p.term_content().monoms()[0];a=int(content[-2]);b=int(content[-1]);self.p=p if not(a or b)else p//(g[-2]**a*g[-1]**b);self.x=int(x+a);self.e=int(e+b)
 def __bool__(self):return bool(self.p)
 def __neg__(self):return Laurent(-self.p,self.x,self.e)
 def __add__(self,other):
  if not self:return other
  if not other:return self
  a=min(self.x,other.x);b=min(self.e,other.e);p=self.p*g[-2]**(self.x-a)*g[-1]**(self.e-b)+other.p*g[-2]**(other.x-a)*g[-1]**(other.e-b);return Laurent(p,a,b)
 def __sub__(self,other):return self+-other
 def __mul__(self,other):return Laurent(self.p*other.p,self.x+other.x,self.e+other.e)
 def groups(self):
  if self.cache is None:
   dd={}
   for m,c in self.p.to_dict().items():dd.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
   self.cache={m:Laurent(ctx.from_dict(co),self.x,self.e)for m,co in dd.items()}
  return self.cache
 def coefficient(self,m):
  if self.cache is not None:return self.cache.get(m,zerolp)
  if not self.p:return zerolp
  low=0;high=len(self.p)
  while low<high:
   middle=(low+high)//2;prefix=self.p.monomial(middle)[:12]
   if prefix>m:low=middle+1
   else:high=middle
  dd={}
  while low<len(self.p):
   monomial=self.p.monomial(low)
   if monomial[:12]!=m:break
   dd[(0,)*12+monomial[-2:]]=self.p.coefficient(low);low+=1
  return Laurent(ctx.from_dict(dd),self.x,self.e)if dd else zerolp
 def unit(self):return bool(self.p)and len(self.p)==1 and next(iter(self.p.to_dict()))==(0,)*14
 def inverse_unit(self):
  assert self.unit();return Laurent(ctx.constant(1/self.p.leading_coefficient()),-self.x,-self.e)
 def encode(self):return {'polynomial':str(self.p),'xi_shift':self.x,'eta_shift':self.e}
zerolp=Laurent(ctx.constant(0));one=Laurent(ctx.constant(1))
import gzip,hashlib

import os,subprocess
from flint import fmpq_mpoly_ctx
pc3=fmpq_mpoly_ctx.get(('xi','eta','z'),ordering='lex')
bez_env=os.environ.copy();bez_env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';bez_env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def bezout_unit_pivot(pending,basis,pivots,tag,iteration):
 eligible=[r for r in pending if r['last']==len(basis)]
 if not eligible:return None
 columns=set(m for rec in eligible for m in rec['row'].groups());columns=sorted(columns,key=lambda m:(-sum(bool(rec['row'].coefficient(m))for rec in eligible),sum(len(rec['row'].coefficient(m).p)for rec in eligible)));attempts=[]
 def ser(p):return '+'.join('('+str(c)+')'+('*(xi^'+str(m[-2])+')'if m[-2]else'')+('*(eta^'+str(m[-1])+')'if m[-1]else'')for m,c in p.to_dict().items())or'0'
 for col in columns:
  coeffs=[];seen=set();gg=None
  for k,rec in enumerate(eligible):
   c=rec['row'].coefficient(col)
   if not c:continue
   lc=c.p.leading_coefficient();p=c.p/lc
   if str(p)in seen:continue
   seen.add(str(p));coeffs.append((k,c,lc,p));gg=p if gg is None else gg.gcd(p)
  if gg is None or gg.total_degree()>0:continue
  number=len(attempts);path=Path('work/2960_'+tag+'_bezout_'+str(iteration)+'_'+str(number)+'.sing');source='ring R=0,(xi,eta,z),dp;short=0;ideal J='+','.join(ser(v[3])for v in coeffs)+',z*xi*eta-1;ideal G=std(J);if(ncols(G)==1 && G[1]==1){ideal H=1;matrix U=lift(J,H);poly check=0;int j;for(j=1;j<=ncols(J);j++){check=check+J[j]*U[j,1];}if(check!=1){ERROR("Invalid Bezout lift");}print("MODULE_COLUMN_BEZOUT_UNIT_PASS");for(j=1;j<ncols(J);j++){printf("BEZ_COEF %s %s",j,string(U[j,1]));}}else{print("MODULE_COLUMN_PROPER_IDEAL");}quit;\n';path.write_text(source)
  try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=bez_env,text=True,capture_output=True,timeout=10)
  except subprocess.TimeoutExpired:attempts.append({'column':list(map(int,col)),'status':'TIMEOUT'});continue
  valid=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());unit=valid and'MODULE_COLUMN_BEZOUT_UNIT_PASS'in rr.stdout.splitlines();attempts.append({'column':list(map(int,col)),'status':'UNIT'if unit else'PROPER_OR_ERROR','output':rr.stdout,'stderr':rr.stderr});print('MODULE_BEZOUT_COLUMN_RESULT',tag,iteration,number,len(coeffs),unit,time.monotonic()-start,flush=True)
  if unit:
   qlist={}
   for line in rr.stdout.splitlines():
    if not line.startswith('BEZ_COEF '):continue
    _,h,p=line.split(' ',2);u=zerolp
    for m,c in fmpq_mpoly(p,pc3).to_dict().items():u=u+Laurent(ctx.constant(c),int(m[0]-m[2]),int(m[1]-m[2]))
    k,c,lc,_=coeffs[int(h)-1];qlist[k]=u*Laurent(ctx.constant(1/lc),-c.x,-c.e)
   combo=zerolp;check=zerolp;witness=[]
   for k,q in qlist.items():combo=combo+q*eligible[k]['row'];check=check+q*eligible[k]['row'].coefficient(col);witness.append({'source':eligible[k]['source'],'source_reductions':eligible[k]['reductions'],'coefficient':q.encode()})
   assert not(check-one);assert not(combo.coefficient(col)-one);reference=combo.groups();assert all(not reference.get(m,zerolp)for m in pivots)
   return combo,col,{'origin':'verified_Bezout_column_unit','pending_source_combinations':witness,'Bezout_source':source,'Bezout_output':rr.stdout,'coefficient_column':list(map(int,col)),'attempts':attempts}
  if len(attempts)>=6:break
 return None

def module_basis(sources,tag,seconds):
 stage=time.monotonic();basis=[];pivots=[];nodes=[];zeros=[];done=set();frequencies={};pending=[{'source':i,'row':row,'reductions':[],'last':0}for i,row in sorted(enumerate(sources),key=lambda z:len(z[1].p))]
 for row in sources:
  for mon in set(m[:12]for m in row.p.to_dict()):frequencies[mon]=frequencies.get(mon,0)+1
 def height(c):
  q=c.p.leading_coefficient();return max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())
 def save():
  data={'status':'EXACT_LAURENT_UNIT_ROW_MODULE_EXPLORATION','scope':'Only xi*eta inverted, all pivots Laurent-monomial units. Source constraints are necessary on original u11-nonzero chart. No completeness assertion.','source_count':len(sources),'basis_count':len(basis),'pivots':[[int(a)for a in m]for m in pivots],'basis_DAG':nodes,'zero_row_relations':zeros,'done_sources':sorted(done),'pending_sources':sorted(set(range(len(sources)))-done),'seconds':time.monotonic()-stage};Path('work/2960_'+tag+'_module.json').write_text(json.dumps(data,indent=2)+'\n');return data
 for passno in range(16):
  before=len(basis);remaining=[]
  for position,rec in enumerate(pending):
   r=rec['row'];rr=rec['reductions'];capped=False;next_index=rec['last']
   for j in range(rec['last'],len(basis)):
    c=r.coefficient(pivots[j])
    if time.monotonic()-stage>seconds or(c and len(c.p)*len(basis[j].p)>500000):capped=True;break
    if c:r=r-c*basis[j];rr.append([j,c.encode()])
    next_index=j+1
    if not r:break
    if len(r.p)>40000:capped=True;break
   if not r:zeros.append({'source':rec['source'],'reductions':rr});done.add(rec['source'])
   else:
    units=[]if capped else[(m,c)for m,c in r.groups().items()if c.unit()]
    if not units:rec.update(row=r,reductions=rr,last=(next_index if capped else len(basis)));remaining.append(rec)
    else:
     m,c=min(units,key=lambda v:(height(v[1]),frequencies.get(v[0],9999),abs(v[1].x)+abs(v[1].e),v[0]));scale=c.inverse_unit();r=r*scale;assert not(r.coefficient(m)-one);basis.append(r);pivots.append(m);nodes.append({'source':rec['source'],'reductions':rr,'unit_normalization':scale.encode()});done.add(rec['source'])
   if len(done)%25==0:print('UNIT_MODULE_PROGRESS',tag,len(done),len(basis),len(remaining),time.monotonic()-stage,flush=True);save()
   if time.monotonic()-stage>seconds:remaining.extend(pending[position+1:]);break
  pending=remaining;save();print('UNIT_MODULE_PASS_DONE',tag,passno+1,len(basis),len(pending),time.monotonic()-stage,flush=True)
  if not pending or time.monotonic()-stage>seconds:break
  if len(basis)==before:
   found=bezout_unit_pivot(pending,basis,pivots,tag,passno)
   if found is None:break
   row,pivot,proof=found;basis.append(row);pivots.append(pivot);nodes.append(proof);save();print('VERIFIED_BEZOUT_UNIT_BASIS_ROW_ADDED',tag,len(basis),len(row.p),time.monotonic()-stage,flush=True)
 data=save()
 with gzip.open('work/2960_'+tag+'_cache.json.gz','wt',compresslevel=3)as stream:json.dump({'basis':[p.encode()for p in basis],'summary':data},stream)
 return basis,pivots,data
cubic_input=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubic_sources=[Laurent(fmpq_mpoly(rec['divided_equation'],ctx))for rec in cubic_input['nonzero_chart_equations']];B3,p3,m3=module_basis(cubic_sources,'cubic',30);print('EXACT_CUBIC_UNIT_BASIS_STAGE',len(B3),len(m3['pending_sources']),time.monotonic()-start,flush=True)
if m3['pending_sources']:
 original_basis=B3.copy()
 for index in m3['pending_sources']:
  row=cubic_sources[index]
  for j,pivot in enumerate(p3):
   c=row.coefficient(pivot)
   if c:row=row-c*original_basis[j]
  if row:B3.append(row)
 print('CUBIC_SPANNING_ROWS_WITH_UNRESOLVED_NONUNIT_PIVOTS',len(B3),len(m3['pending_sources']),flush=True)
quartic_sources=[];descriptors=[]
for i,p in enumerate(raw):
 ep=int(min(m[-1]for m in p.to_dict()));p=p//g[-1]**ep;quartic_sources.append(Laurent(p));descriptors.append(['original_Pf',i,ep])
for i,p in enumerate(B3):
 for j in range(12):quartic_sources.append(p*Laurent(g[j]));descriptors.append(['proved_cubic_unit_basis',i,j])
extra=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());selected=[]
for rec in selection['selected']:
 i=rec['equation_index'];quartic_sources.append(Laurent(fmpq_mpoly(extra['nonzero_chart_equations'][i]['divided_equation'],ctx)));descriptors.append(['proved_extra_quartic',i]);selected.append({'index':i,'equation':extra['nonzero_chart_equations'][i]['divided_equation']})
Path('work/2960_quartic_source_descriptors.json').write_text(json.dumps({'scope':'OriginalPf plus permanentcubicnecessarymodule plus13fullQQDAGverifiedquarticnecessities','descriptors':descriptors,'selected_extra_quartics':selected},indent=2)+'\n');B4,p4,m4=module_basis(quartic_sources,'quartic',150)
P=nn['SS'];ep=int(min(m[-1]for m in P.to_dict()));P=P//g[-1]**ep;rho,t=s.symbols('rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());target_records=[];forms={};residuals={}
def param(poly):return ctx.from_dict({(0,)*12+m:fmpq(str(c))for m,c in s.Poly(poly,xi,eta,domain=s.QQ).terms()})
for j in [1,2,3,4,5,6,7,8,10]:
 expr=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));a=s.diff(expr,t);b=expr.subs(t,0);L=g[j]-param(a)*g[9]-param(b)*g[11];r=Laurent(P*L);rr=[]
 for k,pivot in enumerate(p4):
  c=r.coefficient(pivot)
  if c:r=r-c*B4[k];rr.append([k,c.encode()])
 forms[j]=L;residuals[j]=r;target_records.append({'defect':j,'linear_form':str(L),'reduction':rr,'residual':r.encode(),'membership':not r});print('GLOBAL_LAURENT_P_LINEAR_TARGET',j,not r,len(r.p),time.monotonic()-start,flush=True)
combos=[]
for a,b in [(4,1),(3,5),(6,5),(7,1),(10,1)]:
 r=residuals[a]-residuals[b];combos.append({'defect_difference':[a,b],'linear_form':str(forms[a]-forms[b]),'membership':not r,'residual_terms':len(r.p)});print('GLOBAL_LAURENT_P_LINEAR_DIFFERENCE',a,b,not r,len(r.p),flush=True)
Path('work/2960_global_P_linear_targets.json').write_text(json.dumps({'status':'EXACT_LAURENT_ROW_REDUCTION_TARGET_CHECKS','scope':'All xi*eta*P*u11 nonzero original candidates; no generic-point inference used. Zero residuals prove corresponding linear necessities, nonzero residuals are inconclusive.','quartic_module_complete_source_span':not m4['pending_sources'],'quartic_basis_count':len(B4),'P_eta_power_removed':ep,'targets':target_records,'differences':combos,'seconds':time.monotonic()-start},indent=2)+'\n')
