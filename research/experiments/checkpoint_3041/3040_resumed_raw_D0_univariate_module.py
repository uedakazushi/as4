from pathlib import Path
base=Path('work/2994_DLC_localized_zero_module.py').read_text();a=base.index('localization_factors=');b=base.index("with gzip.open('work/2992_iterated_cubic.binary.gz'")
prefix=base[:b];old=prefix[a:prefix.index('\nclass Laurent:',a)];prefix=prefix.replace(old,'localization_factors=(g[-2]-2,g[-2]+2,g[-1])')
exec(compile(prefix,'D0_native_arithmetic','exec'))
from flint import fmpq_poly
from copy import deepcopy

def transform_polynomial(p):
 d={}
 for m,c in p.to_dict().items():
  mon=m[:12]+(int(m[-2]+2*m[-1]),0);d[mon]=d.get(mon,fmpq(0))+c/fmpq(4)**int(m[-1])
 return ctx.from_dict(d)
def transform_record(record):return Laurent(transform_polynomial(fmpq_mpoly(record['polynomial'],ctx))*fmpq(4)**(-record['eta_shift']),record['xi_shift']+2*record['eta_shift'])
def oldpivot(p):return tuple(p['monomial'])if p['kind']=='coordinate'else{'weights':[(tuple(m),transform_record(q))for m,q in p['weights']]}
def qpoly(value):
 assert value.e==0 and value.loc[2]==0;terms=value.p.to_dict();assert all(not any(m[:12])and m[-1]==0 for m in terms)
 co=[fmpq(0)]*(1+max((int(m[-2])for m in terms),default=0))
 for m,c in terms.items():co[int(m[-2])]=c
 return fmpq_poly(co)
def nativeq(p):return ctx.from_dict({(0,)*12+(i,0):p[i]for i in range(p.degree()+1)if p[i]})if p else ctx.constant(0)
def univariate_unit_weights(coefficients):
 items=[];seen=set()
 for i,c in enumerate(coefficients):
  if not c:continue
  if c.unit():return[(i,c.inverse_unit())]
  p=qpoly(c);key=str(p/p[p.degree()])
  if key in seen:continue
  seen.add(key);items.append((i,c,p))
 gg=fmpq_poly([]);weights=[]
 for i,c,p in items:
  if not gg:gg=p;weights=[(i,c,fmpq_poly([1]))]
  else:
   d,a,b=gg.xgcd(p);assert a*gg+b*p==d;weights=[(j,v,a*q)for j,v,q in weights if a*q];
   if b:weights.append((i,c,b))
   gg=d
  G=Laurent(nativeq(gg))
  if not G.unit():continue
  inverse=G.inverse_unit();answer=[]
  for j,v,q in weights:
   if not q:continue
   answer.append((j,Laurent(nativeq(q),-v.x,0,tuple(-a for a in v.loc))*inverse))
  assert not(sum((q*coefficients[j]for j,q in answer),zerolp)-one);return answer
 return None

def functional_for(row):
 groups=sorted(row.groups().items(),key=lambda v:(v[1].p.total_degree(),len(v[1].p),v[0]));proof=univariate_unit_weights([c for m,c in groups])
 if proof is None:return None
 pivot={'weights':[(groups[i][0],q)for i,q in proof]};assert not(evaluate(row,pivot)-one);return pivot

with gzip.open('work/2979_native_basis609.binary.gz','rb')as stream:original=pickle.load(stream)
oldfunctional=original['summary']['pivots'][479];assert oldfunctional['kind']=='functional';special_pivots=[]
for j in range(11):
 weights=[]
 for m,q in oldfunctional['weights']:
  mm=list(m);assert mm[11]>=1;mm[11]-=1;mm[j]+=1;weights.append((tuple(mm),transform_record(q)))
 special_pivots.append({'weights':weights})
def scalar_cost(q):
 c=q.p.leading_coefficient();return(max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length()),q.p.total_degree()+abs(q.x)+sum(abs(v)for v in q.loc),len(q.p))
def choose_pivot(eligible):
 candidates=[];search=time.monotonic();small=eligible[:8]
 for j,pivot in enumerate(special_pivots):
  if time.monotonic()-stage>180 or time.monotonic()-search>15:break
  values=[evaluate(r['row'],pivot)for r in small]
  for k,c in enumerate(values):
   if c.unit():
    scale=c.inverse_unit();cost=scalar_cost(scale);candidates.append((cost,small[k]['row']*scale,pivot,{'origin':'source','source':small[k]['source'],'reductions':deepcopy(small[k]['reductions']),'unit_normalization':scale.encode(),'functional_method':'shifted_proved_cubic16_functional'},small[k]))
  weights=univariate_unit_weights(values)
  if weights is not None:
   cost=max(scalar_cost(q)for _,q in weights);parts=[{'source':small[i]['source'],'reductions':deepcopy(small[i]['reductions']),'weight':q.encode()}for i,q in weights];row=sum((q*small[i]['row']for i,q in weights),zerolp);candidates.append((cost,row,pivot,{'origin':'pending_source_combination','parts':parts,'unit_normalization':one.encode(),'functional_method':'column_Bezout_for_shifted_cubic16_functional'},None))
 mons=set(m for rec in small for m in rec['row'].groups());ordered=sorted(mons,key=lambda m:(sum(len(r['row'].coefficient(m).p)for r in small),-sum(bool(r['row'].coefficient(m))for r in small),tuple(-v for v in m)))
 for mon in ordered[:80]:
  if time.monotonic()-stage>180 or time.monotonic()-search>25:break
  values=[r['row'].coefficient(mon)for r in eligible];weights=univariate_unit_weights(values)
  if weights is None:continue
  cost=max(scalar_cost(q)for _,q in weights);parts=[{'source':eligible[i]['source'],'reductions':deepcopy(eligible[i]['reductions']),'weight':q.encode()}for i,q in weights];row=sum((q*eligible[i]['row']for i,q in weights),zerolp);candidates.append((cost,row,mon,{'origin':'pending_source_combination','parts':parts,'unit_normalization':one.encode(),'functional_method':'coordinate_column_univariate_Bezout'},None))
  if cost[0]<5000 and cost[1]<64:break
 if not candidates:return None
 result=min(candidates,key=lambda r:(r[0],len(r[1].p)));print('CLEAN_D0_CHOSEN_PIVOT',result[0],len(result[1].p),result[3]['functional_method'],time.monotonic()-stage,flush=True);return result
from flint import fmpz
import math
source_definitions=[];sources=[];descriptors=[];seen_sources=set()
def normalize_source(p,definition):
 if not p:return
 content=p.term_content().monoms()[0];ep=int(content[-2]);assert content[-1]==0;p=p//g[-2]**ep if ep else p;removed=[]
 for F in localization_factors[:2]:
  k=0
  while p.total_degree()>0:
   q,r=divmod(p,F)
   if r:break
   p=q;k+=1
  removed.append(k)
 coeffs=p.coeffs();den=fmpz(1)
 for q in coeffs:den=den.lcm(q.denominator)
 common=fmpz(0)
 for q in coeffs:common=common.gcd(q.numerator*(den//q.denominator))
 scale=fmpq(den,common)
 if p.leading_coefficient()<0:scale=-scale
 p=p*scale;assert all(q.denominator==1 for q in p.coeffs());key=str(p)
 if key in seen_sources:return
 seen_sources.add(key);sources.append(Laurent(p));descriptors.append({'source':definition,'xi_power_removed':ep,'xi_minus2_power_removed':removed[0],'xi_plus2_power_removed':removed[1],'rational_scale':str(scale)})
for i,(ix,p0)in enumerate(nn['sources']):normalize_source(transform_polynomial(p0),['original_Pf',i])
cubic_input=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities.json');cubic_literal=json.loads(cubic_input.read_text());witness_stream=Path(cubic_literal['witness_stream']);assert hashlib.sha256(witness_stream.read_bytes()).hexdigest()==cubic_literal['witness_stream_sha256'];raw_cubics=[]
with gzip.open(witness_stream,'rt')as stream:
 for rec in map(json.loads,stream):raw_cubics.append(fmpq_mpoly(rec['divided_equation'],ctx))
strict_literal=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_strict_second_saturation.json').read_text());strict_bundle=Path(strict_literal['witness_bundle']);assert hashlib.sha256(strict_bundle.read_bytes()).hexdigest()==strict_literal['witness_bundle_sha256']
with gzip.open(strict_bundle,'rt')as stream:strict_witness=json.load(stream)
raw_cubics.append(fmpq_mpoly(strict_witness['expected_cubic']['polynomial'],ctx));assert len(raw_cubics)==55
for i,p0 in enumerate(raw_cubics):
 p0=transform_polynomial(p0)
 for j in range(12):normalize_source(p0*g[j],['global_cubic_times_variable',i,j])
module_literal=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49.json').read_text());module_bundle=Path(module_literal['witness_bundle']);assert hashlib.sha256(module_bundle.read_bytes()).hexdigest()==module_literal['witness_bundle_sha256']
with gzip.open(module_bundle,'rt')as stream:module_witness=json.load(stream)
for i,rec in enumerate(module_witness['selected_quartic_equations']):assert rec['u11_valuation']==1;normalize_source(transform_polynomial(fmpq_mpoly(rec['divided_equation'],ctx)),['proved_extra_quartic_from616',i])
basis=[];pivots=[];nodes=[]
frequencies={}
for row in sources:
 for m in set(mon[:12]for mon in row.p.monoms()):frequencies[m]=frequencies.get(m,0)+1
def numerical_height(c):
 q=c.p.leading_coefficient();return max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())
def normalization_cost(mon,c):
 h=numerical_height(c);degree=abs(c.x)+sum(abs(v)for v in c.loc)+c.p.total_degree();return(h+4*degree,h,frequencies.get(mon,9999),degree,len(c.p),tuple(-v for v in mon))
with gzip.open('work/3038_D0_univariate_unit_module.binary.gz','rb')as stream:
 cached=pickle.load(stream);assert cached['source_count']==len(sources)and cached['source_descriptors']==descriptors and cached['base_units']==['xi','xi-2','xi+2'];basis=[]
 for i in range(cached['basis_count']):
  packed,x,e,loc=pickle.load(stream);row=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);assert row.e==0 and row.loc[2]==0;basis.append(row)
 pending=[]
 for i in range(len(cached['pending_sources'])):
  rec=pickle.load(stream);packed,x,e,loc=pickle.load(stream);rec['row']=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);pending.append(rec)
 assert pickle.load(stream)['roundtrips_exact']
nodes=cached['basis_DAG'];pivots=[decpivot(v)for v in cached['pivots']];done=set(cached['done_sources']);zero_relations=cached['zero_relations'];stage=time.monotonic();print('RAW_D0_MODULE_RESUME',len(basis),len(pending),len(sources),time.monotonic()-start,flush=True)
def add(row,pivot,node):
 assert row.e==0 and row.loc[2]==0 and all(m[-1]==0 for m in row.p.monoms());assert not(evaluate(row,pivot)-one)and all(not evaluate(row,p)for p in pivots);basis.append(row);pivots.append(pivot);node['pivot']=encpivot(pivot);nodes.append(deepcopy(node))
def save():
 d={'status':'EXACT_D0_HEIGHT_AWARE_XI_XI_MINUS2_UNIT_MODULE_EXPLORATION','selection':'QQ bit height plus parameter degree; known cubic functional and coordinate column Bezout prioritized','base_substitution':'eta=xi²/4','base_units':['xi','xi-2','xi+2'],'omitted_xi_plusminus2_already_excluded_by':'proved three-fiber theorem617','dummy_eta_unused':True,'source_descriptors':descriptors,'source_count':len(sources),'basis_count':len(basis),'basis_DAG':nodes,'pivots':[encpivot(p)for p in pivots],'done_sources':sorted(done),'pending_sources':[r['source']for r in pending],'zero_relations':zero_relations,'seconds':time.monotonic()-stage};Path('work/3040_D0_univariate_unit_module.json').write_text(json.dumps(d,indent=2)+'\n');return d
for passno in range(60):
 before=len(basis);remaining=[]
 for pos,rec in enumerate(pending):
  row=rec['row'];red=rec['reductions'];last=rec['last'];capped=False
  for j in range(last,len(basis)):
   co=evaluate(row,pivots[j])
   if time.monotonic()-stage>180 or(co and len(co.p)*len(basis[j].p)>8_000_000):capped=True;break
   if co:row=row-co*basis[j];red.append([j,co.encode()])
   last=j+1
   if not row:break
   if len(row.p)>120000:capped=True;break
  if not row:zero_relations.append({'source':rec['source'],'reductions':deepcopy(red)});done.add(rec['source'])
  else:
   units=[]if capped else[(m,c)for m,c in row.groups().items()if c.unit()]
   if units:
    mon,co=min(units,key=lambda v:normalization_cost(v[0],v[1]));scale=co.inverse_unit();add(row*scale,mon,{'origin':'source','source':rec['source'],'reductions':red,'unit_normalization':scale.encode()});done.add(rec['source'])
   else:rec.update(row=row,reductions=red,last=last);remaining.append(rec)
  if len(done)and len(done)%25==0:print('D0_UNIT_MODULE_PROGRESS',len(done),len(basis),time.monotonic()-stage,flush=True)
  if time.monotonic()-stage>180:remaining.extend(pending[pos+1:]);break
 pending=remaining;save();print('D0_UNIT_MODULE_PASS',passno+1,len(basis),len(pending),time.monotonic()-stage,flush=True)
 if not pending or time.monotonic()-stage>180:break
 if len(basis)==before:
  eligible=sorted((r for r in pending if r['last']==len(basis)),key=lambda r:len(r['row'].p));selected=choose_pivot(eligible)
  if selected is None:print('HEIGHT_AWARE_D0_BOUNDED_PIVOT_SEARCH_INCONCLUSIVE',len(eligible),flush=True);break
  cost,row,pivot,node,rec=selected;add(row,pivot,node)
  if rec is not None:done.add(rec['source']);pending.remove(rec)
summary=save();cache=Path('work/3040_D0_univariate_unit_module.binary.gz');tmp=Path(str(cache)+'.tmp')
with gzip.open(tmp,'wb',compresslevel=1)as stream:
 pickle.dump(summary,stream,protocol=5)
 for row in basis:
  packed=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(packed,ctx)==row.p;pickle.dump((packed,row.x,row.e,row.loc),stream,protocol=5)
 for rec in pending:
  pickle.dump({k:v for k,v in rec.items()if k!='row'},stream,protocol=5);row=rec['row'];packed=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(packed,ctx)==row.p;pickle.dump((packed,row.x,row.e,row.loc),stream,protocol=5)
 pickle.dump({'roundtrips_exact':True},stream,protocol=5)
tmp.replace(cache);print('D0_UNIT_MODULE_CACHE_SAVED',len(basis),len(pending),time.monotonic()-stage,flush=True)
P=Laurent(transform_polynomial(nn['SS']));t,rho=s.symbols('t rho',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+(g[-2]**2/2+2*g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-2]**2/4)*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11]]
expr=s.expand(s.sympify(model['coordinates'][8],locals={'xi':xi,'eta':eta,'rho':rho}).subs({rho:xi+2*t,eta:xi**2/4}))
def param1(expr):return ctx.from_dict({(0,)*12+(int(m[0]),0):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),xi,domain=s.QQ).terms()})
forms.append(g[8]-param1(s.diff(expr,t))*g[9]-param1(expr.subs(t,0))*g[11]);forms.append(2*g[9]+g[-2]*g[11]);results=[];respath=Path('work/3040_D0_target_residuals.binary.gz');restmp=Path(str(respath)+'.tmp')
with gzip.open(restmp,'wb',compresslevel=1)as stream:
 pickle.dump({'format':'D0_XI_XI_MINUS2_XI_PLUS2_TARGET_RESIDUALS','basis_count':len(basis),'target_count':len(forms)},stream,protocol=5)
 for i,form in enumerate(forms):
  row=P*Laurent(form);trace=[]
  for j,pivot in enumerate(pivots):
   co=evaluate(row,pivot)
   if co:row=row-co*basis[j];trace.append([j,co.encode()])
  packed=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(packed,ctx)==row.p;pickle.dump((packed,row.x,row.e,row.loc),stream,protocol=5);rec={'form':str(form),'membership':not row,'residual_terms':len(row.p),'residual_binary_index':i}
  if not row:rec['reductions']=trace
  results.append(rec);print('AUGMENTED_D0_EXACT_P_LINEAR_TARGET',i,not row,len(row.p),time.monotonic()-stage,flush=True);Path('work/3040_D0_exact_P_linear_targets.json').write_text(json.dumps({'status':'EXACT_D0_UNIT_MODULE_P_LINEAR_REDUCTIONS','base_units':['xi','xi-2','xi+2'],'basis_count':len(basis),'source_span_complete':not pending,'targets':results,'note':'Nonzero residuals stored in trusted scratch binary; only zero-target full traces retained.'},indent=2)+'\n')
 pickle.dump({'roundtrips_exact':True},stream,protocol=5)
restmp.replace(respath)
