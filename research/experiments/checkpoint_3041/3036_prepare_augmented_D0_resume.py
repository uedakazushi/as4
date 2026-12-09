from pathlib import Path
p=Path('work/3033_D0_height_aware_both_exception_units.py').read_text();a=p.index("pending=[{'source':i,'row':p");b=p.index('def add(',a)
load='''with gzip.open('work/3033_D0_univariate_unit_module.binary.gz','rb')as stream:
 cached=pickle.load(stream);basis=[]
 for i in range(cached['basis_count']):
  packed,x,e,loc=pickle.load(stream);basis.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc))
 pending=[]
 for i in range(len(cached['pending_sources'])):
  rec=pickle.load(stream);packed,x,e,loc=pickle.load(stream);rec['row']=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);pending.append(rec)
 assert pickle.load(stream)['roundtrips_exact']
assert len(basis)==610;nodes=cached['basis_DAG'];pivots=[decpivot(v)for v in cached['pivots']];descriptors=cached['source_descriptors'];done=set(cached['done_sources']);zero_relations=cached['zero_relations'];assert len(sources)==188
module_input=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49.json');module_literal=json.loads(module_input.read_text());bundle=Path(module_literal['witness_bundle']);assert hashlib.sha256(bundle.read_bytes()).hexdigest()==module_literal['witness_bundle_sha256']
with gzip.open(bundle,'rt')as stream:original_witness=json.load(stream)
assert len(original_witness['selected_quartic_equations'])==13
for i,rec in enumerate(original_witness['selected_quartic_equations']):
 assert rec['u11_valuation']==1 and rec['compact_degree']==4
 row=Laurent(transform_polynomial(fmpq_mpoly(rec['divided_equation'],ctx)));j=len(sources);sources.append(row);descriptors.append(['proved_extra_quartic_from616',i]);pending.append({'source':j,'row':row,'reductions':[],'last':0})
assert len(sources)==len(descriptors)==201 and set(done).isdisjoint(r['source']for r in pending)and set(done)|{r['source']for r in pending}==set(range(201));pending.sort(key=lambda r:len(r['row'].p));frequencies={}
for row in sources:
 for m in set(mon[:12]for mon in row.p.monoms()):frequencies[m]=frequencies.get(m,0)+1
stage=time.monotonic();print('AUGMENTED_D0_MODULE_RESUME',len(basis),len(pending),len(sources),time.monotonic()-start,flush=True)
'''
p=p[:a]+load+p[b:];p=p.replace("'source_count':188","'source_count':201,'extra_quartic_source_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49.json'")
a=p.index("P=Laurent(transform_polynomial(nn['SS']))")
p=p[:a]+'''P=Laurent(transform_polynomial(nn['SS']));t,rho=s.symbols('t rho',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+(g[-2]**2/2+2*g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-2]**2/4)*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11]]
expr=s.expand(s.sympify(model['coordinates'][8],locals={'xi':xi,'eta':eta,'rho':rho}).subs({rho:xi+2*t,eta:xi**2/4}))
def param1(expr):return ctx.from_dict({(0,)*12+(int(m[0]),0):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),xi,domain=s.QQ).terms()})
forms.append(g[8]-param1(s.diff(expr,t))*g[9]-param1(expr.subs(t,0))*g[11]);forms.append(2*g[9]+g[-2]*g[11]);results=[];respath=Path('work/3036_D0_target_residuals.binary.gz');restmp=Path(str(respath)+'.tmp')
with gzip.open(restmp,'wb',compresslevel=1)as stream:
 pickle.dump({'format':'D0_XI_XI_MINUS2_XI_PLUS2_TARGET_RESIDUALS','basis_count':len(basis),'target_count':len(forms)},stream,protocol=5)
 for i,form in enumerate(forms):
  row=P*Laurent(form);trace=[]
  for j,pivot in enumerate(pivots):
   co=evaluate(row,pivot)
   if co:row=row-co*basis[j];trace.append([j,co.encode()])
  packed=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(packed,ctx)==row.p;pickle.dump((packed,row.x,row.e,row.loc),stream,protocol=5);rec={'form':str(form),'membership':not row,'residual_terms':len(row.p),'residual_binary_index':i}
  if not row:rec['reductions']=trace
  results.append(rec);print('AUGMENTED_D0_EXACT_P_LINEAR_TARGET',i,not row,len(row.p),time.monotonic()-stage,flush=True);Path('work/3036_D0_exact_P_linear_targets.json').write_text(json.dumps({'status':'EXACT_D0_UNIT_MODULE_P_LINEAR_REDUCTIONS','base_units':['xi','xi-2','xi+2'],'basis_count':len(basis),'source_span_complete':not pending,'targets':results,'note':'Nonzero residuals stored in trusted scratch binary; only zero-target full traces retained.'},indent=2)+'\\n')
 pickle.dump({'roundtrips_exact':True},stream,protocol=5)
restmp.replace(respath)
'''
p=p.replace('3033','3036').replace("gzip.open('work/3036_D0_univariate_unit_module.binary.gz','rb')","gzip.open('work/3033_D0_univariate_unit_module.binary.gz','rb')")
Path('work/3036_augmented_D0_univariate_unit_module.py').write_text(p)
