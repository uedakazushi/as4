from pathlib import Path
prefix=Path('work/2994_DLC_localized_zero_module.py').read_text().split("with gzip.open('work/2992_iterated_cubic.binary.gz'")[0]
exec(compile(prefix,'localized_tools','exec'))
with gzip.open('work/2979_native_basis609.binary.gz','rb')as st:
 original=pickle.load(st);seedfull=[]
 for i in range(464):
  rec,x,e=pickle.load(st);seedfull.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e))
with gzip.open('work/2994_iterated_cubic.binary.gz','rb')as st:
 old=pickle.load(st)
 for i in range(old['new_cubic_count']):pickle.load(st)
 qf=[]
 for i in range(old['zero_basis_count']):
  pickle.load(st);rec,x,e,loc=pickle.load(st);qf.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc))
 assert not old['pending_sources'];assert pickle.load(st)['roundtrips_exact']
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 cubdata=pickle.load(st);cubics=[]
 for i in range(cubdata['basis_count']):
  rec,x,e,loc=pickle.load(st);cubics.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc))
 assert not cubdata['pending_sources'];assert pickle.load(st)['roundtrips_exact']
basis=seedfull+qf;pivots=[decpivot(p)for p in original['summary']['pivots'][:464]]+[decpivot(n['pivot'])for n in old['zero_basis_DAG']];nodes=[{'origin':'verified_original_or_localized_zero_block_seed','index':i}for i in range(len(basis))]
for i,C in enumerate(cubics):
 p=decpivot(cubdata['basis_DAG'][i]['pivot'])
 if isinstance(p,tuple):m=list(p);m[11]+=1;pp=tuple(m)
 else:
  pp={'weights':[]}
  for m,q in p['weights']:mm=list(m);mm[11]+=1;pp['weights'].append((tuple(mm),q))
 basis.append(C*Laurent(g[11]));pivots.append(pp);nodes.append({'origin':'verified_compressed_cubic_S_seed','cubic_index':i})
assert len(basis)==len(pivots)==609
sources=[];descriptors=[];old_done=set(original['summary']['done_sources'])
for i,C in enumerate(cubics):
 for j in range(11):
  if i<16 and 495+i*12+j in old_done:continue
  sources.append(C*Laurent(g[j]));descriptors.append([i,j])
pending=[{'source':i,'row':r,'reductions':[],'last':0}for i,r in enumerate(sources)];done=set();relations=[];stage=time.monotonic();frequencies={}
for row in sources:
 for m in set(m[:12]for m in row.p.monoms()):frequencies[m]=frequencies.get(m,0)+1
print('LOCALIZED_QUARTIC_TARGET_MODULE_START',len(basis),len(sources),time.monotonic()-start,flush=True)
def height(c):
 q=c.p.leading_coefficient();return max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())
def add(row,pivot,node):
 assert not(evaluate(row,pivot)-one)and all(not evaluate(row,p)for p in pivots);basis.append(row);pivots.append(pivot);node['pivot']=encpivot(pivot);nodes.append(copy.deepcopy(node))
def save():
 out={'status':'EXACT_QQ_DLC_LOCALIZED_QUARTIC_TARGET_MODULE','base_units':['xi','eta','D','L','C'],'seed_count':609,'source_descriptors':descriptors,'basis_count':len(basis),'basis_DAG':nodes,'pivots':[encpivot(p)for p in pivots],'done_sources':sorted(done),'pending_sources':[r['source']for r in pending],'zero_relations':relations,'seconds':time.monotonic()-stage};Path('work/3001_quartic_target_module.json').write_text(json.dumps(out,indent=2)+'\n');return out
for passno in range(50):
 before=len(basis);remaining=[]
 for pos,rec in enumerate(pending):
  row=rec['row'];red=rec['reductions'];last=rec['last'];capped=False
  for j in range(last,len(basis)):
   co=evaluate(row,pivots[j])
   if time.monotonic()-stage>180 or(co and len(co.p)*len(basis[j].p)>10_000_000):capped=True;break
   if co:row=row-co*basis[j];red.append([j,co.encode()])
   last=j+1
   if not row:break
   if len(row.p)>120000:capped=True;break
  if not row:done.add(rec['source']);relations.append({'source':rec['source'],'reductions':copy.deepcopy(red)})
  else:
   units=[]if capped else[(m,c)for m,c in row.groups().items()if c.unit()]
   if units:
    mon,co=min(units,key=lambda v:(height(v[1]),frequencies.get(v[0],9999),abs(v[1].x)+abs(v[1].e)+sum(abs(k)for k in v[1].loc),v[0]));scale=co.inverse_unit();add(row*scale,mon,{'origin':'source','source':rec['source'],'reductions':red,'unit_normalization':scale.encode()});done.add(rec['source'])
   else:rec.update(row=row,reductions=red,last=last);remaining.append(rec)
  if len(done)%25==0:print('TARGET_QUARTIC_PROGRESS',len(done),len(basis),time.monotonic()-stage,flush=True)
  if time.monotonic()-stage>180:remaining.extend(pending[pos+1:]);break
 pending=remaining;save();print('TARGET_QUARTIC_PASS',passno+1,len(basis),len(pending),time.monotonic()-stage,flush=True)
 if not pending or time.monotonic()-stage>180:break
 if len(basis)==before:
  found=False
  for rec in sorted((r for r in pending if r['last']==len(basis)),key=lambda r:len(r['row'].p))[:6]:
   f=functional_for(rec['row'])
   if f is None:continue
   pivot,proof=f;add(rec['row'],pivot,{'origin':'source','source':rec['source'],'reductions':rec['reductions'],'unit_normalization':one.encode(),'functional_proof':proof});pending.remove(rec);done.add(rec['source']);found=True;print('TARGET_QUARTIC_FUNCTIONAL_ADDED',len(basis),time.monotonic()-stage,flush=True);break
  if not found:break
summary=save();cache=Path('work/3001_quartic_target_module.binary.gz');tmp=Path(str(cache)+'.tmp')
with gzip.open(tmp,'wb',compresslevel=1)as st:
 pickle.dump(summary,st,protocol=5)
 for r in basis:
  packed=codec.pack_polynomial(r.p);assert codec.unpack_polynomial(packed,ctx)==r.p;pickle.dump((packed,r.x,r.e,r.loc),st,protocol=5)
 for rec in pending:
  pickle.dump({k:v for k,v in rec.items()if k!='row'},st,protocol=5);r=rec['row'];packed=codec.pack_polynomial(r.p);assert codec.unpack_polynomial(packed,ctx)==r.p;pickle.dump((packed,r.x,r.e,r.loc),st,protocol=5)
 pickle.dump({'roundtrips_exact':True,'basis_count':len(basis),'pending_count':len(pending)},st,protocol=5)
tmp.replace(cache);print('TARGET_QUARTIC_NATIVE_CACHE_SAVED',len(basis),len(pending),time.monotonic()-stage,flush=True)
# Exact target reductions are a separate bounded stage after the durable cache.
P=nn['SS'];ep=int(P.term_content().monoms()[0][-1]);P=P//g[-1]**ep;rho,t=s.symbols('rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());targets=[]
def param(expr):return ctx.from_dict({(0,)*12+m:fmpq(str(c))for m,c in s.Poly(expr,xi,eta,domain=s.QQ).terms()})
for j in [1,2,3,4,5,6,7,8,10]:
 expr=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));form=g[j]-param(s.diff(expr,t))*g[9]-param(expr.subs(t,0))*g[11];r=Laurent(P*form);trace=[]
 for k,pivot in enumerate(pivots):
  co=evaluate(r,pivot)
  if co:r=r-co*basis[k];trace.append([k,co.encode()])
 targets.append({'defect':j,'linear_form':str(form),'membership':not r,'residual_terms':len(r.p),'reduction':trace,'residual':r.encode()});print('EXACT_DLC_P_LINEAR_TARGET',j,not r,len(r.p),time.monotonic()-stage,flush=True)
Path('work/3001_exact_P_linear_targets.json').write_text(json.dumps({'status':'EXACT_DLC_LOCALIZED_P_LINEAR_TARGET_REDUCTIONS','basis_count':len(basis),'base_units':['xi','eta','D','L','C'],'candidate_S_nonzero_assumed_for_sources':True,'source_span_complete':not pending,'targets':targets},indent=2)+'\n')
