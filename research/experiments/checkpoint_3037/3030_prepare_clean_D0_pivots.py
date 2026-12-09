from pathlib import Path
p=Path('work/3026_resumed_D0_univariate_unit_module.py').read_text();a=p.index("with gzip.open('work/3025_D0_univariate_unit_module.binary.gz'");b=p.index('def add(',a)
load='''with gzip.open('work/3025_D0_univariate_unit_module.binary.gz','rb')as stream:
 old=pickle.load(stream);loaded=[]
 for i in range(old['basis_count']):
  packed,x,e,loc=pickle.load(stream);loaded.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc))
 pending=[]
 for i in range(len(old['pending_sources'])):
  rec=pickle.load(stream);packed,x,e,loc=pickle.load(stream);rec['row']=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);pending.append(rec)
 assert pickle.load(stream)['roundtrips_exact']
assert len(loaded)==612;removed=loaded[-1];lastnode=old['basis_DAG'][-1];assert lastnode['origin']=='source'and lastnode.get('functional_method')=='exact_univariate_polynomial_xgcd'and not(decode(lastnode['unit_normalization'])-one)
basis=loaded[:-1];nodes=old['basis_DAG'][:-1];pivots=[decpivot(v)for v in old['pivots'][:-1]];descriptors=old['source_descriptors'];done=set(old['done_sources']);zero_relations=[]
for rec in pending:
 red=[]
 for j,q in rec['reductions']:
  if j==611:rec['row']=rec['row']+decode(q)*removed
  else:red.append([j,q])
 rec['reductions']=red;rec['last']=min(rec['last'],611)
for rec in old['zero_relations']:
 tail=[decode(q)for j,q in rec['reductions']if j==611]
 if tail:
  assert len(tail)==1;pending.append({'source':rec['source'],'row':tail[0]*removed,'reductions':[[j,q]for j,q in rec['reductions']if j!=611],'last':611});done.remove(rec['source'])
 else:zero_relations.append(rec)
pending.append({'source':lastnode['source'],'row':removed,'reductions':lastnode['reductions'],'last':611});done.remove(lastnode['source']);assert set(done).isdisjoint(r['source']for r in pending)and set(done)|{r['source']for r in pending}==set(range(188));assert all(r['last']==611 for r in pending)
with gzip.open('work/2979_native_basis609.binary.gz','rb')as stream:original=pickle.load(stream)
oldfunctional=original['summary']['pivots'][479];assert oldfunctional['kind']=='functional';special_pivots=[]
for j in range(11):
 weights=[]
 for m,q in oldfunctional['weights']:
  mm=list(m);assert mm[11]>=1;mm[11]-=1;mm[j]+=1;weights.append((tuple(mm),transform_record(q)))
 special_pivots.append({'weights':weights})
stage=time.monotonic();print('CLEAN_D0_RESTART_BEFORE_HEIGHT_GROWTH',len(basis),len(pending),len(special_pivots[0]['weights']),time.monotonic()-start,flush=True)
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
  if cost[0]<100 and cost[1]<10:break
 if not candidates:return None
 result=min(candidates,key=lambda r:(r[0],len(r[1].p)));print('CLEAN_D0_CHOSEN_PIVOT',result[0],len(result[1].p),result[3]['functional_method'],time.monotonic()-stage,flush=True);return result
'''
p=p[:a]+load+p[b:];a=p.index(' if len(basis)==before:');b=p.index('summary=save()',a)
p=p[:a]+''' if len(basis)==before:
  eligible=sorted((r for r in pending if r['last']==len(basis)),key=lambda r:len(r['row'].p));selected=choose_pivot(eligible)
  if selected is None:print('CLEAN_D0_BOUNDED_PIVOT_SEARCH_INCONCLUSIVE',len(eligible),flush=True);break
  cost,row,pivot,node,rec=selected;add(row,pivot,node)
  if rec is not None:done.add(rec['source']);pending.remove(rec)
'''+p[b:]
p=p.replace('3026','3030').replace("gzip.open('work/3030_D0_univariate_unit_module.binary.gz','rb')","gzip.open('work/3025_D0_univariate_unit_module.binary.gz','rb')")
Path('work/3030_clean_D0_univariate_unit_module.py').write_text(p)
