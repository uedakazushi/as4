from pathlib import Path
base=Path('work/3001_localized_quartic_target_module.py').read_text().split("pending=[{'source':i,'row':r")[0]
exec(compile(base,'initial609_and_sources','exec'))
rawbasis=basis;rawpivots=pivots;basis=rawbasis[560:]+rawbasis[:560];pivots=rawpivots[560:]+rawpivots[:560];prepared=set(range(49));prepare_traces={};prep_last={};stage=time.monotonic();newrows=[];results=[]

def prepare(j):
 if j in prepared:return True
 row=basis[j];trace=prepare_traces.setdefault(j,[])
 for k in range(prep_last.get(j,0),49):
  if time.monotonic()-stage>120:prep_last[j]=k;basis[j]=row;return False
  co=evaluate(row,pivots[k])
  if co:row=row-co*basis[k];trace.append([k,co.encode()])
 assert all(not evaluate(row,p)for p in pivots[:49]);basis[j]=row;prepared.add(j);prep_last[j]=49
 if len(prepared)%25==0:print('S_FIRST_PREPARED',len(prepared),j,len(rawbasis[j-49].p),len(row.p),time.monotonic()-stage,flush=True)
 return True
chosen=sorted((i for i,d in enumerate(descriptors)if d[0]>=16),key=lambda i:(len(sources[i].p),i))[:20];print('S_FIRST_PROBE_START',len(basis),chosen,time.monotonic()-start,flush=True)
for index in chosen:
 row=sources[index];trace=[];complete=True
 for j in range(len(basis)):
  if time.monotonic()-stage>120:complete=False;break
  co=evaluate(row,pivots[j])
  if not co:continue
  if not prepare(j):complete=False;break
  row=row-co*basis[j];trace.append([j,co.encode()])
  if len(row.p)>200000:complete=False;break
 units=[]if not complete or not row else[(m,c)for m,c in row.groups().items()if c.unit()]
 rec={'source':index,'descriptor':descriptors[index],'input_terms':len(sources[index].p),'residual_terms':len(row.p),'complete':complete,'reductions':trace,'membership':not row}
 if units:
  mon,co=min(units,key=lambda v:(len(v[1].p),abs(v[1].x)+abs(v[1].e)+sum(abs(k)for k in v[1].loc),v[0]));scale=co.inverse_unit();row=row*scale;assert all(not evaluate(row,p)for p in pivots);basis.append(row);pivots.append(mon);prepared.add(len(basis)-1);rec.update(new_basis_index=len(basis)-1,unit_normalization=scale.encode(),pivot=encpivot(mon));newrows.append(row)
 results.append(rec);print('S_FIRST_SOURCE_RESULT',index,len(basis),rec['input_terms'],rec['residual_terms'],complete,time.monotonic()-stage,flush=True)
 if not complete:break
report={'status':'EXACT_QQ_DLC_S_FIRST_PRECONDITIONING_PROBE','additional_units':['D','L','C'],'seed_count':609,'basis_count':len(basis),'prepared_seed_indices':sorted(prepared),'prepare_traces':prepare_traces,'prepare_last':prep_last,'source_results':results,'seconds':time.monotonic()-stage};Path('work/3004_S_first_quartic_probe.json').write_text(json.dumps(report,indent=2)+'\n')
cache=Path('work/3004_S_first_quartic_probe.binary.gz');tmp=Path(str(cache)+'.tmp')
with gzip.open(tmp,'wb',compresslevel=1)as st:
 pickle.dump(report,st,protocol=5)
 for i in sorted(set(prepare_traces)|set(range(609,len(basis)))):
  row=basis[i];packed=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(packed,ctx)==row.p;pickle.dump((i,packed,row.x,row.e,row.loc),st,protocol=5)
 pickle.dump({'roundtrips_exact':True},st,protocol=5)
tmp.replace(cache);print('S_FIRST_PROBE_CACHE_SAVED',len(basis),len(prepared),time.monotonic()-stage,flush=True)
