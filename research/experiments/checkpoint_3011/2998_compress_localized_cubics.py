from pathlib import Path
p=Path('work/2994_DLC_localized_zero_module.py').read_text().split("with gzip.open('work/2992_iterated_cubic.binary.gz'")[0]
exec(compile(p,'localized_tools','exec'))
from flint import nmod_mat
with gzip.open('work/2960_cubic_cache.json.gz','rt')as st:old=json.load(st)
basis=[decode(v)for v in old['basis']];pivots=[tuple(m)for m in old['summary']['pivots']];primitive_data=json.loads(Path('work/2962_cubic_rank_one_completion.json').read_text());basis.append(decode(primitive_data['primitive_row']));functional=json.loads(Path('work/2965_primitive_cubic_coefficient_ideal.json').read_text());weights=[(tuple(functional['compact_coefficient_monomials'][i]),decode(q))for i,q in functional['compressed_additional_rows'][0]['factor_witness']];pivots.append({'weights':weights});assert len(basis)==len(pivots)==16
with gzip.open('work/2994_iterated_cubic.binary.gz','rb')as st:
 hdr=pickle.load(st);additional=[]
 for i in range(hdr['new_cubic_count']):
  rec,x,e,loc=pickle.load(st);additional.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e,loc))
nodes=[{'origin':'proved_original_cubic_seed','seed_index':i,'pivot':encpivot(pivots[i])}for i in range(16)];pending=[{'source':i,'row':r,'reductions':[],'last':0}for i,r in enumerate(additional)];stage=time.monotonic();relations=[]
def height(c):
 q=c.p.leading_coefficient();return max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())
for passno in range(50):
 before=len(basis);remaining=[]
 for pos,rec in enumerate(pending):
  r=rec['row'];red=rec['reductions'];last=rec['last'];capped=False
  for j in range(last,len(basis)):
   c=evaluate(r,pivots[j])
   if time.monotonic()-stage>150 or(c and len(c.p)*len(basis[j].p)>10_000_000):capped=True;break
   if c:r=r-c*basis[j];red.append([j,c.encode()])
   last=j+1
   if not r:break
  if not r:relations.append({'source':rec['source'],'reductions':copy.deepcopy(red)})
  else:
   units=[]if capped else[(m,c)for m,c in r.groups().items()if c.unit()]
   if units:
    m,c=min(units,key=lambda v:(height(v[1]),abs(v[1].x)+abs(v[1].e)+sum(abs(k)for k in v[1].loc),v[0]));scale=c.inverse_unit();r=r*scale;assert not(evaluate(r,m)-one)and all(not evaluate(r,p)for p in pivots);basis.append(r);pivots.append(m);nodes.append({'origin':'source','source':rec['source'],'reductions':copy.deepcopy(red),'unit_normalization':scale.encode(),'pivot':encpivot(m)});print('COMPRESSED_LOCALIZED_CUBIC_BASIS',len(basis),len(r.p),time.monotonic()-stage,flush=True)
   else:rec.update(row=r,reductions=red,last=last);remaining.append(rec)
  if time.monotonic()-stage>150:remaining.extend(pending[pos+1:]);break
 pending=remaining
 if not pending or time.monotonic()-stage>150:break
 if len(basis)==before:
  found=False
  for rec in sorted(pending,key=lambda r:len(r['row'].p))[:6]:
   f=functional_for(rec['row'])
   if f is None:continue
   pivot,proof=f;r=rec['row'];assert not(evaluate(r,pivot)-one)and all(not evaluate(r,p)for p in pivots);basis.append(r);pivots.append(pivot);nodes.append({'origin':'source','source':rec['source'],'reductions':copy.deepcopy(rec['reductions']),'unit_normalization':one.encode(),'pivot':encpivot(pivot),'functional_proof':proof});pending.remove(rec);found=True;print('COMPRESSED_CUBIC_FUNCTIONAL',len(basis),time.monotonic()-stage,flush=True);break
  if not found:break
report={'status':'EXACT_QQ_DLC_LOCALIZED_CUBIC_COMPRESSION','only_additional_parameter_units':['D','L','C'],'source_cubics':16+len(additional),'basis_count':len(basis),'basis_DAG':nodes,'relations':relations,'pending_sources':[r['source']for r in pending],'old_terms':sum(len(p.p)for p in additional),'new_terms':sum(len(p.p)for p in basis),'seconds':time.monotonic()-stage};Path('work/2998_compressed_cubic_module.json').write_text(json.dumps(report,indent=2)+'\n')
cache=Path('work/2998_compressed_cubics.binary.gz');tmp=Path(str(cache)+'.tmp')
with gzip.open(tmp,'wb',compresslevel=1)as st:
 pickle.dump(report,st,protocol=5)
 for row in basis:
  rec=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(rec,ctx)==row.p;pickle.dump((rec,row.x,row.e,row.loc),st,protocol=5)
 pickle.dump({'roundtrips_exact':True},st,protocol=5)
tmp.replace(cache);print('COMPRESSED_CUBIC_CACHE_SAVED',len(basis),len(pending),report['old_terms'],report['new_terms'],time.monotonic()-stage,flush=True)
