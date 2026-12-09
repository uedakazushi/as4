from pathlib import Path
p=Path('work/3101_Ccurve_six_plane_unit_closure.py').read_text();exec(compile(p[:p.index('pending=[')],'conditional_sources','exec'))
with gzip.open('work/3101_Ccurve_univariate_unit_module.binary.gz','rb')as st:
 cached=pickle.load(st);basis=[]
 for i in range(cached['basis_count']):
  packed,x,e,loc=pickle.load(st);basis.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc))
 assert not cached['pending_sources'];assert pickle.load(st)['roundtrips_exact']
pivots=[decpivot(p)for p in cached['pivots']];P=Laurent(transform_polynomial(nn['SS']).compose(*subs));resbasis=[];resforms=[];respivots=[];relations=[]
def reduce121(row):
 trace=[]
 for j,pivot in enumerate(pivots):
  co=evaluate(row,pivot)
  if co:row=row-co*basis[j];trace.append([j,co.encode()])
 return row,trace
pending=[]
for j in [11,0,2,5,6,10]:
 r,trace=reduce121(P*Laurent(g[j]));pending.append((r,Laurent(g[j]),j))
while pending:
 remaining=[];changed=False
 for r,L,j in pending:
  for rr,ll,pv in zip(resbasis,resforms,respivots):
   co=evaluate(r,pv)
   if co:r=r-co*rr;L=L-co*ll
  if not r:
   rem,trace=reduce121(P*L);assert not rem;relations.append({'linear_form':L.encode(),'P_linear_trace':trace,'origin_variable':j});print('NEW_CONDITIONAL_CCURVE_MODEL_COORDINATE',L.encode(),time.monotonic()-start,flush=True);changed=True;continue
  units=[(m,c)for m,c in r.groups().items()if c.unit()]
  if units:
   mon,c=min(units,key=lambda a:normalization_cost(a[0],a[1]));scale=c.inverse_unit();resbasis.append(r*scale);resforms.append(L*scale);respivots.append(mon);changed=True
  else:remaining.append((r,L,j))
 pending=remaining
 if not changed:print('NONUNIT_RESIDUAL_KERNEL_BLOCK',len(pending),flush=True);break
Path('work/3102_Ccurve_six_plane_residual_kernel.json').write_text(json.dumps({'status':'EXACT_CONDITIONAL_UNIT_RESIDUAL_KERNEL','original_basis_count':len(basis),'residual_rank_unit_lower_bound':len(resbasis),'relations':relations,'pending':len(pending),'seconds':time.monotonic()-start},indent=2)+'\n');print('RESIDUAL_KERNEL_RESULT',len(resbasis),len(relations),len(pending),time.monotonic()-start,flush=True)
