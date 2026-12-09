from pathlib import Path
p=Path('work/3038_raw_height_aware_D0_univariate_module.py').read_text().replace('==0and','==0 and');a=p.index('pending=[')
block='''parent_sources=sources;parent_descriptors=descriptors;sources=[];descriptors=[];seen_sources=set();subs=list(g);S=g[11];X=g[-2];subs[1]=g[10]-(3-X)*g[9]-(X**2/2+2*X)*S;subs[3]=g[5];subs[4]=g[10]-2*g[9]-(X+X**2/4)*S;subs[7]=g[10]+2*g[9]+3*X*S;subs[8]=(X-3)*g[9]+(X**2/2-3*X)*S
for i,row in enumerate(parent_sources):normalize_source(row.p.compose(*subs),['parent_quartic_after_five_necessary_planes',i])
frequencies={}
for row in sources:
 for m in set(mon[:12]for mon in row.p.monoms()):frequencies[m]=frequencies.get(m,0)+1
special_pivots=[]
print('FIVE_PLANE_CONDITIONAL_SOURCES',len(sources),sum(len(r.p)for r in sources),time.monotonic()-start,flush=True)
'''
p=p[:a]+block+p[a:];a=p.index("P=Laurent(transform_polynomial(nn['SS']))");p=p[:a]+'''P=Laurent(transform_polynomial(nn['SS']).compose(*subs));results=[]
for i in [11,9,0,2,5,6,10]:
 row=P*Laurent(g[i]);trace=[]
 for j,pivot in enumerate(pivots):
  co=evaluate(row,pivot)
  if co:row=row-co*basis[j];trace.append([j,co.encode()])
 rec={'variable':i,'P_times_variable_membership':not row,'residual_terms':len(row.p)}
 if not row:rec['reductions']=trace
 results.append(rec);print('FIVE_PLANE_P_LINEAR_TARGET',i,not row,len(row.p),time.monotonic()-start,flush=True)
 Path('work/3065_five_plane_P_linear_targets.json').write_text(json.dumps({'status':'CONDITIONAL_FIVE_PLANE_UNIT_MODULE','basis_count':len(basis),'source_count':len(sources),'targets':results},indent=2)+'\\n')
''';p=p.replace('3038','3065');Path('work/3065_five_plane_unit_closure.py').write_text(p)
