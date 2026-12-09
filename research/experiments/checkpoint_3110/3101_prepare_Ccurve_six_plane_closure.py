from pathlib import Path
p=Path('work/3093_raw_Ccurve_unit_module.py').read_text();a=p.index('pending=[');block='''parent_sources=sources;parent_descriptors=descriptors;sources=[];descriptors=[];seen_sources=set();subs=list(g);S=g[11];X=g[-2];EE=(2*X-1)*(X+1)/9;subs[9]=-(X+1)*S/3;subs[1]=g[10]-(3-X)*subs[9]-2*(EE+X)*S;subs[3]=g[5];subs[4]=g[10]-2*subs[9]-(X+EE)*S;subs[7]=g[10]+2*subs[9]+3*X*S;subs[8]=(X-3)*subs[9]+(2*EE-3*X)*S
for i,row in enumerate(parent_sources):normalize_source(row.p.compose(*subs),['parent_quartic_after_six_Ccurve_planes',i])
frequencies={}
for row in sources:
 for m in set(mon[:12]for mon in row.p.monoms()):frequencies[m]=frequencies.get(m,0)+1
special_pivots=[]
print('SIX_CCURVE_PLANE_CONDITIONAL_SOURCES',len(sources),sum(len(r.p)for r in sources),time.monotonic()-start,flush=True)
''';p=p[:a]+block+p[a:];a=p.index("P=Laurent(transform_polynomial(nn['SS']))");p=p[:a]+'''P=Laurent(transform_polynomial(nn['SS']).compose(*subs));results=[]
for i in [11,0,2,5,6,10]:
 row=P*Laurent(g[i]);trace=[]
 for j,pivot in enumerate(pivots):
  co=evaluate(row,pivot)
  if co:row=row-co*basis[j];trace.append([j,co.encode()])
 rec={'variable':i,'P_times_variable_membership':not row,'residual_terms':len(row.p)}
 if not row:rec['reductions']=trace
 results.append(rec);print('SIX_CCURVE_PLANE_P_LINEAR_TARGET',i,not row,len(row.p),time.monotonic()-start,flush=True);Path('work/3101_Ccurve_six_plane_targets.json').write_text(json.dumps({'status':'CONDITIONAL_SIX_CCURVE_PLANES','basis_count':len(basis),'source_count':len(sources),'targets':results},indent=2)+'\\n')
''';p=p.replace('3093','3101');Path('work/3101_Ccurve_six_plane_unit_closure.py').write_text(p)
