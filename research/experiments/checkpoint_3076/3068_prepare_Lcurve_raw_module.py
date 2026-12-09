from pathlib import Path
p=Path('work/3038_raw_height_aware_D0_univariate_module.py').read_text().replace('==0and','==0 and');p=p.replace('localization_factors=(g[-2]-2,g[-2]+2,g[-1])','localization_factors=(g[-2]-1,g[-2]-2,g[-1])');a=p.index('def transform_polynomial');b=p.index('def oldpivot',a);p=p[:a]+'''def transform_polynomial(p):return p.compose(*(list(g[:12])+[g[-2],g[-2]-1]))
def transform_record(record):return Laurent(transform_polynomial(fmpq_mpoly(record['polynomial'],ctx)),record['xi_shift'],0,(record['eta_shift'],0,0))
'''+p[b:];p=p.replace("'xi_minus2_power_removed':removed[0],'xi_plus2_power_removed':removed[1]","'xi_minus1_power_removed':removed[0],'xi_minus2_power_removed':removed[1]");p=p.replace("['xi','xi-2','xi+2']","['xi','xi-1','xi-2']");p=p.replace('eta=xi²/4','eta=xi-1');p=p.replace("'omitted_xi_plusminus2_already_excluded_by':'proved three-fiber theorem617'","'omitted_xi2_already_excluded_by':'proved three-fiber theorem617; xi0classifiedaxes; xi1eta0outsidecanonicalyunitbase'");a=p.index("P=Laurent(transform_polynomial(nn['SS']))");p=p[:a]+'''P=Laurent(transform_polynomial(nn['SS']));X=g[-2];S=g[11];forms=[g[3]-g[5],g[1]-g[10]+(3-X)*g[9]+2*(2*X-1)*S,g[4]-g[10]+2*g[9]+(2*X-1)*S,g[7]-g[10]-2*g[9]-3*X*S,g[8]-(X-3)*g[9]+(X+2)*S,g[9]+(X-1)*S];results=[]
respath=Path('work/3068_Lcurve_target_residuals.binary.gz')
with gzip.open(respath,'wb',compresslevel=1)as stream:
 pickle.dump({'format':'Lcurve_XI_XI_MINUS1_XI_MINUS2_TARGET_RESIDUALS','basis_count':len(basis),'target_count':len(forms)},stream,protocol=5)
 for i,form in enumerate(forms):
  row=P*Laurent(form);trace=[]
  for j,pivot in enumerate(pivots):
   co=evaluate(row,pivot)
   if co:row=row-co*basis[j];trace.append([j,co.encode()])
  packed=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(packed,ctx)==row.p;pickle.dump((packed,row.x,row.e,row.loc),stream,protocol=5);rec={'form':str(form),'membership':not row,'residual_terms':len(row.p)}
  if not row:rec['reductions']=trace
  results.append(rec);print('LCURVE_EXACT_P_LINEAR_TARGET',i,not row,len(row.p),time.monotonic()-stage,flush=True);Path('work/3068_Lcurve_exact_P_linear_targets.json').write_text(json.dumps({'status':'EXACT_LCURVE_UNIT_MODULE_P_LINEAR_REDUCTIONS','base_units':['xi','xi-1','xi-2'],'basis_count':len(basis),'source_span_complete':not pending,'targets':results},indent=2)+'\\n')
 pickle.dump({'roundtrips_exact':True},stream,protocol=5)
''';p=p.replace('3038','3068').replace('D0','Lcurve');Path('work/3068_raw_Lcurve_unit_module.py').write_text(p)
