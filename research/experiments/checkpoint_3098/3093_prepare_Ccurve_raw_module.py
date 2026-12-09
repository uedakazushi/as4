from pathlib import Path
p=Path('work/3038_raw_height_aware_D0_univariate_module.py').read_text().replace('==0and','==0 and');p=p.replace('localization_factors=(g[-2]-2,g[-2]+2,g[-1])','localization_factors=(2*g[-2]-1,g[-2]+1,g[-2]-2)');a=p.index('def transform_polynomial');b=p.index('def oldpivot',a);p=p[:a]+'''def transform_polynomial(p):return p.compose(*(list(g[:12])+[g[-2],(2*g[-2]-1)*(g[-2]+1)/9]))
def transform_record(record):return Laurent(transform_polynomial(fmpq_mpoly(record['polynomial'],ctx))*fmpq(9)**(-record['eta_shift']),record['xi_shift'],0,(record['eta_shift'],record['eta_shift'],0))
'''+p[b:];p=p.replace('assert value.e==0 and value.loc[2]==0;','assert value.e==0;');p=p.replace('assert row.e==0 and row.loc[2]==0 and all','assert row.e==0 and all');p=p.replace('for F in localization_factors[:2]:','for F in localization_factors:');p=p.replace("'xi_minus2_power_removed':removed[0],'xi_plus2_power_removed':removed[1]","'two_xi_minus1_power_removed':removed[0],'xi_plus1_power_removed':removed[1],'xi_minus2_power_removed':removed[2]");p=p.replace("['xi','xi-2','xi+2']","['xi','2xi-1','xi+1','xi-2']");p=p.replace('eta=xi²/4','eta=(2xi-1)(xi+1)/9');p=p.replace("'omitted_xi_plusminus2_already_excluded_by':'proved three-fiber theorem617'","'omitted_xi2_already_excluded_by':'proved discriminantcurve619; xi0oldcompleteaxis; eta0outsideyunitbase'");a=p.index("P=Laurent(transform_polynomial(nn['SS']))");p=p[:a]+'''P=Laurent(transform_polynomial(nn['SS']));X=g[-2];S=g[11];EE=(2*X-1)*(X+1)/9;forms=[g[3]-g[5],g[1]-g[10]+(3-X)*g[9]+2*(EE+X)*S,g[4]-g[10]+2*g[9]+(X+EE)*S,g[7]-g[10]-2*g[9]-3*X*S,g[8]-(X-3)*g[9]-(2*EE-3*X)*S,g[9]+(X+1)*S/3];results=[]
with gzip.open('work/3093_Ccurve_target_residuals.binary.gz','wb',compresslevel=1)as stream:
 pickle.dump({'format':'Ccurve_XI_TWOXI_MINUS1_XI_PLUS1_XI_MINUS2_TARGET_RESIDUALS','basis_count':len(basis),'target_count':len(forms)},stream,protocol=5)
 for i,form in enumerate(forms):
  row=P*Laurent(form);trace=[]
  for j,pivot in enumerate(pivots):
   co=evaluate(row,pivot)
   if co:row=row-co*basis[j];trace.append([j,co.encode()])
  packed=codec.pack_polynomial(row.p);assert codec.unpack_polynomial(packed,ctx)==row.p;pickle.dump((packed,row.x,row.e,row.loc),stream,protocol=5);rec={'form':str(form),'membership':not row,'residual_terms':len(row.p)}
  if not row:rec['reductions']=trace
  results.append(rec);print('CCURVE_EXACT_P_LINEAR_TARGET',i,not row,len(row.p),time.monotonic()-stage,flush=True);Path('work/3093_Ccurve_exact_P_linear_targets.json').write_text(json.dumps({'status':'EXACT_CCURVE_UNIT_MODULE_P_LINEAR_REDUCTIONS','base_units':['xi','2xi-1','xi+1','xi-2'],'basis_count':len(basis),'source_span_complete':not pending,'targets':results},indent=2)+'\\n')
 pickle.dump({'roundtrips_exact':True},stream,protocol=5)
''';p=p.replace('3038','3093').replace('D0','Ccurve');Path('work/3093_raw_Ccurve_unit_module.py').write_text(p)
