from pathlib import Path
exec(Path('work/5528_generic_K_deformation_finite_Koszul.py').read_text().split('result=certify(')[0])
from apolar_finite_filtration_basis_trace import NonUnitPivotError
pc=F.context;rr=json.load(open('work/5529_K_deformation_four_patch_factor_cover.json'));targets=[fmpq_mpoly(s,pc)for s in rr['common_bad_components']if fmpq_mpoly(s,pc).degrees()[0]>0]
def regular(v):
 if isinstance(v,GaussianMultivariateFraction):assert all(divmod(v.den,f)[1]for f in targets),('INPUT_POLE',str(v.den))
 else:regular(v.a);regular(v.b)
for v in W+[v for pt in points for v in pt]+[Q.square]+[v for rows in Qdata['representatives'].values()for row in rows for v in row.values()]:regular(v)
rejected=[0]
def unit(nn):
 num=nn.real*nn.real+nn.imag*nn.imag
 if any(not divmod(num,f)[1]or not divmod(nn.den,f)[1]for f in targets):rejected[0]+=1;raise NonUnitPivotError('nonunit at one of four common bivariate components')
result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata,unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms')
print('PASS_ALTERNATE_EXACT_MINORS_ALL_FOUR_BAD_CURVES',len(norms),len(result['basis_trace']),rejected[0],time.monotonic()-st,flush=True)
Path('work/5532_K_deformation_alternate_minors.json').write_text(json.dumps({'status':'PASS_ALTERNATE_EXACT_MINORS_UNITS_AT_ALL_FOUR_GENERIC_BAD_CURVES','finite_filtration':result,'target_factors':list(map(str,targets)),'rejected_norms':rejected[0],'norms':[[str(v.real),str(v.imag),str(v.den)]for v in norms],'seconds':time.monotonic()-st},indent=2)+'\n')
