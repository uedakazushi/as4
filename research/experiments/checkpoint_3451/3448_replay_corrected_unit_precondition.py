from pathlib import Path
import json,gzip,time
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
exec(compile(Path('work/3303_univariate_coefficient_RF.py').read_text(),'exact_RF','exec'));st=time.monotonic();data=json.loads(gzip.decompress(Path('work/3447_corrected_scalar_unit_precondition_basis.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));pf=[fmpq_mpoly(p,ctx)for p in raw['pf']];earlier=set();maxdegree=0;nnz=0
def native(p):return ctx.from_dict({(0,)*12+(e,):c for e,c in enumerate(p)if c})
for i,record in enumerate(data['basis_relations']):
 row={int(k):decode(v)for k,v in record['weights'].items()};pivot=int(record['source_key']);assert pivot not in earlier and not set(row)&earlier;assert row[pivot].n==row[pivot].d;LCD=P1
 for c in row.values():
  assert RF(c.d).unit();LCD=exact(LCD*c.d,LCD.gcd(c.d))
 total=ctx.constant(0)
 for k,c in row.items():
  pp=c.n*exact(LCD,c.d);maxdegree=max(maxdegree,pp.degree());total+=native(pp)*pf[k//12]*g[k%12]
 assert not total,('nonzero_full_native_syzygy',i,pivot);earlier.add(pivot);nnz+=len(row)
 if i%10==0:print('PASS_NEW_GLOBAL_UNIT_SOURCE_SYZYGY',i+1,time.monotonic()-st,flush=True)
old=set(raw['source_keys']);assert old-earlier==set(data['metadata']['remaining_source_keys']);report={'status':'PASS_ALL57_FRESH_NATIVE_GLOBAL_R_UNIT_SOURCE_ELIMINATIONS','additional_eliminated_sources':len(earlier),'remaining_source_count':len(old-earlier),'coefficient_entries':nnz,'max_cleared_parameter_degree':maxdegree,'full_original_normalized_Pf_polynomial_identities':len(earlier),'all_denominators_units_on_lambda_lambda_pm_one_open':True,'triangular_unit_pivot_coefficients':True,'no_loss_of_image_at_any_closed_lambda_in_open':True,'actual_eight_plane_necessity_proved':False,'seconds':time.monotonic()-st};assert len(earlier)==57;Path('work/3448_corrected_unit_precondition_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
