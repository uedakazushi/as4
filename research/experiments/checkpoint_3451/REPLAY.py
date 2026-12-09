from pathlib import Path
import json,gzip,time
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
import sys,sympy as s
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2];sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_native_pfaffians import native_pfaffians
exec(compile((HERE/'exact_RF.py').read_text(),'exact_RF','exec'));st=time.monotonic();data=json.loads(gzip.decompress((HERE/'corrected_basis.json.gz').read_bytes()));meta=json.loads((HERE/'primitive_kernel.json').read_text());ell=s.Symbol('ell');B=s.Matrix([[s.sympify(c,locals={'ell':ell})for c in row]for row in meta['kernel_polynomial']]);fresh=native_pfaffians(B,(ell,),());ctx=fresh['context'];g=ctx.gens()
def strip(p):
 if not p:return p
 p=p//g[-1]**int(p.term_content().monoms()[0][-1])
 for f in [g[-1]-1,g[-1]+1]:
  while p:
   q,r=divmod(p,f)
   if r:break
   p=q
 return p/p.leading_coefficient()
pf=[strip(p)for ix,p in fresh['sources']];raw={'source_keys':data['metadata']['old_source_keys']};
earlier=set();maxdegree=0;nnz=0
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
old=set(raw['source_keys']);assert old-earlier==set(data['metadata']['remaining_source_keys']);report={'status':'PASS_ALL57_FRESH_NATIVE_GLOBAL_R_UNIT_SOURCE_ELIMINATIONS','additional_eliminated_sources':len(earlier),'remaining_source_count':len(old-earlier),'coefficient_entries':nnz,'max_cleared_parameter_degree':maxdegree,'full_original_normalized_Pf_polynomial_identities':len(earlier),'all_denominators_units_on_lambda_lambda_pm_one_open':True,'triangular_unit_pivot_coefficients':True,'no_loss_of_image_at_any_closed_lambda_in_open':True,'actual_eight_plane_necessity_proved':False,'seconds':time.monotonic()-st};assert len(earlier)==57;(HERE/'certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
