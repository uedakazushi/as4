"""Verify all three QQ(x,y) target identities on fresh original residual columns."""
from pathlib import Path
import gzip,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly

def verify_memberships(root,cols):
 st=time.monotonic();root=Path(root)
 parent=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json').read_text())
 literal=json.loads(gzip.decompress((root/parent['literal_data']).read_bytes()))
 basis=literal['source_basis_keys'];assert len(basis)==len(set(basis))==78
 ctx=fmpq_mpoly_ctx.get(('x','y'));zero=ctx.constant(0);rows=set(r for col in cols.values() for r in col);assert len(rows)==167
 targets=[]
 for rec in literal['records']:
  key=rec['target_key'];assert key in [1665,1666,1667]
  denominator=fmpq_mpoly(rec['common_denominator'],ctx);assert denominator and list(map(int,denominator.degrees()))==[52,48]
  numerators=[fmpq_mpoly(s,ctx)for s in rec['cleared_residual_source_numerators']];assert len(numerators)==78
  acc={r:-denominator*cols[key].get(r,zero) for r in rows}
  for source,multiplier in zip(basis,numerators):
   assert source<1665 and source in cols
   for row,coefficient in cols[source].items():acc[row]+=multiplier*coefficient
  assert all(not p for p in acc.values()),('ALLROW_GENERIC_TARGET_IDENTITY_REJECTED',key)
  targets.append(key);print('PASS_FRESH_ALL167_GENERIC_TARGET_IDENTITY',key,time.monotonic()-st,flush=True)
 assert sorted(targets)==[1665,1666,1667]
 return {'exact_generic_target_keys':targets,'source_basis_columns':78,'all_original_residual_rows':167,'denominator_bidegrees':[52,48],'all_QQ_polynomial_identities_checked':True,'source_rank_upper_separate_obligation':True,'seconds':time.monotonic()-st}
