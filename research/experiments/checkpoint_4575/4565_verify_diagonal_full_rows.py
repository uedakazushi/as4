from pathlib import Path
import json,gzip,time
from flint import fmpq,fmpq_poly,fmpz_poly
st=time.monotonic();meta=json.loads(gzip.decompress(Path('work/4563_literal_witness_metadata.json.gz').read_bytes()));sol=json.load(open('work/4563_polynomial_solution.json'));cols={int(k):{int(r):fmpq_poly([fmpq(c)for c in cs])for r,cs in col.items()}for k,col in meta['columns'].items()};prof=meta['profiles'][meta['chosen_square_profile_index']];basis=prof['source_basis_keys'];scales=[int(c)for c in meta['chosen_square_column_scales']];D=fmpz_poly([int(c)for c in sol['denominator']]);F=fmpq_poly([fmpq(c)for c in meta['factor_60']['coefficients']]);recs=[];Z=fmpq_poly([])
for k,key in enumerate(meta['target_keys']):
 Ns=[fmpz_poly([int(c)for c in row[k]])for row in sol['numerators']];g=D
 for N in Ns:g=g.gcd(N)
 den=D//g;nums=[N//g for N in Ns];dq=fmpq_poly(den);assert dq.gcd(F).degree()==0;acc={r:-dq*scales[len(basis)+k]*v for r,v in cols[key].items()}
 for j,(src,num)in enumerate(zip(basis,nums)):
  mul=fmpq_poly(num)*scales[j]
  for r,p in cols[src].items():acc[r]=acc.get(r,Z)+mul*p
 assert not any(acc.values()),('FULL_QQ_POLYNOMIAL_IDENTITY_REJECTED',key)
 rec={'target_key':key,'common_denominator':[str(c*scales[len(basis)+k])for c in dq.coeffs()],'source_numerators':[[str(c*scales[j])for c in fmpq_poly(N).coeffs()]for j,N in enumerate(nums)],'all_rows_checked':len(acc),'denominator_degree':int(dq.degree()),'coprime_to_old_irreducible_degree_60_factor':True};recs.append(rec);print('PASS_ALL_QQ_N_PARAMETER_COEFFICIENT_ROWS',key,len(acc),'den_degree',dq.degree(),time.monotonic()-st,flush=True)
literal={'scope':'Literal original diagonal PL identities after482 QQ-unit prefix; no GF zero inference','source_basis_keys':basis,'records':recs};path=Path('work/4565_diagonal_new_literal.json.gz');path.write_bytes(gzip.compress((json.dumps(literal)+'\n').encode(),mtime=0));report={'status':'PASS_LITERAL_QQ_N_THREE_PL_IDENTITIES_DENOMINATORS_COPRIME_DEGREE60_OLD_BAD_FACTOR','records':[{k:v for k,v in rec.items()if k not in ['source_numerators','common_denominator']}for rec in recs],'literal_bytes':path.stat().st_size,'seconds':time.monotonic()-st};Path('work/4565_diagonal_new_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
