from pathlib import Path
import json,gzip,time
from flint import fmpq,fmpq_poly,fmpq_mat
st=time.monotonic();env={'__name__':'fresh_normalization','__file__':'work/4402_small_boundary_polynomial_probe.py'};src=Path(env['__file__']).read_text();exec(compile(src[:src.index('p=1000000007')],env['__file__'],'exec'),env);cols=env['cols'];scales=env['scales'];D=env['D'];ns=810;nt=6
basis=json.load(open('work/4402_positive_basis.json'));assert basis['degree_bound']==6 and basis['column_scales']==scales and [[list(map(int,(r,e,c)))for(r,e),c in col.items()]for col in cols]==basis['normalized_columns']
sources=[{(row,e+k):c for(row,e),c in col.items()}for k in range(7)for col in cols[:ns]];targets=[]
for col,power in zip(cols[ns:],basis['target_D_powers']):
 out={}
 for(row,e),c in col.items():
  for k,z in enumerate((D**power).coeffs()):
   if z:out[row,e+k]=out.get((row,e+k),0)+c*int(z)
 targets.append({r:c for r,c in out.items()if c})
selected=basis['source_basis_indices'];rows=[tuple(map(int,r))for r in basis['coefficient_row_keys']];n=len(selected);assert n==1288==len(rows)
print('QQ_SMALL_BOUNDARY_MATRIX_READY',n,nt,time.monotonic()-st,flush=True);A=fmpq_mat([[sources[j].get(row,0)for j in selected]for row in rows]);B=fmpq_mat([[targets[k].get(row,0)for k in range(nt)]for row in rows]);X=A.solve(B,algorithm='dixon');print('QQ_DIXON_SOLVED',time.monotonic()-st,flush=True);records=[]
for k in range(nt):
 coeff=[X[j,k]for j in range(n)];acc={r:-fmpq(c)for r,c in targets[k].items()}
 for j,mul in zip(selected,coeff):
  if not mul:continue
  for r,c in sources[j].items():acc[r]=acc.get(r,fmpq(0))+mul*c
 assert not any(acc.values()),('QQ_ALL_ROWS_NONZERO',k,next((r for r,c in acc.items()if c),None));records.append({'target_index':k,'D_multiplier_power':basis['target_D_powers'][k],'coefficients':[str(c)for c in coeff],'coefficient_rows_verified':len(acc),'nonzero_coefficients':sum(bool(c)for c in coeff)});print('PASS_ALL_QQ_SMALL_BOUNDARY_ROWS',k,len(acc),time.monotonic()-st,flush=True)
literal={'ring':'QQ[q,1/D]','D_coefficients':basis['D_coefficients'],'source_columns':ns,'source_coefficient_degree_bound':6,'source_basis_indices':selected,'column_normalizations':scales,'records':records};p=Path('work/4406_small_boundary_literal.json.gz');p.write_bytes(gzip.compress((json.dumps(literal,indent=2)+'\n').encode(),mtime=0));report={'status':'PASS_EXACT_QQ_SMALL_BOUNDARY_SIX_LITERAL_IDENTITIES_OUTSIDE_DCOND','D':'q(q+1)(q+25)(9q+1)(4q+1)','degree_bound':6,'square_order':n,'records':[{a:b for a,b in r.items()if a!='coefficients'}for r in records],'all_rows_verified':True,'literal_bytes':p.stat().st_size,'seconds':time.monotonic()-st};Path('work/4406_small_boundary_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
