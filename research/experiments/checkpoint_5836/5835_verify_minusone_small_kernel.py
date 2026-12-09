from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
st=time.monotonic();second,sv,tv,cols,rows,rest=import_module('5828_minusone_old_chart_model').build_minusone_local_second();d=json.load(open('work/5743_mkernel_numerator_proposal.json'));D=fmpq_poly([fmpq(c)for c in d['D_coefficients']]);N=[]
for rec in d['chunks']:
 ch=json.load(gzip.open(rec['path'],'rt'));assert ch['start']==len(N);N.extend([[fmpq_poly([fmpq(c)for c in cs])for cs in row]for row in ch['numerators']])
assert len(N)==192 and len(rest)==18;zero=fmpq_poly([])
for v in sv:
 for j,i in enumerate(rest):assert D*v.get(i,zero)==sum((N[k][j]*v[r]for k,r in enumerate(rows)if r in v),zero)
out={'status':'PASS_MINUSONE_ALL435_SECOND_SOURCE_GENERIC_RANK_EXACT192_BY_18_POLYNOMIAL_ROW_KERNELS','all435_columns_verified_every_coefficient':True,'independent_row_kernels':18,'independence_reason':'D times identity on18 complementary monomialrows','generic_rank_upper':192,'positive_generic_rank192_prime':1009,'positive_generic_rank192_tau':9,'D_degree':D.degree(),'max_numerator_degree':d['max_numerator_degree'],'seconds':time.monotonic()-st};Path('work/5835_minusone_second_generic_rank.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
