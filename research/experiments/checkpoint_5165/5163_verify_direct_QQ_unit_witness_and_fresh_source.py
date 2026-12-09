from pathlib import Path
import sys,json,gzip,re,time
sys.path.insert(0,str(Path('code').resolve()))
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_resonant_Szero_V11zero_exclusion import verify_two_coordinate_atlas
st=time.monotonic();names=('z','A','B','C','D','f','j','p','x','y');ctx=fmpq_mpoly_ctx.get(names);text=Path('work/5154_Szero_V11zero_Singular_lift_0.stdout').read_text();assert'LIFT_VERIFIED_UNIT'in text;rows={int(m.group(1))-1:m.group(2)for line in text.splitlines()if(m:=re.fullmatch(r'COEF (\d+) (.*)',line))};assert set(rows)==set(range(32));coeff=[fmpq_mpoly(rows[j],ctx)for j in range(32)];lines=Path('work/5151_Szero_V11zero_Gamma_satP.in').read_text().splitlines();sources=[q.strip()for q in'\n'.join(lines[2:]).split(',')];P=fmpq_mpoly(sources[-1],ctx);I=[fmpq_mpoly(q,ctx)for q in sources[:-1]]+[ctx.gen(0)*P-1];assert len(I)==32;total=ctx.constant(0)
for i,(a,b)in enumerate(zip(I,coeff)):
 total+=a*b
 if i%8==7:print('DIRECT_QQ_INDEPENDENT_PRODUCT_PROGRESS',i+1,len(total.to_dict()),time.monotonic()-st,flush=True)
assert total==ctx.constant(1);print('PASS_DIRECT_QQ_INDEPENDENT_FLINT_PRODUCT_IDENTITY',time.monotonic()-st,flush=True)
record={'status':'PASS_EXACT_QQ_SZERO_V11ZERO_UNIT_IDENTITY_MOD_GAMMA','variables':names,'sources':[str(p)for p in I],'coefficients':[str(p)for p in coeff],'identity_sum_sources_times_coefficients_equals_one':True,'discovery_method':'Direct characteristic-zero Singular lift with corrected scalar matrix product; independent python-flint multiplication and fresh original source binding. The earlier CRT recovery did not complete and is NOT used.','finite_field_not_an_assumption':True,'independent_identity_seconds':time.monotonic()-st};result=verify_two_coordinate_atlas(Path('.'),record);record['fresh_original_source_binding_and_independent_replay']=result;record['seconds']=time.monotonic()-st
with gzip.GzipFile('work/5163_Szero_V11zero_QQ_unit_witness.json.gz','wb',mtime=0)as f:f.write((json.dumps(record,indent=2)+'\n').encode())
Path('work/5163_Szero_V11zero_fresh_QQ_verification.json').write_text(json.dumps({k:v for k,v in record.items()if k not in['sources','coefficients']},indent=2)+'\n');print(record['status'],record['seconds'],flush=True)
