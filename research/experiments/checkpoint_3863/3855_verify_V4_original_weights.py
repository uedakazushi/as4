from pathlib import Path
import json,gzip,time
from flint import fmpq
s=Path('work/3636_firstI_x_axis_exact_CAS.py').read_text();s=s[:s.index('for boundary,budget')];exec(compile(s,'fresh_original_axis_QQ_Pf','exec'));st=time.monotonic();W=json.loads(gzip.decompress(Path('work/3855_axis_V4_original_weights.json.gz').read_bytes()));allix=list(itertools.combinations(range(12),8));Ls=[sum((fmpq_mpoly(c,param).compose(x,z,z)*v[k]for k,c in enumerate(row)),z)for row in D['linear_rows']]
for rec,power in zip(W['identities'],W['target_x_powers']):
 ans=z
 for term in rec['source_weights']:
  key=term['source_key'];ii,j=divmod(key,12);coef=ctx.from_dict({(0,)*12+(e,):fmpq(c)for e,c in enumerate(term['coefficients'])if c!='0'});ans+=coef*pf(allix[ii])*v[j]
 target=x**power*P*Ls[rec['target_index']]*v[4];assert ans==target,rec['target_index'];print('PASS_ORIGINAL_AXIS_QQ_IDENTITY',rec['target_index'],'sources',len(rec['source_weights']),'maxxdegree',rec['max_x_degree'],'seconds',time.monotonic()-st,flush=True)
W['status']='PASS_DIRECT_ORIGINAL_AXIS_QQ_THREE_WEIGHTED_P_L_V4_IDENTITIES';W['direct_verification_seconds']=time.monotonic()-st;raw=json.dumps(W,indent=2).encode();Path('work/3855_axis_V4_verified_original_weights.json.gz').write_bytes(gzip.compress(raw,mtime=0));print('PASS_ALL3_ORIGINAL_AXIS_IDENTITIES_ALL_CLOSED_X',time.monotonic()-st,flush=True)
