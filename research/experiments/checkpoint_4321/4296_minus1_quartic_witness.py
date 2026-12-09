from pathlib import Path
import json,itertools,time
from flint import fmpq_mat
s=Path('work/4294_q_minus1_cubic_identity.py').read_text();s=s[:s.index("P=ns['P']")];exec(compile(s,'fresh_minus1_prepare','exec'));P=ns['P'];Q=ns['Q'];u=ns['u'];pf=ns['pf'];pairs=list(itertools.combinations_with_replacement(range(9),2));pfsets=list(itertools.combinations(range(12),8));cols=[q*u[i]*u[j]for q in Q for i,j in pairs]+[pf(ix)for ix in pfsets];targets=[P*v for v in u];ds=[q.to_dict()for q in cols];tds=[q.to_dict()for q in targets];mons=sorted({m for d in ds+tds for m in d});M=fmpq_mat([[d.get(m,0)for d in ds+tds]for m in mons]);R,rk=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)];print('EXACT_QQ_M4_PU',len(mons),len(cols),rk,'targetpivots',[j-len(cols)for j in piv if j>=len(cols)],flush=True)
if all(j<len(cols)for j in piv):
 records=[]
 for k,target in enumerate(targets):
  coeff=[ns['fmpq'](0)]*len(cols)
  for i,j in enumerate(piv):coeff[j]=R[i,len(cols)+k]
  assert sum((c*q for c,q in zip(coeff,cols)),ns['zero'])==target;records.append([[j,str(c)]for j,c in enumerate(coeff)if c])
 out={'status':'PASS_Q_MINUS1_ALL_NINE_EXACT_P_U_IDENTITIES','records':records,'source_rank':rk,'sources':len(cols),'monomials':len(mons),'seconds':time.monotonic()-ns['start']};Path('work/4296_minus1_quartic_witness.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL_LITERAL_IDENTITIES',out['seconds'],flush=True)
