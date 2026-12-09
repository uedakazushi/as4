from pathlib import Path
import time,json,itertools
from flint import fmpq_mat
p=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_q_one_complete.py');s=p.read_text();s=s[:s.index('GG=[')];s=s.replace('c for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[2]','c*(-1)**int(m[0]+m[1]) for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[2]');s=s.replace('G0[2][0]=fmpq(1,2)','G0[2][0]=fmpq(-1,2)');s=s.replace('sub=V+[one,one,zero]','sub=V+[-one,-one,zero]');ns={'__file__':str(p.resolve())};exec(compile(s,'fresh_minus1_source','exec'),ns);P=ns['P'];Q=ns['Q'];u=ns['u'];cols=[q*v for q in Q for v in u];dd=[q.to_dict()for q in cols];pd=P.to_dict();mons=sorted(set(pd)|{m for d in dd for m in d});M=fmpq_mat([[d.get(m,0)for d in dd]+[pd.get(m,0)]for m in mons]);R,rk=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)];print('QQ_CUBIC_SOURCE_AUGMENTED_RANK',rk,'columns',len(cols),'target_pivot',len(cols)in piv,flush=True)
if len(cols)not in piv:
 coeff=[ns['fmpq'](0)]*len(cols)
 for i,j in enumerate(piv):coeff[j]=R[i,len(cols)]
 assert sum((c*q for c,q in zip(coeff,cols)),ns['zero'])==P
 out={'status':'PASS_EXACT_Q_MINUS1_P_IN_NECESSARY_QUADRICS','identity':'P=sum(c[i,j]*Q[i]*u[j])','nonzero_coefficients':[[i//9,i%9,str(c)]for i,c in enumerate(coeff)if c],'source_rank':rk,'P':str(P),'seconds':time.monotonic()-ns['start']};Path('work/4294_q_minus1_cubic_identity.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
