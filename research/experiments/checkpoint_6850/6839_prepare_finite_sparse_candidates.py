from pathlib import Path
from flint import nmod_mat
import json,gzip,collections
D=json.load(gzip.open('work/6833_current_finite_matrix.json.gz','rt'));p=D['prime'];ns=D['source_count'];keys=D['keys'];words=D['word_rows'];values=D['row_values'];Q=json.load(open('work/6836_finite_four_row_candidates.json'));records=list(Q['candidates']);M=nmod_mat([v[:ns]for v in values],p).transpose();N,dim=M.nullspace();hist=collections.Counter();new=[]
for j in range(dim):
 support=[i for i in range(N.nrows())if int(N[i,j])];hist[len(support)]+=1
 if len(support)!=6:continue
 coeff=[int(N[i,j])for i in support];assert all(sum(c*values[i][col]for i,c in zip(support,coeff))%p==0 for col in range(len(keys)))
 base=[values[i][:ns]for i in support[:-1]];R,rank=nmod_mat(base,p).rref();assert rank==5;columns=[next(c for c in range(ns)if int(R[i,c]))for i in range(5)]
 c=dict(rows=[words[i]for i in support],anchor_source_keys=[keys[i]for i in columns],finite_nullspace_coefficients=coeff);new.append(c);records.append(c)
lines=[str(len(records))]
for c in records:lines.append(' '.join(map(str,[len(c['rows']),*c['rows'],*c['anchor_source_keys']])))
Path('work/6839_finite_sparse_candidates.txt').write_text('\n'.join(lines)+'\n')
r=dict(status='FINITE_SPARSE_SUPPORT_FOUR_AND_SIX_CANDIDATES_ONLY_NOT_CHAR0_IDENTITIES',prime=p,kappa=D['kappa'],tau=D['tau'],rows=len(words),source_columns=ns,finite_nullity=dim,fundamental_nullspace_support_histogram=dict(sorted(hist.items())),projected_four_row_candidates=Q['candidates'],six_row_fundamental_circuits=new,candidates=records,scope='Full finite augmented entries checked; exact cofactor identities, common-factor division, known-unit row coefficient and actual negatives are still mandatory.')
Path('work/6839_finite_sparse_candidates.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],'four',len(Q['candidates']),'six',len(new))
