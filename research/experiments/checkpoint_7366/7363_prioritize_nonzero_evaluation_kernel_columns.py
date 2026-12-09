from pathlib import Path
from flint import nmod_mat
import json,time
start=time.monotonic();D=json.load(open('work/7344_degree2_raw.json'));P=D['prime'];nm=len(D['monomials']);nv=D['variables'];dim=D['modular_nullity'];m=[pow(5,a,P)*pow(7,b,P)%P for a,b in D['monomials']];V=nmod_mat(nv//nm,dim,P);records=[]
for j,col in enumerate(D['complete_modular_kernel']):
 for i,c in col:V[i//nm,j]=(int(V[i//nm,j])+c*m[i%nm])%P
R,rank=V.rref();pivots=[next(j for j in range(dim)if int(R[i,j]))for i in range(rank)];assert len(pivots)==rank
for j in pivots:records.append(dict(kernel_column=j,coefficient_nonzero_count=len(D['complete_modular_kernel'][j]),word_support=len({i//nm for i,v in D['complete_modular_kernel'][j]})))
records.sort(key=lambda x:(x['word_support'],x['coefficient_nonzero_count'],x['kernel_column']));selected=[x['kernel_column']for x in records[:16]];Path('work/7363_nonzero_evaluation_selected_kernel_columns.json').write_text(json.dumps(selected)+'\n');report=dict(status='FINITE_KERNEL_EVALUATION_IMAGE_INDEPENDENT_COLUMN_PRIORITIES_ONLY',point=[5,7],prime=P,kernel_dimension=dim,evaluation_image_rank=rank,evaluation_zero_kernel_dimension=dim-rank,independent_image_kernel_columns=pivots,selected_by_word_support=records,first_batch=selected,seconds=time.monotonic()-start,scope='Prioritize kernel columns whose polynomial covectors have independent nonzero values at the admissible sample point. This doesnotproveQQlifting, global row identities, or absence of useful evaluation-zero relations.');Path('work/7363_kernel_evaluation_image_priority.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'image_rank',rank,'firstbatch',selected,'seconds',report['seconds'],flush=True)
