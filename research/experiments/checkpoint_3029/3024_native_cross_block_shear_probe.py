from pathlib import Path
prefix=Path('work/2994_DLC_localized_zero_module.py').read_text().split("with gzip.open('work/2992_iterated_cubic.binary.gz'")[0]
exec(compile(prefix,'native_context','exec'))
from flint import nmod_mat
prime=1009;xx,ee=7,11;C=nn['C'];coeff={};inverses={}
for r in range(12):
 for c in range(12):
  values=[0]*12
  for m,q in C[r][c].to_dict().items():
   assert sum(m[:12])==1;i=next(j for j,e in enumerate(m[:12])if e);den=int(q.denominator)
   if den not in inverses:inverses[den]=pow(den,-1,prime)
   values[i]=(values[i]+int(q.numerator)*inverses[den]*pow(xx,int(m[-2]),prime)*pow(ee,int(m[-1]),prime))%prime
  coeff[r,c]=values
A=nmod_mat([[coeff[r,k][i]for k in range(6)]for i in range(11)for r in range(6)],prime);B=nmod_mat([[coeff[r,6+c][i]for c in range(6)]for i in range(11)for r in range(6)],prime);Aug=nmod_mat([[int(A[i,j])for j in range(6)]+[int(B[i,j])for j in range(6)]for i in range(A.nrows())],prime);out={'status':'POINT_GF_STRUCTURAL_PROBE_ONLY','point':[xx,ee],'prime':prime,'A_stack_rank':A.rank(),'AB_augmented_rank':Aug.rank(),'cross_block_depends_only_on_S_after_fixed_SS_shear':A.rank()==Aug.rank()};Path('work/3024_native_cross_block_shear_probe.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
