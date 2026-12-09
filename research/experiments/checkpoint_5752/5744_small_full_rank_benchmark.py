from pathlib import Path
exec(Path('work/5733_double_tau_small_membership_build.py').read_text())
from flint import fmpq_mat
for at in [1,17,347,4096]:
 begin=time.monotonic();A=fmpq_mat(210,435)
 for j,v in enumerate(sv):
  for i,p in v.items():A[i,j]=p(at)
 fill=time.monotonic()-begin;rank=A.rank();print('EXACT_SMALL_FULL_RANK_BENCHMARK',at,rank,'fill',fill,'rankseconds',time.monotonic()-begin-fill,flush=True)
