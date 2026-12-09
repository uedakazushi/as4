from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq_mpoly
D=json.load(open('work/4581_diagonal_nine_variable_sources.json'));ctx=fmpq_mpoly_ctx.get(tuple(D['context']));n,*w=ctx.gens();perm=[4,0,7,2,8,5,1,6,3];sub=[n]+[w[j]for j in perm]
for key in ['Q','Pf','V']:D[key]=[str(fmpq_mpoly(s,ctx).compose(*sub))for s in D[key]]
D['P']=str(fmpq_mpoly(D['P'],ctx).compose(*sub));D['coordinate_permutation']=perm;D['status']='SAME_RAW_ORIGINAL_IDEAL_AFTER_CONSTANT_COORDINATE_PERMUTATION';Path('work/4589_diagonal_permuted_sources.json').write_text(json.dumps(D)+'\n')
s=Path('work/4586_replay_diagonal_all_unit_divisions.py').read_text().replace('4582_diagonal_commutative_vectors','4589_diagonal_permuted_vectors').replace('4586','4590');Path('work/4590_replay_permuted_unit_divisions.py').write_text(s)
s=Path('work/4587_diagonal_unit_bad_inventory.py').read_text().replace('4582_diagonal_commutative_vectors','4589_diagonal_permuted_vectors').replace('4586','4590').replace('4587_diagonal_unit_bad_inventory','4591_permuted_unit_bad_inventory');Path('work/4591_permuted_unit_bad_inventory.py').write_text(s)
