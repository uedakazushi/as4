from pathlib import Path
prefix=Path('work/3273_new_C21_direct_target_comparison.py').read_text().split('targets=')[0]
exec(compile(prefix,'newC21_native_projected_rows','exec'))
from flint import nmod_mat
sel=pw['initial_selected_source_indices'];old=[dec(pw['expected_projected_sources'][str(i)])for i in sel];support=set().union(*(set(r.groups())for r in old));X,Y=690030060,22533728;prime=1000000007;sp=list(ctx.gens());sp[-2]=ctx.constant(X);sp[-1]=ctx.constant(Y);mm=sorted(support)
def values(r):return {m[:12]:int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for m,c in r.p.compose(*sp).to_dict().items()}
vals=[values(r)for r in old];A=nmod_mat([[dd.get(m,0)for dd in vals]for m in mm],prime);rank=A.rank();results=[]
for k,r in enumerate(rows):
 inside=set(r.groups())<=support;rec={'variable':k,'terms':len(r.p),'compact_monomials':len(r.groups()),'inside_old49_support':inside}
 if inside and r:
  dd=values(r);M=nmod_mat([[A[i,j]for j in range(49)]+[dd.get(m,0)]for i,m in enumerate(mm)],prime);rec['rank_with_old49_at_bad_GF_point']=M.rank()
 results.append(rec);print('NEW_C21_SUPPORT',rec,flush=True)
Path('work/3274_new_C21_block_support_diagnostic.json').write_text(json.dumps({'status':'EXACT_SUPPORT_GF_POINT_SELECTION_NOT_CLOSED_PROOF','results':results,'seconds':time.monotonic()-s},indent=2)+'\n')
