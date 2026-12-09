from pathlib import Path
exec(Path('work/5481_global_tzero_synthesis_probe.py').read_text().split('Hctx=')[0])
from functools import cache
@cache
def pf(ix):
 if not ix:return o
 return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
P=pf(tuple(range(6)));PJ=P.compose(*sub);assert PJ==P or PJ==-P
assert all(p.compose(*sub)==v for p,v in zip(TV,V))
assert all(N[row][j]==ctx.constant(int(i==j))for i,row in enumerate(family['compact_free_rows'])for j in range(12))
print('GLOBAL_P_J_FACTOR',1 if PJ==P else-1,'J_SQUARE_IDENTITY_ALL12','COMPACT_FREE_ROWS_IDENTITY',flush=True)
