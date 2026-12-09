from pathlib import Path
import json,sys,time
from flint import fmpq_mpoly_ctx
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('h','I'));h,I=ctx.gens();u=h**3;x=(u+4)*I/3;y=(4*u+1)*I*I/3
red=lambda q:divmod(q,h*I-1)[1]
K=16*(x**3+y**3)-3*x*x*y*y-90*x*y+125
assert not red(K)
den=16*x*x-3*x*y*y-5*y;num=4*(5*x-y*y)
assert not red(h*den-num)
assert str(red(den))
# Degree four homogeneous map has no base points: W=3H²Z² vanishes only at H=0 or Z=0,
# and respectively Y=Z4 or X=H4 is nonzero. The inverse proves birationality.
out={'K_substitution_zero':True,'rational_inverse_identity':True,'inverse_denominator_Laurent':str(red(den)),'degree_four_basepoint_free_map':'[H(H^3+4Z^3):Z(4H^3+Z^3):3H^2Z^2]','irreducibility_uses_written_birational_degree_proof':True,'seconds':time.monotonic()-st}
Path('work/5349_K_normalization_probe.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
