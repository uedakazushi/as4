from pathlib import Path
from flint import fmpq_mpoly_ctx
c=fmpq_mpoly_ctx.get(('I','H','y'));I,H,y=c.gens();z=c.constant(0);red=lambda q:divmod(q,H*I-1)[1]
C=(-4*H**3+H*H*y+1)*I*I/2
E=red(-2*H*H-H*C+H*y+C*y/2-I-C*I*I/2)
F2=red(2*E*H*H+4*H**4+2*H**3*C-2*H**3*y-H*H*C*y+2*H+C)
T=E+2*H*H+H*C-H*y;K1=red((H+C)*T+1)
print('F2_ZERO',not F2);print('C',C);print('E',E)
def clear(q):
 if not q:return q
 n=max(ex[0]for ex in q.monoms());out=z
 for ex,a in q.to_dict().items():out+=a*H**(ex[1]+n-ex[0])*y**ex[2]
 return out
print('K1',clear(K1).factor());print('Efactor',clear(E).factor())
