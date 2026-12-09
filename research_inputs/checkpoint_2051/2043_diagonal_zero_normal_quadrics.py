import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from sympy.polys.matrices import DomainMatrix as DM
source=Path('work/2035_diagonal_zero_point_scheme.py').read_text().split('p=s.symbols',1)[0];ns={};exec(source,ns);R=ns['R'];K=s.QQ_I
# Complete original cubic relation span and its quotient coordinates.
R3=s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R));T=DM.from_Matrix(R3.T).convert_to(K);ANN=T.nullspace().to_Matrix().T;assert (R3.T*ANN).applyfunc(s.expand)==s.zeros(48,20)
piv=list(R.T.rref()[1]);free=[j for j in range(16) if j not in piv];report=[]
for ls,lt in product([1,-1,s.I,-s.I],repeat=2):
 M=s.Matrix.vstack(*[s.Matrix.hstack(*[(ANN[4*word+letter,:]-(ls if letter<2 else lt)*ANN[16*letter+word,:]).T for word in free]) for letter in range(4)])
 null=DM.from_Matrix(M).convert_to(K).nullspace().to_Matrix();dim=null.rows
 if dim:
  forms=[[(divmod(word,4),str(co)) for word,co in zip(free,row) if co] for row in null.tolist()];report.append({'lambdaS':str(ls),'lambdaT':str(lt),'dimension':dim,'forms':forms});print('NORMAL_QUADRICS',report[-1],flush=True)
Path('work/2043_diagonal_zero_normal_quadrics.json').write_text(json.dumps(report,indent=2)+'\n')
