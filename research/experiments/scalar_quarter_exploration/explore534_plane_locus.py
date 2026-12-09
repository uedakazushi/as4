exec(open('work/explore533_apolar.py').read().split("if __name__")[0])
from functools import reduce
x=s.symbols('x1:4')
for axisnum in range(4):
 J=mat([axis[axisnum]]);JJ=getideal(J);V=null(JJ[2]);others=[j for j in range(4)if j!=axisnum];M=[]
 for a in range(4):
  row=[]
  for c in range(V.ncols()):row.append(sum(x[ell]*sum(int(coordinates[2][4*a+j,b])*int(V[b,c])for b in range(6))for ell,j in enumerate(others)))
  M.append(row)
 M=s.Matrix(M);minors=[s.Poly(M[list(rs),:].det(),*x,modulus=p)for rs in combinations(range(4),3)];gg=reduce(s.gcd,minors);print('AXIS',axisnum,'GCD',gg.as_expr(),'DEGREES',[a.total_degree()for a in minors],flush=True)
 gb=s.groebner([m.as_expr()for m in minors],*x,modulus=p);print('BASIS',[str(q)for q in gb.polys],flush=True)
