import sys,json
sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
E=s.symbols('a b c d');mons=[E[i]*E[j] for i in range(4) for j in range(i,4)]
B0=s.Matrix([[1,0,0,0],[0,0,1,0]]);C0=s.Matrix([[0,1,0,0],[0,0,0,1]]);B1=s.Matrix([[1,0,0,0],[0,1,0,0]]);C1=s.Matrix([[0,1,0,0],[0,0,1,0]])
cases=[('balanced_rank1',B0,C0,E[0],E[1]),('balanced_rank2_nondeg',B0,C0,E[0],E[3]),('balanced_rank2_square',B0,C0,E[1],E[0]+E[3]),('unbalanced_distinct',B1,C1,E[0],E[2]),('unbalanced_double',B1,C1,E[1],E[0]),('unbalanced_triple',B1,C1,E[0],E[3])];out=[]
def coeff(v):return s.Matrix([s.Poly(v,*E).coeff_monomial(e) for e in E])
def qcol(q):return s.Matrix([s.Poly(q,*E).coeff_monomial(m) for m in mons])
for name,Mb,Mc,b,c in cases:
 assert Mb*coeff(c)==Mc*coeff(b);X=s.Matrix.hstack(*[qcol(b*e) for e in E],*[qcol(c*e) for e in E]);M=Mb.row_join(Mc);assert X.rank()==7 and M.rank()==2
 for col in X.nullspace():assert M*col==s.zeros(2,1)
 U=s.Matrix.hstack(*[X*col for col in M.nullspace()]);basis=U.columnspace();assert len(basis)==5;quadrics=[s.expand(sum(co*m for co,m in zip(col,mons))) for col in basis]
 # A quotient basis ofSym²/U0 includes the three binary and twoSV residuals.
 B=s.Matrix.hstack(*basis);extra=[]
 for m in mons:
  col=qcol(m)
  if s.Matrix.hstack(B,col).rank()>B.cols:extra.append(m);B=B.row_join(col)
 assert len(extra)==5
 # Choose a complement ofS to produce a nondegenerate binary restriction.
 T=s.Matrix.hstack(coeff(b),coeff(c));complement=[]
 for e in E:
  if s.Matrix.hstack(T,coeff(e)).rank()>T.cols:complement.append(e);T=T.row_join(coeff(e))
 assert len(complement)==2
 q=s.expand(complement[0]*complement[1]);assert s.Matrix.hstack(U,qcol(q)).rank()==6
 # All support charts,including scheme lengths,are retained as exact Groebner bases.
 charts=[]
 for axis in E:
  vv=[x for x in E if x!=axis];g=s.groebner([x.subs(axis,1) for x in quadrics+[q]],*vv);charts.append({'axis':str(axis),'ideal':list(map(str,g))})
 # Uniformpencil:explicitminorshavegcd1 ontheprojectiveline.
 r,t=s.symbols('r t');A=r*Mb+t*Mc;minors=[s.expand(A[:,list(ix)].det()) for ix in __import__('itertools').combinations(range(4),2)];gcd=s.gcd_list(minors);assert gcd==1
 rec={'name':name,'S':[str(b),str(c)],'Mb':Mb.tolist(),'Mc':Mc.tolist(),'U0':list(map(str,quadrics)),'quotient_basis':list(map(str,extra)),'complement':list(map(str,complement)),'sample_extra_quadric':str(q),'sample_projection':list(map(str,quadrics+[q])),'sample_affine_base_charts':charts,'scope':'Six explicit compatible uniform-rank pencil configurations;orbitcoverage and ASregularity NOTasserted.'};out.append(rec);print(name,'S',b,c,'U0',quadrics,'sampleq',q,'charts',charts,flush=True)
Path('work/1895_two_point_Kronecker_models.json').write_text(json.dumps(out,indent=2,default=int)+'\n')
