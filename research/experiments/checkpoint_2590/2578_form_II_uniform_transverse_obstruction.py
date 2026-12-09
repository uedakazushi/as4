"""Exact first-order transverse Schur obstruction along the constructed formII family."""
import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();q,z=s.symbols('q z',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:z,y:q,u:1,w:0})for c in row]for row in rec['polynomial_kernel']]);K=s.QQ.frac_field(q);free=[j for j in range(12)if j!=10];v=s.Matrix([0,-1,0,0,s.Rational(1,2),0,0,q,1,0,1,0]);N0=DM.from_Matrix(N.subs(z,0)).convert_to(K);N1=DM.from_Matrix(N.diff(z).subs(z,0)).convert_to(K);vv=DM.from_Matrix(v).convert_to(K)
def alt(vector):
 out=[[K.zero]*12 for _ in range(12)]
 for row,(i,j)in enumerate(PAIRS):co=vector[row][0];out[i][j]=co;out[j][i]=-co
 return DM(out,(12,12),K)
C0=alt((N0*vv).to_list());A=C0.extract(range(6),range(6));B=C0.extract(range(6),range(6,12));U=(-A.inv()*B).vstack(DM.eye(6,K));assert(C0*U).is_zero_matrix;forms=[];pairs=list(itertools.combinations(range(6),2))
for j in free:
 S=U.transpose()*alt([[row[j]]for row in N0.to_list()])*U;rr=S.to_list();forms.append([rr[i][j]for i,j in pairs])
relative=DM([list(row)for row in zip(*forms)],(15,11),K);R0=DM.from_Matrix(relative.to_Matrix().subs(q,0)).convert_to(s.QQ);_,piv=R0.transpose().rref();minor=relative.extract(piv,range(11));det=s.factor(K.to_sympy(minor.det()));rhs0=(U.transpose()*alt((N1*vv).to_list())*U).to_list();rhs=DM([[rhs0[i][j]]for i,j in pairs],(15,1),K);solution=-minor.inv()*rhs.extract(piv,[0]);residual=relative*solution+rhs;report={'status':'PASS_EXACT_GENERIC_TRANSVERSE_OBSTRUCTION'if not residual.is_zero_matrix else'NO_FIRST_ORDER_OBSTRUCTION','scope':'Transverse x first-order Schur system along constructed Q=b²+bc+qac family only; no ambient candidate coverage. Constant chosenminor and residual would make all-closed statement.','relative_minor_determinant':str(det),'minor_rows':list(piv),'relative_rank':relative.rank(),'augmented_rank':relative.hstack(rhs).rank(),'residual':[str(s.factor(K.to_sympy(row[0])))for row in residual.to_list()],'solved_first_order_top':[[free[j],str(s.factor(K.to_sympy(co[0])))]for j,co in enumerate(solution.to_list())],'seconds':time.monotonic()-start};Path('work/2578_form_II_uniform_transverse_obstruction.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
