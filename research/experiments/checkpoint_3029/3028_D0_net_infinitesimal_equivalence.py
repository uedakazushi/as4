from pathlib import Path
import sympy as s,json,time
start=time.monotonic();a,b,c,d,x,y=s.symbols('a b c d x y');z=[a,b,c,d];v=s.symbols('q0:16');X=s.Matrix(4,4,v);q=[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+x*a*a+y*a*c];equations=[]
def coeff(p,mon):return s.Poly(s.expand(p),*z).coeff_monomial(mon)
for i,f in enumerate(q):
 df=sum(s.diff(f,z[j])*sum(X[j,k]*z[k]for k in range(4))for j in range(4))
 if i==5:df=df-a*a-x*a*c/2
 equations.extend([coeff(df,a*a)+coeff(df,b*d)-x*coeff(df,b*b),coeff(df,a*c)+coeff(df,d*d)-y*coeff(df,b*b),coeff(df,b*c)-coeff(df,b*b),coeff(df,c*c)])
A,B=s.linear_eq_to_matrix([s.expand(eq.subs(y,x*x/4))for eq in equations],v);rows=[]
for xx in [-2,2,4,1]:
 M=A.subs(x,xx);N=B.subs(x,xx);ra=M.rank();rb=M.row_join(N).rank();r={'x':xx,'y':str(s.Rational(xx*xx,4)),'Lie_action_rank':ra,'augmented_rank_for_dx1_dy_xover2':rb,'curve_tangent_in_GL_orbit':ra==rb};rows.append(r);print(r,flush=True)
out={'status':'EXACT_QQ_INFINITESIMAL_ORBIT_DIAGNOSTIC','point_results':rows,'seconds':time.monotonic()-start};Path('work/3028_D0_net_infinitesimal_equivalence.json').write_text(json.dumps(out,indent=2)+'\n')
if all(r['curve_tangent_in_GL_orbit']for r in rows):
 sol=s.linsolve((A,B),v);print('GENERIC_LIE_SOLUTION',sol,flush=True);out['generic_solution']=str(sol);out['seconds']=time.monotonic()-start;Path('work/3028_D0_net_infinitesimal_equivalence.json').write_text(json.dumps(out,indent=2)+'\n')
