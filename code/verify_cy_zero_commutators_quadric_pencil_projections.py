"""Exact checks for all seven quadratic-pencil projection types.

The manuscript proves geometric coverage, including everywhere-degenerate
metric charts. The finite checks are identities and exact product kernels.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s

def main():
 Y=s.symbols('a b c d');a,b,c,d=Y;u,v=s.symbols('u v');z=s.symbols('z:6');pairs=list(combinations_with_replacement(range(6),2));mons=[s.prod(Y[i] for i in inds) for inds in combinations_with_replacement(range(4),4)]
 models={'1111':[a*b,a*c,a*d,b*c,b*d,c*d],'211':[b*b,a*c,a*d,b*c,b*d,c*d],'22':[b*b,d*d,a*c,a*d,b*c,b*d],'31':[a*c-b*b,b*c,c*c,a*d,b*d,c*d],'4':[a*c-b*b,a*d-b*c,b*d,c*c,c*d,d*d],'line':[a*a,a*b,b*b,b*c,a*c-b*d,a*d],'double':[a*a,a*b,b*b,c*c,c*d,d*d]}
 dets={'1111':-u*u*v*v*(u+v)**2/64,'211':-u**4*v*v/64,'22':-u**4*v*v/64,'31':-u**6/64,'4':-u**6/64,'line':-v**6/64,'double':u**3*v**3/16};reports=[]
 for name,qs in models.items():
  mat=s.Matrix([[s.Poly(qs[i]*qs[j],*Y).coeff_monomial(m) for i,j in pairs] for m in mons]);ker=mat.nullspace();assert len(ker)==2
  polys=[s.expand(sum(vv*z[i]*z[j] for vv,(i,j) in zip(col,pairs))) for col in ker];A0=s.hessian(polys[0],z)/2;A1=s.hessian(polys[1],z)/2;A=u*A0+v*A1;det=s.factor(A.det());assert s.expand(det-dets[name])==0
  T=(A0+A1).inv()*A0;flat=lambda X:s.Matrix(list(X));powers=s.Matrix.hstack(flat(s.eye(6)),flat(T),flat(T*T),flat(T**3));expected=2 if name in ['line','double'] else 3;assert powers.rank()==expected
  reports.append({'name':name,'quadrics':list(map(str,qs)),'quadratic_relations':list(map(str,polys)),'pencil_determinant':str(det),'generator_ranks':[A0.rank(),A1.rank()],'minimal_polynomial_degree':expected})
 # Each finite scheme is embedded by all sections of its length-four algebra.
 # Multiplication kernels give exactly the six quadrics in the displayed table.
 lengths={'1111':[1,1,1,1],'211':[2,1,1],'22':[2,2],'31':[3,1],'4':[4]};sympairs=list(combinations_with_replacement(range(4),2))
 for name,parts in lengths.items():
  basis=[(j,e) for j,n in enumerate(parts) for e in range(n)];mult=s.zeros(4,10)
  for k,(i,j) in enumerate(sympairs):
   bi,ei=basis[i];bj,ej=basis[j]
   if bi==bj and ei+ej<parts[bi]:mult[basis.index((bi,ei+ej)),k]=1
  coefficients=s.Matrix([[s.Poly(q,*Y).coeff_monomial(Y[i]*Y[j]) for q in models[name]] for i,j in sympairs]);assert mult.rank()==4 and coefficients.rank()==6 and mult*coefficients==s.zeros(4,6)
 # Local scheme-theoretic recovery of the base locus from B=r=0.
 bb=s.Matrix(s.symbols('b:3'));tt=s.Matrix(s.symbols('t:3'));B=bb.dot(bb);r=bb.dot(tt);cross=bb.cross(tt)
 assert s.expand(bb[0]*cross[1]-bb[1]*cross[0]-bb[2]*r+tt[2]*B)==0
 assert s.expand(bb[0]*cross[2]-bb[2]*cross[0]+bb[1]*r-tt[1]*B)==0
 assert s.expand(cross[0]**2+bb[0]**2*tt.dot(tt)-B*(tt[1]**2+tt[2]**2)-r*(2*bb[0]*tt[0]-r))==0
 # Every partition occurs in the symmetric-matrix chart, including Jordan cases.
 p,q=s.symbols('p q');conic=s.Matrix([p*p-q*q,s.I*(p*p+q*q),2*p*q]);assert s.expand(conic.dot(conic))==0
 M={'1111':s.diag(0,1,2),'211':s.Matrix([[1,s.I,0],[s.I,-1,0],[0,0,1]]),'22':s.diag(0,0,1),'31':s.Matrix([[0,0,1],[0,0,s.I],[1,s.I,0]]),'4':s.Matrix([[1,s.I,0],[s.I,-1,0],[0,0,0]])}
 expected={'1111':-p**4+6*p*p*q*q-q**4,'211':4*q*q*(p*p+q*q),'22':4*p*p*q*q,'31':-8*p*q**3,'4':4*q**4};quartics={}
 for name,mm in M.items():
  quartic=s.factor((conic.T*mm*conic)[0]);assert s.expand(quartic-expected[name])==0;quartics[name]={'M':str(mm),'quartic_on_conic':str(quartic)}
 assert s.gcd(expected['1111'].subs(p,1),s.diff(expected['1111'].subs(p,1),q))==1
 # In the null nilpotent case the whole degree-two syzygy module is covered.
 y=[a*a,a*b,b*b];qm=[Y[i]*Y[j] for i,j in sympairs];syzygy_map=s.Matrix([[s.Poly(yy*qq,*Y).coeff_monomial(m) for yy in y for qq in qm] for m in mons]);assert syzygy_map.rank()==22
 ell=s.symbols('l:4');nn=s.symbols('n:4');L=sum(ell[i]*Y[i] for i in range(4));N=sum(nn[i]*Y[i] for i in range(4));xx=[-b*L,a*L-b*N,a*N];assert s.expand(sum(x*y for x,y in zip(xx,y)))==0
 coeff=s.Matrix([[s.Poly(s.diff(x,c),*Y).coeff_monomial(mm) for c in [*ell,*nn]] for x in xx for mm in qm]);assert coeff.rank()==8
 # Self-adjoint square-zero normal form of rank3, with a smooth rank6 quadric.
 A=s.zeros(6);A[:3,3:]=s.eye(3);A[3:,:3]=s.eye(3);P=s.zeros(6);P[3:,3:]=s.eye(3);T=A.inv()*P;assert T*T==s.zeros(6) and T.rank()==3 and A.rank()==6
 # On the line-base chart all full-rank marked relations are equivalent.
 alpha,beta,gamma,delta=s.symbols('alpha beta gamma delta');Q=z[0]*z[3]-z[1]*z[4]-z[2]*z[5];P=z[0]*z[2]-z[1]**2
 zz={z[3]:z[3]+alpha*z[1]+beta*z[2],z[4]:z[4]+alpha*z[0]+(beta-gamma)*z[1]-delta*z[2],z[5]:z[5]+gamma*z[0]+delta*z[1]}
 assert s.expand(Q.subs(zz,simultaneous=True)-Q-(beta-gamma)*P)==0
 report={'status':'PASS','scope':'All six-dimensional quadric systems with a rank6 relation, integral three-dimensional CI(2,2) image: five curvilinear length-four base schemes, one reduced-line base scheme, one base-free double-cover system.',
 'projections':reports,'finite_base_algebra_kernels':'all five rank4 multiplication maps and six-dimensional kernels verified','symmetric_matrix_representatives':quartics,
 'null_metric_criterion':'The proof shows everywhere-degenerate tangent metric iff T^2 belongs to span(I,T), T=A^-1P; the two possible minimal polynomials give the double-cover and line-base cases.',
 'nilpotent_syzygy_ranks':{'product_map':22,'two_linear_syzygy_generators':8},'line_base_marked_relations':'All full-rank members equivalent by c,d shifts; displayed universal identity verified.',
 'limitations':['Projection classification only; AS regularity and full algebra isomorphisms of the six degree1 projections remain open.','CI(2,3), CI(2,4), independent audit and full novelty search remain open.']}
 (Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_quadric_pencil_projections_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all seven product kernels and pencils, all five length-four scheme algebras, base-scheme identities, null syzygies and marked line-base normalization',flush=True)
if __name__=='__main__':main()
