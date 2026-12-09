"""Complete candidate reduction on the open crossed-commutator chart; AS regularity remains open."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_segre_two_squares_external import x,g,A,B,C,D,F,U,Km,E,J
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank

u,z=s.symbols('u z');aa,bb,cc,dd,ee=s.symbols('aa bb cc dd ee');v,e=s.symbols('v e')
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+Km*D[:,0]/x[9])
POLYS=[aa*cc+bb*bb-2*bb,-aa*dd+bb*cc,32*aa*ee-bb-32*cc*cc+64*dd,
 32*aa*ee+32*bb*dd-bb,32*bb*ee-32*cc*dd+cc-64*ee,32*cc*ee+32*dd*dd-dd]

def surface():
 return {x[0]:aa,x[1]:-bb,x[2]:-cc,x[3]:bb,x[4]:-cc,x[5]:cc,x[6]:-dd,x[7]:dd,x[8]:ee,
 x[9]:1,x[10]:8,x[11]:0,x[12]:0,x[13]:s.Rational(1,8),x[14]:1,g:s.Rational(1,8)}

def finite_chart():return {aa:aa,bb:aa*v,cc:2*v-aa*v*v,dd:2*v*v-aa*v**3,ee:v/32-2*v**3+aa*v**4}
def infinity_chart():return {aa:0,bb:2,cc:0,dd:s.Rational(1,32),ee:e}

def main():
 root=Path(__file__).resolve().parents[1]
 sub={x[9]:1,x[10]:u,x[11]:0,x[12]:0,x[13]:z,x[14]:1}
 beta=B[4,:].subs(sub);T=s.Matrix.hstack(*beta.nullspace());Sch=(T.T*D.subs(sub)*T).applyfunc(s.expand)
 G=s.groebner(list(Sch),g,*x[:9],u,z,order='grevlex')
 for f in [g-s.Rational(1,8),z*z-s.Rational(1,64),x[1]+x[3],x[2]+x[5],x[4]+x[5],x[6]+x[7]]:
  assert G.reduce(f)[1]==0
 for i in [3,5,7,8]:assert G.reduce(x[i]*(u-64*z))[1]==0
 # The bad line (including the nondecomposable-beta branch) is excluded uniformly.
 bad={w:s.Integer(0) for w in x};bad.update({x[0]:aa,x[9]:1,x[10]:u,x[13]:s.Rational(1,8),x[14]:1,g:s.Rational(1,8)})
 lower=symbolic_relation_rank(R.subs(bad),3,[aa,u]);assert lower['generic_rank']==42
 # Six equations give exactly every remaining rank-six candidate.
 surf=surface();SG=s.groebner(POLYS,aa,bb,cc,dd,ee,domain=s.QQ,order='grevlex')
 Se=(Sch.subs({u:8,z:s.Rational(1,8)}).subs(surf)).applyfunc(s.expand)
 GS=s.groebner(list(Se),aa,bb,cc,dd,ee,domain=s.QQ,order='grevlex')
 for f in Se:assert SG.reduce(f)[1]==0
 for f in POLYS:assert GS.reduce(f)[1]==0
 for chart in [finite_chart(),infinity_chart()]:
  assert all(s.expand(f.subs(chart,simultaneous=True))==0 for f in POLYS)
 # Uniform relation basis has a constant coordinate minor, even at the boundary charts.
 RC=s.zeros(11,6);RC[:4,:4]=s.eye(4);RC[5:,:4]=B[:4,:].T*A.inv();RC[5:,4]=B[4,:].T
 RC[4,5]=1;RC[5:,5]=D[:,0]/x[9]
 assert (E*RC-R).applyfunc(s.cancel)==s.zeros(16,6)
 RCs=RC.subs(surf);rows=[0,1,2,3,4,5];assert RCs[rows,:].det()==-1
 small=s.diag(A,0).row_join(B).col_join(B.T.row_join(C+g*J)).subs(surf)
 projection=(small-RCs*RCs[rows,:].inv()*small[rows,:]).applyfunc(s.expand)
 assert all(SG.reduce(f)[1]==0 for f in projection)
 # Full normalized-tensor orbit action, including the only non-scalar component.
 G0=s.Matrix([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]])
 assert G0*G0==-s.eye(4);TT=s.kronecker_product(G0,G0)
 Fs=F.subs(surf);involution={aa:-aa,bb:bb,cc:-cc,dd:dd,ee:-ee}
 assert (TT*Fs*TT.T-Fs.subs(involution,simultaneous=True)).applyfunc(s.expand)==s.zeros(16)
 fi=finite_chart();invfinite={aa:-aa,v:-v}
 assert all(s.expand(fi[w].subs(invfinite,simultaneous=True)-fi[w]*(-1 if w in [aa,cc,ee] else 1))==0 for w in [aa,bb,cc,dd,ee])
 # Algebraic normalization of an arbitrary beta with s,t,z nonzero.
 rr,ss,tt,vv,ww,zz,uu,eps=s.symbols('rr ss tt vv ww zz uu eps',nonzero=True)
 P=s.Matrix([[rr,-rr*vv/zz],[0,rr*tt]])
 Q=s.Matrix([[eps*rr,-eps*rr*ww/zz],[0,eps*rr*ss]])
 ZZ=s.Matrix([[uu,vv],[ww,zz]]);Znew=(P*ZZ*Q.T/(eps*(rr*tt)*(eps*rr*ss))).applyfunc(s.cancel)
 # eps²=1; these expressions are stated without relying on a symbolic sign simplification.
 assert s.cancel(Znew[0,1])==0 and s.cancel(Znew[1,0])==0
 assert s.cancel(Znew[0,0]-(uu-vv*ww/zz)/(eps*ss*tt))==0
 assert s.cancel(Znew[1,1]-zz/eps)==0
 report={'status':'PASS','scope':'U=<ac,ad,bc,bd,a²+c²>, actual commutator has s=b_ab, t=b_cd and z=b_bd all nonzero.',
 'full_rank_equation_groebner_basis':[str(f.as_expr()) for f in G.polys],
 'forced_normalization':'After the complete stabilizer action, beta=ab+8ac+(1/8)bd+cd=(a-d/8) wedge (b+8c), gamma=1/8.',
 'excluded_bad_line_uniform_certificate':lower,'candidate_surface_equations':list(map(str,POLYS)),
 'complete_remaining_candidate_charts':{'finite':{str(w):str(y) for w,y in finite_chart().items()},'finite_domain':'aa arbitrary, v!=0','infinity':{str(w):str(y) for w,y in infinity_chart().items()},'infinity_domain':'e arbitrary'},
 'normalized_top_isomorphisms':'finite (aa,v)~(-aa,-v); infinity e~ -e; no cross-chart identification.',
 'normalized_top_stabilizers':'Scalars only, except the infinity point e=0 where scalar multiples of G0 also stabilize the top; G0²=-I.',
 'conditional_AS_consequence':'Every AS algebra in this open chart must be one of these candidates; on any regular subset these top-orbit conditions give all graded algebra isomorphisms and automorphisms.',
 'limitations':['AS regularity of both remaining candidate charts is not proved. Low-degree Hilbert agreement is not used as a regularity proof.','The s=0, t=0 or z=0 crossed branches remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_two_squares_cross_open_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: open crossed two-square chart; complete rank-six surface, uniform bad-line exclusion and all normalized top orbits; regularity remains open')
if __name__=='__main__':main()
