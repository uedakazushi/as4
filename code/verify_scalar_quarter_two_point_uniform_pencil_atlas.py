"""Complete six-orbit atlas of marked (S,U0) with uniformly surjective multiplication pencil."""
import json,itertools
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_uniform_pencil_atlas'
Y=s.symbols('a b c d');a,b,c,d=Y;mons=[Y[i]*Y[j] for i in range(4) for j in range(i,4)]
Mb0=s.Matrix([[1,0,0,0],[0,0,1,0]]);Mc0=s.Matrix([[0,1,0,0],[0,0,0,1]])
Mb1=s.Matrix([[1,0,0,0],[0,1,0,0]]);Mc1=s.Matrix([[0,1,0,0],[0,0,1,0]])
x,y,z,w=s.symbols('x y z w');T=s.Matrix([[x,z],[y,w]]);H=T.T;G0=s.kronecker_product(s.eye(2),T.T);G1=s.diag(s.Matrix([[x*x,2*x*y,y*y],[x*z,x*w+y*z,y*w],[z*z,2*z*w,w*w]]),1)
assert Mb0*G0==x*Mb0+y*Mc0 and Mc0*G0==z*Mb0+w*Mc0
assert (Mb1*G1-H*(x*Mb1+y*Mc1)).applyfunc(s.expand)==s.zeros(2,4)
assert (Mc1*G1-H*(z*Mb1+w*Mc1)).applyfunc(s.expand)==s.zeros(2,4)
assert s.factor(G0.det())==T.det()**2 and s.factor(G1.det())==T.det()**3
# All pointwise-pencil stabilizers, not only displayed transformations.
records=[]
for Mb,Mc,expected in [(Mb0,Mc0,4),(Mb1,Mc1,5)]:
 gg=s.symbols('g:16');hh=s.symbols('h:4');G=s.Matrix(4,4,gg);J=s.Matrix(2,2,hh);eq=list(Mb*G-J*Mb)+list(Mc*G-J*Mc);A=s.linear_eq_to_matrix(eq,gg+hh)[0];basis=A.nullspace();assert len(basis)==expected
 pp,qq,rr,ss=s.symbols('P Q R S');K=s.Matrix([[pp,qq],[rr,ss]])
 if expected==4:GG=s.kronecker_product(K,s.eye(2));JJ=K
 else:
  ell0,ell1,ell2,kk=s.symbols('ell0 ell1 ell2 kk');GG=s.diag(pp,pp,pp,kk);GG[3,0]=ell0;GG[3,1]=ell1;GG[3,2]=ell2;JJ=pp*s.eye(2)
 assert Mb*GG==JJ*Mb and Mc*GG==JJ*Mc
 params=[pp,qq,rr,ss] if expected==4 else [pp,ell0,ell1,ell2,kk];cols=s.Matrix(list(GG)+list(JJ)).jacobian(params);assert cols.rank()==expected and A*cols==s.zeros(A.rows,expected)
 records.append({'pencil':'balanced' if expected==4 else'unbalanced','pointwise_stabilizer_dimension':expected,'all_linear_equations_rank':A.rank(),'complete_form':str(GG)})
# Elementary common-kernel-one reduction: controllable pair -> L2 with no exceptional alpha/beta values.
alpha,beta=s.symbols('alpha beta');A=s.Matrix([[0,alpha],[1,beta]]);bb=s.Matrix([1,0]);feedback=s.Matrix([[-beta,-alpha-beta*beta]]);AA=A+bb*feedback;P=s.Matrix.hstack(AA*bb,bb)
assert AA*AA==s.zeros(2) and P.det()==-1 and (P.inv()*AA*P)==s.Matrix([[0,1],[0,0]]) and P.inv()*bb==s.Matrix([0,1])
# Compatible embeddings transform exactly as binary quadratics / cubics.
p0,q0,s0,p1,q1,s1=s.symbols('p0 q0 s0 p1 q1 s1');vb=s.Matrix([p0,q0,p1,q1]);vc=s.Matrix([q0,s0,q1,s1]);newb=G0*(x*vb+y*vc);newc=G0*(z*vb+w*vc)
for j in [0,2]:assert s.expand(newb[j+1]-newc[j])==0
p,q,r,t,ks,ku=s.symbols('p q r t ks ku');vb=s.Matrix([p,q,r,ks]);vc=s.Matrix([q,r,t,ku]);newb=G1*(x*vb+y*vc);newc=G1*(z*vb+w*vc);assert all(s.expand(newb[j+1]-newc[j])==0 for j in range(2));assert s.expand(newb[0]-(p*x**3+3*q*x*x*y+3*r*x*y*y+t*y**3))==0
shear=s.eye(4);e0,e1,e2,k=s.symbols('e0 e1 e2 k');shear[3,0]=e0;shear[3,1]=e1;shear[3,2]=e2;shear[3,3]=k
assert Mb1*shear==Mb1 and Mc1*shear==Mc1
# The six complete representatives, reconstructing U0 as kernel of actual multiplication.
cases=[('balanced_rank1',Mb0,Mc0,a,b),('balanced_rank2_nondeg',Mb0,Mc0,a,d),('balanced_rank2_square',Mb0,Mc0,b,a+d),('unbalanced_distinct',Mb1,Mc1,a,c),('unbalanced_double',Mb1,Mc1,b,a),('unbalanced_triple',Mb1,Mc1,a,d)];out=[]
def coeff(v):return s.Matrix([s.Poly(v,*Y).coeff_monomial(e) for e in Y])
def qcol(v):return s.Matrix([s.Poly(v,*Y).coeff_monomial(m) for m in mons])
l0,l1=s.symbols('l0 l1')
for name,Mb,Mc,vb,vc in cases:
 assert s.Matrix.hstack(coeff(vb),coeff(vc)).rank()==2 and Mb*coeff(vc)==Mc*coeff(vb)
 X=s.Matrix.hstack(*[qcol(vb*e) for e in Y],*[qcol(vc*e) for e in Y]);M=Mb.row_join(Mc);assert X.rank()==7 and M.rank()==2
 for col in X.nullspace():assert M*col==s.zeros(2,1)
 U=s.Matrix.hstack(*[X*col for col in M.nullspace()]);basis=U.columnspace();assert len(basis)==5;quadrics=[s.expand(sum(co*m for co,m in zip(col,mons))) for col in basis]
 pencil=l0*Mb+l1*Mc;minors=[s.expand(pencil[:,list(ix)].det()) for ix in itertools.combinations(range(4),2)];assert s.gcd_list(minors)==1
 out.append({'name':name,'S':[str(vb),str(vc)],'Mb':Mb.tolist(),'Mc':Mc.tolist(),'U0':list(map(str,quadrics)),'common_kernel_dimension':len(Mb.col_join(Mc).nullspace()),'all_projective_pencil_rank':2})
report={'status':'PASS','scope':'All marked pairs(S,U0) withdimS=2,U0subsetS*V,dimU0=5, and multiplication mu_l:V->S*V/U0 rank2 for EVERY nonzero l inS; dimV=4, characteristic0 algebraicallyclosed.',
 'conclusion':'ExactlysixGL4orbits:three balanced andthree unbalanced marked embeddings. These are a complete uniform-pencil cover, not merely samples. Rank-dropping pencils and extra-quadric AS classification are separate obligations.',
 'elementary_pencil_cover':'Commonkernel dimension0 gives balanced by invertible stackedmap V->Q+Q. Dimension1 gives controllable(A,b), explicitfeedback above putsit inL2+zero. Dimension>=2 impossible because a2x2homogeneousdet has a projective root.',
 'full_stabilizers':records,'balanced_embedding_cover':'W-valuedbinaryquadraticrank1(nonzero scalar quadratic necessarily nondegenerate by S-independence),orrank2 withkernelbinaryquadraticrank2/rank1. Full GLW and GL2congruence,threeorbits.',
 'unbalanced_embedding_cover':'Binarycubic nonzero;three distinct/double/tripleroot patterns. Arbitrarykernel-shears removeKcoordinateswhentwochainvectorsindependent. Purecube haschainrank1 andnonzeroKsecondcoordinate,uniquelynormalized. ZerocubiccontradictsS-independence.',
 'six_representatives':out,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Uniform-rank hypothesis is not yet proved for all AS4 targets.','All extra quadrics over five other configurations remain unclassified; balancedrank2nondeg fixedQonly is completed.','General onepoint/fatdouble/empty/globalclassification/independent auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,default=int)+'\n');print('PASS FULL_UNIFORM_PENCIL_SIX_MARKED_CONFIGURATION_ATLAS',flush=True)
