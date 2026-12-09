"""Exact J-character decomposition of the entire generic balanced formIII cyclic kernel."""
import sys,json,gzip,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as sy
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from scalar_quarter_native_pfaffians import native_pfaffians
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();z=sy.Symbol('z',real=True);x,y,u,w=sy.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(c for c in data['charts']if c['chart']=='v_one');N=sy.Matrix([[sy.sympify(c,locals={str(p):p for p in params}).subs({x:z,y:z,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);assert N[rec['compact_free_rows'],:]==sy.eye(12)
a,b,c,d=Y;U0=[a*b,a*d,b*d-a*a,c*d,d*d-a*c];Q=b*c+z*(a*a+a*c);Qsym=b*c+z*(a*a+a*c+d*d+b*d)/2;standard=sy.Matrix.hstack(*[tensor_quad(q)for q in U0+[Q]],*[sy.I*p for p in WEDGES]);symplus=[U0[0]+U0[3],U0[1],U0[2]-U0[4],Qsym];symminus=[U0[0]-U0[3],U0[2]+U0[4]]
def linear(expr):return sy.Matrix([sy.expand(expr).coeff(letter)for letter in Y])
def wedge(p,q):return sy.kronecker_product(linear(p),linear(q))-sy.kronecker_product(linear(q),linear(p))
p0,p1,m0,m1=a+d,b+c,a-d,b-c;wedges=[wedge(p0,p1),wedge(m0,m1),wedge(p0,m0),wedge(p0,m1),wedge(p1,m0),wedge(p1,m1)];eigenframe=sy.Matrix.hstack(*[tensor_quad(q)for q in symplus+symminus],*[sy.I*p for p in wedges]);frame_weights=[0,0,0,0,1,1,0,0,1,1,1,1];J=sy.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]);assert(sy.kronecker_product(J,J)*eigenframe-eigenframe*sy.diag(*[(-1)**j for j in frame_weights])).applyfunc(sy.expand)==sy.zeros(16,12)
Kg=sy.QQ_I.frac_field(z);Fs=DM.from_Matrix(standard).convert_to(Kg);Fe=DM.from_Matrix(eigenframe).convert_to(Kg);_,rows=Fs.transpose().rref();assert len(rows)==12;change=Fs.extract(rows,range(12)).inv()*Fe.extract(rows,range(12));assert(Fs*change-Fe).is_zero_matrix;field=sy.QQ.frac_field(z);change=DM.from_Matrix(change.to_Matrix()).convert_to(field);ci=change.inv();NN=DM.from_Matrix(N).convert_to(field);old=NN.to_list();cols=[]
for j in range(12):
 C=[[field.zero]*12 for _ in range(12)]
 for row,(i,k)in enumerate(PAIRS):C[i][k]=old[row][j];C[k][i]=-old[row][j]
 C=ci*DM(C,(12,12),field)*ci.transpose();cc=C.to_list();cols.append([cc[i][k]for i,k in PAIRS])
Ne=DM([list(row)for row in zip(*cols)],(66,12),field);signed=DM([[co*((-1)**(frame_weights[i]+frame_weights[k]))for co in row]for row,(i,k)in zip(Ne.to_list(),PAIRS)],(66,12),field);_,free=Ne.transpose().rref();assert len(free)==12;action=Ne.extract(free,range(12)).inv()*signed.extract(free,range(12));assert(Ne*action-signed).is_zero_matrix and(action*action-DM.eye(12,field)).is_zero_matrix
plus=(DM.eye(12,field)+action)*field(sy.Rational(1,2));minus=(DM.eye(12,field)-action)*field(sy.Rational(1,2));_,pc=plus.rref();_,mc=minus.rref();assert len(pc)+len(mc)==12;basis=plus.extract(range(12),pc).hstack(minus.extract(range(12),mc));assert basis.det();weights=[0]*len(pc)+[1]*len(mc);char=Ne*basis;raw=char.to_list()
for row,(i,k)in zip(raw,PAIRS):
 for j,co in enumerate(row):
  if co:assert weights[j]==(frame_weights[i]+frame_weights[k])%2
D=sy.Poly(1,z,domain=sy.QQ)
for row in raw:
 for co in row:D=sy.lcm(D,sy.Poly(co.denom.as_expr(),z,domain=sy.QQ))
poly=sy.Matrix([[sy.cancel(co.as_expr()*D.as_expr())for co in row]for row in raw]);assert all(sy.fraction(co)[1].is_number for co in poly);native=native_pfaffians(poly,(z,),());counts=[0,0];monomials=[0,0]
for ix,pp in native['sources']:
 if not pp:continue
 parity=sum(frame_weights[j]for j in ix)%2;counts[parity]+=1
 for mon in pp.to_dict():assert sum(weights[j]*int(mon[j])for j in range(12))%2==parity
 monomials[parity]+=len(pp.to_dict())
for mon in native['SS'].to_dict():assert sum(weights[j]*int(mon[j])for j in range(12))%2==0
report={'status':'PASS_EXACT_GENERIC_J_CHARACTER_KERNEL','scope':'Entire generic cyclic kernel reparameterized intoJcharacters and alloriginalPfaffianparities verified. No candidatecoverage/ASproof yet.','parameter':'z; lambda=z²','kernel_characters':weights,'kernel_plus_dimension':len(pc),'kernel_minus_dimension':len(mc),'frame_characters':frame_weights,'frame_change_determinant':str(sy.factor(change.det().as_expr())),'top_character_basis_determinant':str(sy.factor(basis.det().as_expr())),'cleared_denominator':str(sy.factor(D.as_expr())),'polynomial_kernel':[[str(co)for co in row]for row in poly.tolist()],'eigenframe':[[str(co)for co in row]for row in eigenframe.tolist()],'SS_Pfaffian_even':True,'nonzero_Pfaffians_by_character':counts,'Pfaffian_parameter_monomials_by_character':monomials,'seconds':time.monotonic()-start};Path('work/2549_form_III_J_character_kernel.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('PASS_GENERIC_III_J_CHARACTER_KERNEL','PLUS',len(pc),'MINUS',len(mc),'DEN',report['cleared_denominator'],'BASISDET',report['top_character_basis_determinant'],'PFCOUNTS',counts,'SECONDS',time.monotonic()-start,flush=True)
