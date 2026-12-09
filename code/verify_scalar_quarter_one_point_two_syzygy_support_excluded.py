"""Exact filtered cyclic cores and Schur obstruction for m=2 one-point support."""
import json
from pathlib import Path
from itertools import combinations
import sympy as s
from verify_scalar_large_commutators import K,cyclic,WORDS
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_two_syzygy_support_excluded';a,b,c,d=Y
models={'full':[a*a,a*c,a*d,b*c,b*d],'rank2':[a*a,a*c,a*d+b*c,b*d,c*c],'omitac':[a*a,a*d,b*c,b*d,c*c],'omitbc':[a*a,a*c,a*d,b*d,c*c]}
rows=[j for j,word in enumerate(WORDS)if sum(ch>=2 for ch in word)<=2];assert len(rows)==176
ij=list(combinations(range(1,5),2));av=s.symbols('A0:6');lam=s.symbols('l0:5');eta=s.symbols('e0:15');var=list(av)+list(lam)+list(eta)
def wedge(v,w):return s.kronecker_product(v,w)-s.kronecker_product(w,v)
# Every omitted binary or higher-filtered correction contributes only W-degree>=3.
wcross=[a*c,a*d,b*c,b*d];wbin=[c*c,c*d,d*d];allmin1=wcross+wbin
for q in allmin1:assert cyclic(wedge(tensor_quad(q),K[5]),s.I)[rows,:]==s.zeros(176,1)
for delta in wbin:
 for q in allmin1:assert cyclic(wedge(tensor_quad(delta),tensor_quad(q)),s.I)[rows,:]==s.zeros(176,1)
 for kk in K[1:]:assert cyclic(wedge(tensor_quad(delta),kk),s.I)[rows,:]==s.zeros(176,1)
proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert len(proof['families'])==4;seen=[]
for rec in proof['families']:
 name=rec['name'];assert name not in seen;seen.append(name);U=models[name];Q=[s.Matrix(4,4,list(tensor_quad(q)))for q in U];A=s.zeros(5)
 for val,(j,k)in zip(av,ij):A[j,k]=val;A[k,j]=-val
 O=[]
 for j in range(5):
  B=s.I*sum((A[j,k]*Q[k]for k in range(5)),s.zeros(4));T=s.zeros(4)
  for rr in range(2):
   for cc in range(2,4):T[rr,cc]=B[rr,cc];T[cc,rr]=-B[rr,cc]
  T[2,3]=lam[j];T[3,2]=-lam[j];O.append(T);assert(T-B)[:2,:]==s.zeros(2,4)
 w0=s.zeros(256,1);qt=list(map(tensor_quad,U))
 for j,k in ij:w0+=A[j,k]*wedge(qt[j],qt[k])
 for j in range(5):w0+=wedge(qt[j],s.Matrix(list(O[j])))
 for val,(j,k)in zip(eta,combinations(range(6),2)):w0+=val*wedge(K[j],K[k])
 M=cyclic(w0,s.I)[rows,:].jacobian(var).applyfunc(s.expand);N=s.Matrix(rec['N']);n=N.rows;assert n=={'full':12,'rank2':12,'omitac':12,'omitbc':13}[name]and N.cols==26
 assert(M*N.T).applyfunc(s.expand)==s.zeros(176,n);kd=s.expand(N[:,rec['kernel_cols']].det());assert kd!=0 and s.expand(kd-s.sympify(rec['kernel_det']))==0
 mr,mc=rec['constraint_rows'],rec['constraint_cols'];assert len(mr)==len(mc)==26-n;md=s.expand(M[mr,mc].det());assert md!=0 and s.expand(md-s.sympify(rec['constraint_det']))==0
 C=s.zeros(11)
 for j,k in combinations(range(5),2):C[j,k]=A[j,k];C[k,j]=-C[j,k]
 for j in range(5):
  for ix,(rr,cc)in enumerate(combinations(range(4),2)):C[j,5+ix]=O[j][rr,cc];C[5+ix,j]=-O[j][rr,cc]
 for val,(j,k)in zip(eta,combinations(range(6),2)):C[5+j,5+k]=val;C[5+k,5+j]=-val
 co=s.symbols('z0:'+str(n));sub=dict(zip(var,N.T*s.Matrix(co)));C=C.subs(sub,simultaneous=True).applyfunc(s.expand);AA=C[1:5,1:5];pf=s.expand(AA[0,1]*AA[2,3]-AA[0,2]*AA[1,3]+AA[0,3]*AA[1,2]);adj=s.Matrix([[0,-AA[2,3],AA[1,3],-AA[1,2]],[AA[2,3],0,-AA[0,3],AA[0,2]],[-AA[1,3],AA[0,3],0,-AA[0,1]],[AA[1,2],-AA[0,2],AA[0,1],0]])
 assert(AA*adj-pf*s.eye(4)).applyfunc(s.expand)==s.zeros(4);BB=C[1:5,5:11];E=(pf*C[5:11,5:11]+BB.T*adj*BB).applyfunc(s.expand);mu=C[0,10]
 assert C[0,:10]==s.zeros(1,10) and s.expand(2*s.I*E[1,2]-mu*pf)==0
 print('COMPLETE_FILTERED_KERNEL_AND_SCHUR_OBSTRUCTION',name,n,flush=True)
assert set(seen)==set(models)
# The three hyperplane normals have ranks2,1,1 and exhaust the parabolic rank types in the proof.
normals={'rank2':s.Matrix([[0,1],[-1,0]]),'omitac':s.Matrix([[1,0],[0,0]]),'omitbc':s.Matrix([[0,0],[1,0]])}
for name,normal in normals.items():
 assert normal.rank()==(2 if name=='rank2'else 1)
 for q in models[name][1:4]:
  qq=s.Poly(q,a,b,c,d);coords=s.Matrix([[qq.coeff_monomial(a*c),qq.coeff_monomial(a*d)],[qq.coeff_monomial(b*c),qq.coeff_monomial(b*d)]]);assert sum(normal[j,k]*coords[j,k]for j in range(2)for k in range(2))==0
for dep in ['scalar_quarter_syzygy_curve_reduction','scalar_quarter_one_point_local_length_reduction','scalar_quarter_one_point_plane_net_stratum_complete']:assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point base,syzygy support m=2.','filtered_core_count':4,'filtered_kernel_dimensions':[12,12,12,13],'constraint_shape':[176,26],'universal_identity':'2i E_ac,ad = Pf(A4)*mu, while rank6 forces E_ac,ad=0 and target requires Pf(A4)*mu nonzero.','conclusion':'The entire m=2 branch is excluded; any residual one-point target has syzygy support dimension at least3.','limitations':['Syzygy support dimensions3,4 for length1/2 remain; independent audit,novelty and global classification incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all two-dimensional syzygy support cases excluded')
