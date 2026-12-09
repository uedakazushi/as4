import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic,WORDS
a,b,c,d=Y;av=s.symbols('A0:6');mu=s.Symbol('mu');lv=s.symbols('l0:12');eta=s.symbols('e0:15');var=list(av)+[mu]+list(lv)+list(eta);ij=list(combinations(range(1,5),2));rows=[j for j,word in enumerate(WORDS)if sum(ch!=0 for ch in word)<=2]
models={'g3':[a*a,a*b,a*c,a*d,b*b],'g2in':[a*a,a*b,a*c,b*b,c*c],'g2out':[a*a,a*b,a*d,b*b,c*c],'g1in':[a*a,a*b,b*b,b*c,c*c],'g1out':[a*a,a*d,b*b,b*c,c*c],'g0':[a*a,b*b,b*c,c*c,d*d]}
def wedge(v,w):return s.kronecker_product(v,w)-s.kronecker_product(w,v)
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_syzygy_support_point';proof={r['name']:r for r in json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text())['families']};assert set(proof)==set(models);records=[]
for name,U in models.items():
 Q=[s.Matrix(4,4,list(tensor_quad(q)))for q in U];A=s.zeros(5)
 for val,(j,k)in zip(av,ij):A[j,k]=val;A[k,j]=-val
 O=[]
 for j in range(5):
  B=s.I*sum((A[j,k]*Q[k]for k in range(5)),s.zeros(4));T=s.zeros(4)
  for cc in range(1,4):T[0,cc]=B[0,cc];T[cc,0]=-B[0,cc]
  for n,(rr,cc)in enumerate(combinations(range(1,4),2)):
   val=mu if j==0 and n==0 else 0 if j==0 else lv[3*(j-1)+n];T[rr,cc]=val;T[cc,rr]=-val
  O.append(T)
 qt=list(map(tensor_quad,U));w0=s.zeros(256,1)
 for j,k in ij:w0+=A[j,k]*wedge(qt[j],qt[k])
 for j in range(5):w0+=wedge(qt[j],s.Matrix(list(O[j])))
 for val,(j,k)in zip(eta,combinations(range(6),2)):w0+=val*wedge(K[j],K[k])
 M=cyclic(w0,s.I)[rows,:].jacobian(var).applyfunc(s.expand);rec=proof[name];N=s.Matrix(rec['N']);assert N.cols==34 and N[:,rec['free']]==s.eye(N.rows);rr,cc=rec['constraint_rows'],rec['constraint_cols'];assert len(rr)==len(cc)==34-N.rows;md=s.expand(M[rr,cc].det());assert md!=0 and s.expand(md-s.sympify(rec['constraint_det']))==0;assert(M*N.T).applyfunc(s.expand)==s.zeros(M.rows,N.rows);print('MODEL',name,M.shape,N.rows,flush=True)
 C=s.zeros(11)
 for j,k in combinations(range(5),2):C[j,k]=A[j,k];C[k,j]=-C[j,k]
 for j in range(5):
  for ix,(rr,cc)in enumerate(combinations(range(4),2)):C[j,5+ix]=O[j][rr,cc];C[5+ix,j]=-O[j][rr,cc]
 for val,(j,k)in zip(eta,combinations(range(6),2)):C[5+j,5+k]=val;C[5+k,5+j]=-val
 co=s.symbols('z0:'+str(N.rows));C=C.subs(dict(zip(var,N.T*s.Matrix(co))),simultaneous=True).applyfunc(s.expand);AA=C[1:5,1:5];pf=s.expand(AA[0,1]*AA[2,3]-AA[0,2]*AA[1,3]+AA[0,3]*AA[1,2]);adj=s.Matrix([[0,-AA[2,3],AA[1,3],-AA[1,2]],[AA[2,3],0,-AA[0,3],AA[0,2]],[-AA[1,3],AA[0,3],0,-AA[0,1]],[AA[1,2],-AA[0,2],AA[0,1],0]]);BB=C[1:5,5:11];E=(pf*C[5:11,5:11]+BB.T*adj*BB).applyfunc(s.expand);H=s.expand(pf*C[0,8]);test=s.expand(2*s.I*E[0,1]-H);assert test==0;print('SCHUR_IDENTITY_PASS',name,flush=True);records.append({'name':name,'U':list(map(str,U)),'N':[[str(v)for v in row]for row in N.tolist()],'H':str(H),'E':str(E[0,1]),'identity':test==0})

# All omitted terms have W-degree at least3, so the six cores apply to all higher corrections.
wcross=[a*b,a*c,a*d];wbin=[b*b,b*c,b*d,c*c,c*d,d*d];minone=wcross+wbin
for q in minone:assert cyclic(wedge(tensor_quad(q),K[3]),s.I)[rows,:]==s.zeros(67,1)
for delta in wbin:
 for q in minone:assert cyclic(wedge(tensor_quad(delta),tensor_quad(q)),s.I)[rows,:]==s.zeros(67,1)
 for kk in K:assert cyclic(wedge(tensor_quad(delta),kk),s.I)[rows,:]==s.zeros(67,1)
assert [r['identity']for r in records]==[True]*6
for dep in ['scalar_quarter_symmetric_rank_exact','scalar_quarter_syzygy_curve_reduction']:assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,three-dimensional syzygy support W; no assumption of one-point support needed.','filtered_core_count':6,'filtered_kernel_dimensions':[28,30,29,30,30,30],'constraint_shape':[67,34],'conclusion':'The point annihilated by W is a base point. At this point the gradient image of im(SS) has rank at most2.','limitations':['The gradient isotropy dimension bound is a written structural proof; finite cores prove the off-base Schur obstruction.','Residual support dimensions3,4 and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: three-dimensional syzygy support point lies in the base')
