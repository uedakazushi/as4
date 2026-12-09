exec(open('work/5258_formIII_generic_necessary_plane_span.py').read().split('parameter=s.Rational')[0])
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from itertools import combinations
ell2=ell*ell;a,b,c,dd=Y
F=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+ell*a*c]],*[s.I*q for q in WEDGES]);rows=list(F.subs(ell,2).T.rref()[1]);G=s.diag(1,1/ell,ell2,ell)*s.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]);M=(F.extract(rows,range(12)).inv()*(s.kronecker_product(G,G)*F).extract(rows,range(12))).applyfunc(s.cancel)/ell
assert M*M==s.eye(12)
# Exact eigenspaces chosen separately in the S/wedge blocks, with only ell monomial pivots.
cols=[];sign=[]
for block in [range(6),range(6,12)]:
 for sg in [1,-1]:
  B=M.extract(block,block)-sg*s.eye(6);bases=B.nullspace()
  for vv in bases:
   v=s.zeros(12,1)
   for k,j in enumerate(block):v[j]=vv[k]
   cols.append(v);sign.append(sg)
T=s.Matrix.hstack(*cols);assert T.det()!=0;print('FRAME_EIGENSIGNS',sign,'det',s.factor(T.det()),'seconds',time.monotonic()-st,flush=True)
assert M*T==T*s.diag(*sign)
# C in the new frame is T^-1 C T^-T. Compact involution A has eigenvalues +/-1.
Ti=T.inv();NC=s.zeros(66,12)
for k in range(12):
 C=s.zeros(12)
 for co,(i,j)in zip(N[:,k],PAIRS):C[i,j]=co;C[j,i]=-co
 CC=(Ti*C*Ti.T).applyfunc(s.cancel)
 for z,(i,j)in enumerate(PAIRS):NC[z,k]=CC[i,j]
A=s.zeros(12)
for k in range(12):
 temp=s.Matrix([sign[i]*sign[j]*N[z,k]for z,(i,j)in enumerate(PAIRS)])
 # Not valid in original frame, instead recover from original congruence.
 C=s.zeros(12)
 for co,(i,j)in zip(N[:,k],PAIRS):C[i,j]=co;C[j,i]=-co
 CC=(M*C*M.T).applyfunc(s.cancel);vv=s.Matrix([CC[i,j]for i,j in PAIRS]);A[:,k]=vv[rec['compact_free_rows'],:];assert (N*A[:,k]-vv).applyfunc(s.cancel)==s.zeros(66,1)
assert (A*A-s.eye(12)).applyfunc(s.cancel)==s.zeros(12)
U=s.Matrix.hstack(*((A-sg*s.eye(12)).nullspace()[j]for sg in [1,-1]for j in range(len((A-sg*s.eye(12)).nullspace()))));usigns=[sg for sg in [1,-1]for v in (A-sg*s.eye(12)).nullspace()]
assert (A*U-U*s.diag(*usigns)).applyfunc(s.cancel)==s.zeros(12);print('COMPACT_EIGENSIGNS',usigns,'det',s.factor(U.det()),'seconds',time.monotonic()-st,flush=True)
for v in list(T)+list(U):
 den=s.fraction(s.cancel(v))[1];assert len(s.Poly(den,ell).terms())==1
NN=(NC*U).applyfunc(s.cancel)
for z,(i,j)in enumerate(PAIRS):
 for k,sg in enumerate(usigns):assert not NN[z,k]or sg==sign[i]*sign[j]
Path('work/5271_formIII_parity_frames.json').write_text(json.dumps({'frame_basis':[[str(v)for v in row]for row in T.tolist()],'compact_basis':[[str(v)for v in row]for row in U.tolist()],'frame_signs':sign,'compact_signs':usigns,'new_kernel':[[str(v)for v in row]for row in NN.tolist()],'frame_det':str(s.factor(T.det())),'compact_det':str(s.factor(U.det())),'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_EXACT_FORMIII_REFLECTION_PARITY_FRAME_AND_COMPACT',time.monotonic()-st,flush=True)
