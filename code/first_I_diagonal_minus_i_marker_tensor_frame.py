"""Actual both-nil/parent tensor frame in global Laurent marker coordinates.

Real/imag COEFFICIENT projections are linear functions of symbolic source
phases, not conjugation of closed parameter points. Native100degree/
40000bits/100000terms/1mproducts;120s/600s/2GiB. Closed rank coverage pending.
"""
import functools,itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(branch='quadratic'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_regular_source.json'));ker=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_six_phase_kernel.json'));K=Field(*sp.symbols(' '.join(src['parameters'])));z,o=K.zero,K.one
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 F=[[dec(q)for q in row]for row in src['actual_descended_frame']];Cb=[[[dec(q)for q in row]for row in C]for C in src['actual_C_coefficient_basis']];H=[[dec(q)for q in row]for row in src['actual_descended_dual_GL4']];B=[[dec(q)for q in row]for row in ker['actual_C_phase_from_six_phase']];FH=[[sum((H[a][u]*H[b][v]*F[4*u+v][j]for u,v in itertools.product(range(4),repeat=2)if H[a][u]and H[b][v]and F[4*u+v][j]),z)for j in range(12)]for a,b in itertools.product(range(4),repeat=2)];Cs=[[[sum((Cb[j][a][b]*B[j][h]for j in range(12)if Cb[j][a][b]and B[j][h]),z)for b in range(12)]for a in range(12)]for h in range(6)];words=[]
 for w in itertools.product(range(4),repeat=4):
  orbit=[w[k:]+w[:k]for k in range(4)]
  if len(set(orbit))==4 and w==min(orbit):words.append(w)
 coeff=[];labels=[]
 for a,b,c,d in words:
  row=[sum((FH[4*a+b][i]*C[i][j]*FH[4*c+d][j]for i,j in itertools.product(range(12),repeat=2)if FH[4*a+b][i]and C[i][j]and FH[4*c+d][j]),z)for C in Cs]
  for part in range(2):
   coeff.append([K(GaussianMultivariateFraction(K.native,q.real if part==0 else q.imag,K.native.polynomial_zero,q.den))for q in row]);labels.append([[a,b,c,d],'real-coefficient'if part==0 else'imag-coefficient'])
 A=[[coeff[h][j]for h in range(120)]+[K(int(i==j))for i in range(6)]for j in range(6)];piv=[]
 def score(q):return(len(q.real.to_dict())+len(q.imag.to_dict())+len(q.den.to_dict()),max(q.real.degrees()+q.imag.degrees()+q.den.degrees()))
 for k in range(6):
  _,i,col=min((score(A[i][j]),i,j)for i in range(k,6)for j in range(120)if j not in piv and A[i][j]);A[k],A[i]=A[i],A[k];piv.append(col);q=A[k][col];A[k]=[a/q for a in A[k]]
  for i in range(6):
   if i!=k and A[i][col]:
    q=A[i][col];A[i]=[a-q*b for a,b in zip(A[i],A[k])]
  print('MINUS_I_MARKER_TENSOR_FRAME',branch,k,'label',labels[col],'seconds',time.monotonic()-st,'native',K.max_degrees,flush=True)
 TT=[row[120:]for row in A];assert all(sum((TT[j][k]*coeff[h][k]for k in range(6)),z)==A[j][h]for j in range(6)for h in range(120));BN=[[sum((B[i][j]*TT[h][j]for j in range(6)),z)for h in range(6)]for i in range(12)];rawold=[[dec(q)for q in row]for row in src['original_global_phase_from_actual_C_phase']];raw=[[sum((rawold[i][j]*BN[j][h]for j in range(12)if rawold[i][j]and BN[j][h]),z)for h in range(6)]for i in range(12)];M=[[dec(q)for q in row]for row in src['parent_matrix']];assert all(not sum((M[i][j]*BN[j][h]for j in range(12)),z)for i in range(12)for h in range(6));Css=[[{}for a in range(6)]for b in range(6)];mons=[tuple(int(i==j)for i in range(6))for j in range(6)]
 for a,b in itertools.combinations(range(6),2):
  vv=[sum((Cb[j][a][b]*BN[j][h]for j in range(12)if Cb[j][a][b]and BN[j][h]),z)for h in range(6)];Css[a][b]={m:q for m,q in zip(mons,vv)if q};Css[b][a]={m:-q for m,q in Css[a][b].items()}
 def add(a,b,co=o):
  out=dict(a)
  for m,q in b.items():out[m]=out.get(m,z)+co*q
  return{m:q for m,q in out.items()if q}
 def mul(a,b):
  out={}
  for m,q in a.items():
   for nn,r in b.items():
    mm=tuple(a+b for a,b in zip(m,nn));out[mm]=out.get(mm,z)+q*r
  return{m:q for m,q in out.items()if q}
 @functools.cache
 def pf(ix):
  if not ix:return{(0,)*6:o}
  out={}
  for j in range(1,len(ix)):out=add(out,mul(Css[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),K((-1)**(j+1)))
  return out
 P=pf(tuple(range(6)));out={'status':'EXACT_BOTH_NIL_MARKER_SIX_PHASE_TENSOR_FRAME_NO_AS_ADMISSION_CLAIM','branch':branch,'parameters':src['parameters'],'n':src['n'],'h':src['h'],'u':src['u'],'t':src['t'],'actual_selected_tensor_coefficient_labels':[labels[j]for j in piv],'all720_real_imag_tensor_coefficient_identities_exact_zero':True,'actual_C_phase_from_six_tensor_coefficients':[[encode(q)for q in row]for row in BN],'original_global_phase_from_six_tensor_coefficients':[[encode(q)for q in row]for row in raw],'all72_original_parent_kernel_components_exact_zero':True,'actual_CSS_in_six_tensor_coefficients':[[[[list(m),encode(q)]for m,q in sorted(poly.items())]for poly in row]for row in Css],'actual_main_P':[[list(m),encode(q)]for m,q in sorted(P.items())],'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_tensor_frame.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,'Pterms',len(P),flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'quadratic')
