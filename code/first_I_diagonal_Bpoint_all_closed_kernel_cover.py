"""Positive polynomial row identity I-BR=L(k)M_B(k).

Proves that the regular Bpoint six source is the entire closed kernel
when actual final poles are structural units. Native100/40000bit/
100k terms/1mproducts;120s/600s/2GiB.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.loads((ROOT/'work/first_I_diagonal_Bpoint_general_ratio_kernel.json').read_text());K=Field(*sp.symbols('n u'));z=K.zero;free=s['actual_kernel']['free_columns'];assert len(free)==6
 def co(c,h):
  assert all(m[2]==0 for m,v in c['den']);pp=lambda a:K.context.from_dict({tuple(m[:2]):fmpq(v)for m,v in a if m[2]==h});d=K.context.from_dict({tuple(m[:2]):fmpq(v)for m,v in c['den']});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),d))
 B=s['actual_kernel']['basis'];M=s['actual_parent_matrix'];labels=[(i,h)for i in range(12)for h in range(3)];cols=[(h,j)for h in range(4)for j in range(12)];N=[[co(M[i][j],h-sh)if h>=sh else z for h,j in cols]for i,sh in labels];targets=[[K(int(h==0 and i==j))-(co(B[i][free.index(j)],h)if j in free else z)for h,j in cols]for i in range(12)];p=1009
 def ev(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,m[0],p)*pow(3,m[1],p)for m,v in a.to_dict().items())%p
  d=pp(c.den);assert d;return(pp(c.real)+469*pp(c.imag))*pow(d,-1,p)%p
 R,r=nmod_mat([[ev(c)for c in row]for row in zip(*N)],p).rref();rows=[next(j for j in range(36)if R[i,j])for i in range(r)];RR,rr=nmod_mat([[ev(N[i][j])for j in range(48)]for i in rows],p).rref();assert r==rr;cc=[next(j for j in range(48)if RR[i,j])for i in range(r)];assert nmod_mat([[ev(c)for c in row]for row in N+targets],p).rank()==r;A=[[N[i][j]for i in rows]+[tar[j]for tar in targets]for j in cc]
 for j in range(r):
  i=next(i for i in range(j,r)if A[i][j]);A[j],A[i]=A[i],A[j];a=A[j][j];A[j]=[c/a for c in A[j]]
  for i in range(r):
   if i!=j and A[i][j]:a=A[i][j];A[i]=[c-a*d for c,d in zip(A[i],A[j])]
 W=[[z]*36 for _ in targets]
 for j,i in enumerate(rows):
  for h in range(12):W[h][i]=A[j][r+h]
 assert all(sum((W[h][i]*N[i][j]for i in range(36)if W[h][i]and N[i][j]),z)==targets[h][j]for h in range(12)for j in range(48));D=K.context.constant(1)
 for row in W:
  for c in row:D=D*(c.den//D.gcd(c.den))
 poles=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];out={'status':'EXACT_ALL_RATIO_ORIGINAL_BPOINT_I_MINUS_BR_POSITIVE_ROW_IDENTITY','parameters':['n','u'],'source_row_ratio_shift_labels':labels,'actual_positive_row_weights':[[encode(c)for c in row]for row in W],'all576_original_parent_and_ratio_coefficient_identities_exact':True,'actual_final_weight_denominator_factors':poles,'selected_original_parent_shifted_rows':rows,'selected_ratio_phase_columns':cc,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_Bpoint_all_closed_kernel_cover.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'rank',r,'poles',poles,'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
