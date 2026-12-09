"""Positive N=CSS*S exclusion on the two parameter/parent pole pieces.

Univariate coefficient module, no denominator in free parent b. Actual
closed scope requires endpoint pole audit. Native100/scalar1600 and
integer24000 caps unchanged;120s/600s/2GiB;matrix2mcells.
"""
import json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(branch='Apole'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));assert branch in['Apole','Cpole'];r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_boundary_{branch}_source.json'));K=ScalarField(sp.Symbol('s'));z,o=K.zero,K.one
 def dec(q):
  assert not q['imag'];assert all(m[1]==0 for m,v in q['den']);d=K.context.from_dict({(int(m[0]),):fmpq(v)for m,v in q['den']});ans=[]
  for j in range(2):
   assert all(m[1]<=1 for m,v in q['real']);a=K.context.from_dict({(int(m[0]),):fmpq(v)for m,v in q['real']if m[1]==j});ans.append(K(GaussianMultivariateFraction(K.native,a,K.native.polynomial_zero,d)))
  return ans
 M=[[dec(q)for q in row]for row in r['parent_matrix']];N=[[dec(q)for q in row]for row in r['CSS_times_symmetric_derivative_rows']];p=1009
 def sample(c):
  assert not c.imag
  ev=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(3,int(m[0]),p)for m,v in a.to_dict().items())%p
  return ev(c.real)*pow(ev(c.den),-1,p)%p
 for degree in range(4):
  cols=[(j,e)for j in range(12)for e in range(degree+2)];labels=[(a,h)for a in range(12)for h in range(degree+1)];rows=[[M[a][j][e-h]if e-h in[0,1]else z for j,e in cols]for a,h in labels];targets=[[N[a][j][e]if e<=1 else z for j,e in cols]for a in range(6)];assert len(rows)*len(cols)<=2000000;A=[[sample(c)for c in row]for row in rows];rk=nmod_mat(A,p).rank();aug=nmod_mat(A+[[sample(c)for c in row]for row in targets],p).rank()
  if rk==aug:break
 else:raise AssertionError('finiteguide no lowdegree module membership;not a proof')
 RR,rank=nmod_mat(A,p).rref();piv=[next(j for j in range(len(cols))if RR[i,j])for i in range(rank)];TR,tr=nmod_mat([[A[i][j]for i in range(len(rows))]for j in piv],p).rref();assert tr==rank;sel=[next(j for j in range(len(rows))if TR[i,j])for i in range(rank)];AA=[[rows[j][h]for j in sel]+[targets[j][h]for j in range(6)]for h in piv];order=list(range(rank))
 def score(c):return(len(c.real.to_dict())+len(c.den.to_dict()),max(c.real.degrees()+c.den.degrees()))
 for k in range(rank):
  _,i,col=min((score(AA[i][j]),i,j)for i in range(k,rank)for j in range(k,rank)if AA[i][j]);AA[k],AA[i]=AA[i],AA[k]
  if col!=k:
   for row in AA:row[k],row[col]=row[col],row[k]
   order[k],order[col]=order[col],order[k]
  a=AA[k][k];AA[k]=[c/a for c in AA[k]]
  for i in range(rank):
   if i!=k and AA[i][k]:
    a=AA[i][k];AA[i]=[v-a*w for v,w in zip(AA[i],AA[k])]
 T=[[z]*rank for i in range(6)]
 for i in range(6):
  for j in range(rank):T[i][order[j]]=AA[j][rank+i]
 assert all(sum((T[i][j]*rows[sel[j]][h]for j in range(rank)),z)==targets[i][h]for i in range(6)for h in range(len(cols)));D=fmpq_poly([1])
 for row in T:
  for c in row:
   dd={int(m[0]):v for m,v in c.den.to_dict().items()};q=fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)]);D=D*(q//D.gcd(q))
 fac=[(list(map(str,q.coeffs())),int(e))for q,e in D.factor()[1]];out={'status':'EXACT_ORIGINAL_MINUS_I_PARAMETER_PARENT_POLE_BOUNDARY_POSITIVE_CSS_S_ZERO_IDENTITY','branch':branch,'source_degree_in_parent_b':degree,'selected_original_parent_source_labels':[list(labels[j])for j in sel],'positive_N_from_original_parent_transform':[[encode(c)for c in row]for row in T],'all_original_N_coefficient_identities_exact_zero':True,'original_coefficient_count':6*len(cols),'actual_final_univariate_denominator_factors':fac,'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_boundary_{branch}_positive_N.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'degreeb',degree,'scalar',K.max_degrees,'products',K.multiplications,'actualpoles',fac,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'Apole')
