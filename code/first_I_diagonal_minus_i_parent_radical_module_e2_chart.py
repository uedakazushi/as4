"""Positive small module for CSS*S modulo original -i parent equations.

Necessary parent support only, not AS sufficiency. QQ(i)(n,s),declared scalar Cramer1600degree/250000bits;source100/
40000bits/100000terms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField as Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_parent_incidence_Cframe_source.json'));cr=json.load(open(ROOT/'work/first_I_diagonal_full_original_C_coefficient_frame.json'));K=Field(*sp.symbols('n s'));z,o=K.zero,K.one
 def dec(q):
  f=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,f(q['real']),f(q['imag']),f(q['den'])))
 def par(q):
  def pol(pp,degree):
   out={}
   for m,c in pp:
    assert sum(m[2:4])<=1
    if tuple(m[2:4])==degree:out[tuple(m[:2])]=out.get(tuple(m[:2]),fmpq(0))+fmpq(c)*(-1)**int(m[4])
   return K.context.from_dict({m:c for m,c in out.items()if c})
  assert not q['imag'];den=pol(q['den'],(0,0));return[K(GaussianMultivariateFraction(K.native,pol(q['real'],a),K.native.polynomial_zero,den))for a in[(0,1),(1,0),(0,0)]]
 M=[[[c for c in par(q)]for q in row]for row in r['original_parent_phase_matrix']];S=[par(q)for q in r['g_div_i'][:6]];Cb=[[[dec(q)for q in row]for row in C]for C in cr['new_C_basis']];N=[[[sum((Cb[j][a][h]*S[h][e]for h in range(6)),z)for e in range(3)]for j in range(12)]for a in range(6)];p=1009
 def sample(c):
  assert not c.imag
  ev=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(3,int(m[1]),p)for m,v in a.to_dict().items())%p
  return ev(c.real)*pow(ev(c.den),-1,p)%p
 def choose(rows):
  R,rk=nmod_mat([[sample(c)for c in row]for row in rows],p).rref();piv=[next(j for j in range(len(rows[0]))if R[i,j])for i in range(rk)];TR,tr=nmod_mat([[sample(rows[i][j])for i in range(len(rows))]for j in piv],p).rref();assert rk==tr;sel=[next(j for j in range(len(rows))if TR[i,j])for i in range(tr)];return sel,piv
 flatM=[[M[a][j][e]for j in range(12)for e in range(3)]for a in range(12)];flatN=[[N[a][j][e]for j in range(12)for e in range(3)]for a in range(6)];sel0,piv0=choose(flatM+flatN);ng=[j-12 for j in sel0 if j>=12];assert len(ng)==3;mons=[(a,b)for a in range(4)for b in range(4-a)];shifts=[(a,b)for a in range(3)for b in range(3-a)];coeffmons=[(0,0),(1,0),(0,1)];cols=[(j,m)for j in range(12)for m in mons]
 def row(co,shift):return[sum((co[j][e]for e,nn in enumerate(coeffmons)if tuple(nn[k]+shift[k]for k in range(2))==m),z)for j,m in cols]
 rows=[row(M[a],sh)for a in range(12)for sh in shifts]+[row(N[a],(0,0))for a in ng];sel,piv=choose(rows);assert len(sel)==54;A=[[rows[i][j]for i in sel]for j in piv];targets=[row(N[a],(0,0))for a in range(6)]+[row(N[a],sh)for sh in[(1,0),(0,1)]for a in ng];T=[[q[j]for q in targets]for j in piv];A=[a+t for a,t in zip(A,T)]
 order=list(range(54))
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict())+len(c.den.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
 for k in range(54):
  _,i,col=min((score(A[i][j]),i,j)for i in range(k,54)for j in range(k,54)if A[i][j]);A[k],A[i]=A[i],A[k]
  if col!=k:
   for row in A:row[k],row[col]=row[col],row[k]
   order[k],order[col]=order[col],order[k]
  a=A[k][k];A[k]=[c/a for c in A[k]]
  for j in range(54):
   if j!=k and A[j][k]:
    a=A[j][k];A[j]=[v-a*w for v,w in zip(A[j],A[k])]
  if k%5==4:print('MINUS_I_RADICAL_MODULE_STEP',k,'seconds',time.monotonic()-st,'native',K.max_degrees,flush=True)
 transforms=[[z]*54 for i in range(len(targets))]
 for i in range(len(targets)):
  for j in range(54):transforms[i][order[j]]=A[j][54+i]
 assert all(sum((transforms[i][j]*rows[sel[j]][h]for j in range(54)),z)==targets[i][h]for i in range(len(targets))for h in range(len(cols)));get=lambda rr:[[transforms[i][sel.index(72+j)]for j in range(3)]for i in rr];B=get(range(6,9));C=get(range(9,12));assert all(sum((B[i][h]*C[h][j]-C[i][h]*B[h][j]for h in range(3)),z)==0 for i,j in itertools.product(range(3),repeat=2));I=[[K(int(i==j))for j in range(3)]for i in range(3)];C2=[[sum((C[i][h]*C[h][j]for h in range(3)),z)for j in range(3)]for i in range(3)];ls=[[I[i][j],C[i][j],C2[i][j]]for i,j in itertools.product(range(3),repeat=2)];sel2,pv2=choose(ls);assert len(sel2)==3;rhs=[B[i][j]for i,j in itertools.product(range(3),repeat=2)];AA=[ls[j]+[rhs[j]]for j in sel2]
 for k in range(3):
  j=next(j for j in range(k,3)if AA[j][k]);AA[k],AA[j]=AA[j],AA[k];a=AA[k][k];AA[k]=[c/a for c in AA[k]]
  for j in range(3):
   if j!=k:
    a=AA[j][k];AA[j]=[v-a*w for v,w in zip(AA[j],AA[k])]
 bc=[AA[j][3]for j in range(3)];assert all(sum((ls[i][j]*bc[j]for j in range(3)),z)==rhs[i]for i in range(9));tr=sum((C[j][j]for j in range(3)),z);s2=sum((C[i][i]*C[j][j]-C[i][j]*C[j][i]for i,j in itertools.combinations(range(3),2)),z);det=sum((K((-1)**sum(pp[i]>pp[j]for i in range(3)for j in range(i+1,3)))*C[0][pp[0]]*C[1][pp[1]]*C[2][pp[2]]for pp in itertools.permutations(range(3))),z);char=[-det,s2,-tr,o];C3=[[sum((C2[i][h]*C[h][j]for h in range(3)),z)for j in range(3)]for i in range(3)];assert all(char[0]*I[i][j]+char[1]*C[i][j]+char[2]*C2[i][j]+C3[i][j]==0 for i,j in itertools.product(range(3),repeat=2))
 out={'parent_projective_chart':['c','b','1','0'],'small_pivot_variable_order':order,'status':'EXACT_MINUS_I_PARENT_RADICAL_MODULE_REDUCES_PUNIT_PARENT_TO_LENGTH3_SUPPORT_ON_POLE_OPEN','parameters':['n','s'],'selected_three_N_components':ng,'source_row_labels':'12 parent rows times all6monomials degree<=2 inb,c;then3selectedN','selected_source_rows':sel,'selected_coefficient_columns':piv,'target_labels':'N0..5;thenb*Nselected;thenc*Nselected','positive_target_transforms':[[encode(c)for c in row]for row in transforms],'all1440_original_coefficient_target_identities_exact_zero':True,'multiplication_b':[[encode(c)for c in row]for row in B],'multiplication_c':[[encode(c)for c in row]for row in C],'b_polynomial_in_c':[encode(c)for c in bc],'c_characteristic_polynomial_low_to_high':[encode(c)for c in char],'both_multiplication_commute_and_CH_exact':True,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_parent_radical_module_e2_chart.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
