"""Exact beta*P*ell/m recognition identities at q0 and r=1 or rs=1.

Actual beta is the oldw4 row of the constant48 inverse, NOTthelast
adaptedcoordinate. Keep bothnumberfieldcomponents/all126phasecoeffs.
Eachmatrix<=2mcells/40000bit/1mproducts/120s stages/600s/2GiB.
"""
import argparse,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,nmod_mat
from first_I_diagonal_q0_closed_real_Q_recognition_matrix import build
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive

def run(epsilon=1,point='r1'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));d=build(epsilon,'forward');c1=6;R=(fmpq(1),fmpq(0))if point=='r1'else(fmpq(-6),fmpq(-1));zero=(fmpq(0),fmpq(0));one=(fmpq(1),fmpq(0));products=0;maxbits=0
 def bound(A):
  nonlocal maxbits
  for c in A:maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxbits<=40000
  return A
 def add(A,B):return bound((A[0]+B[0],A[1]+B[1]))
 def mul(A,B):
  nonlocal products
  products+=3;assert products<=1000000;a,b=A;c,e=B;p0=a*c;p1=b*e;p2=(a+b)*(c+e);return bound((p0-p1,p2-p0-(c1+1)*p1))
 cache={}
 def ev(pair):
  key=tuple(map(str,pair))
  if key in cache:return cache[key]
  vals=[]
  for poly in pair:
   v=zero
   for c in reversed(poly.coeffs()):v=add(mul(v,R),(c,fmpq(0)))
   vals.append(v)
  result=add(vals[0],mul((fmpq(0),fmpq(1)),vals[1]));cache[key]=result;return result
 m4=d['phase_monomials'];m2=[tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),2)];m3=[tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),3)];m1=[tuple(int(j==i)for j in range(5))for i in range(5)];m5=[tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),5)];index={m:j for j,m in enumerate(m5)};Q=[]
 for i in range(30):
  row={}
  for j,pair in d['all_field_columns'][15*i].items():mon=tuple(a-b for a,b in zip(m4[j],m2[0]));assert min(mon)>=0;row[mon]=ev(pair)
  Q.append(row)
 F=[{m4[j]:ev(pair)for j,pair in d['all_field_columns'][450+i].items()}for i in range(15)];T4=[{m4[j]:ev(pair)for j,pair in tar.items()}for tar in d['all_field_targets']]
 # beta=(D/s)*sum Hinv[4,j]*adaptedphase_j, withD/s a base unit.
 gold=archive('certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz')['fresh_actual_constant_determinant48_adapted_coordinates'];powers=[one,(fmpq(0),fmpq(1))]
 for j in range(2,101):powers.append(mul(powers[-1],powers[1]))
 rpow=[one]
 for j in range(1,101):rpow.append(mul(rpow[-1],R))
 beta=[]
 for co in gold['actual_polynomial_inverse'][4]:
  assert not co['imag']and co['den']==[[[0,0],'1']];value=zero
  for(a,b),c in co['real']:value=add(value,mul((fmpq(c),fmpq(0)),mul(rpow[a],powers[b])))
  beta.append(value)
 targets=[]
 for tar in T4:
  out={}
  for m,co in tar.items():
   for k,b in enumerate(beta):
    mon=tuple(a+int(j==k)for j,a in enumerate(m));out[mon]=add(out.get(mon,zero),mul(co,b))
  targets.append(out)
 columns=[];labels=[]
 for i,row in enumerate(Q):
  for mon in m3:columns.append({index[tuple(a+b for a,b in zip(m,mon))]:v for m,v in row.items()if any(v)});labels.append(['Q',i,list(mon)])
 for i,row in enumerate(F):
  for mon in m1:columns.append({index[tuple(a+b for a,b in zip(m,mon))]:v for m,v in row.items()if any(v)});labels.append(['Pf',i,list(mon)])
 assert len(columns)==1125 and len(columns)*len(m5)<=2000000;p=1009;sv=next(v for v in range(p)if(v*v+6*v+1)%p==0)
 def mod(v):return(int(v[0].numerator)%p*pow(int(v[0].denominator)%p,-1,p)+sv*int(v[1].numerator)%p*pow(int(v[1].denominator)%p,-1,p))%p
 numeric=[[mod(col.get(i,zero))for i in range(126)]for col in columns];RR,rk=nmod_mat(numeric,p).transpose().rref();chosen=[next(j for j in range(1125)if RR[i,j])for i in range(rk)];augs=[nmod_mat([numeric[j]for j in chosen]+[[mod(tar.get(m,zero))for m in m5]],p).rank()for tar in targets];print('Q0_REAL_Q_CLOSED_POINT_FINITE_MEMBERSHIP',epsilon,point,'source',rk,'aug',augs,flush=True);assert augs==[rk,rk],('degree5_beta_membership_fails',epsilon,point,rk,augs);B,rk2=nmod_mat([numeric[j]for j in chosen],p).rref();eq=[next(j for j in range(126)if B[i,j])for i in range(rk2)];assert rk2==rk and(2*rk)**2<=2000000;AA=[];TT=[]
 for i in eq:
  row0=[];row1=[]
  for j in chosen:a,b=columns[j].get(i,zero);row0.extend([a,-b]);row1.extend([b,a-c1*b])
  AA.extend([row0,row1]);t=[tar.get(m5[i],zero)for tar in targets];TT.extend([[v[0]for v in t],[v[1]for v in t]])
 signal.alarm(120);X=fmpq_mat(AA).solve(fmpq_mat(TT));weights=[[[X[2*j,h],X[2*j+1,h]]for h in range(2)]for j in range(rk)]
 for row in weights:
  for pair in row:bound(pair)
 for h in range(2):
  signal.alarm(120)
  for i,m in enumerate(m5):
   value=zero
   for k,j in enumerate(chosen):
    pair=columns[j].get(i,zero)
    if any(pair)and any(weights[k][h]):value=add(value,mul(pair,weights[k][h]))
   assert value==targets[h].get(m,zero),('all126_closed_field_phase',h,m)
  print('PASS_Q0_REAL_Q_CLOSED_POINT_ALL126_PHASE_BOTH_FIELD_COMPONENTS',epsilon,point,h,'products',products,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_BETA_P_ELL_M_AT_CLOSED_H_RECOGNITION_POLAR_POINT','epsilon':epsilon,'point':point,'actual_r_in_field':list(map(str,R)),'actual_beta_polynomial_coefficients':[[str(c)for c in pair]for pair in beta],'actual_beta_unit_ledger':'Originalsourcebeta=baseunit*z6;z6=D*oldw4=(D/s)*sumHinv4j*newphase_j;D/s is baseunit. Thusdisplayedbeta nonzero fororiginalAS.','minimal_polynomial':[1,6,1],'source_variable_labels':[labels[j]for j in chosen],'actual_positive_scalar_weights':[[[str(c)for c in pair]for pair in row]for row in weights],'all_two_times126_phase_both_field_coefficients_exact':True,'QQ_matrix_dimension':2*rk,'native_field_scalar_products':products,'maximum_coefficient_bits':maxbits,'scope':'OriginalAS P/beta units forceell=mzeroatdisplayedr/q0,forbothsrootsandBOTHybranches,sinceall30realQarenecessary165. Planeonly;constructedconicseparate.','seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/f'work/after_threeL_q0_real_Q_{point}_beta_positive.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_Q0_REAL_Q_CLOSED_POINT_BETA_RECOGNITION',epsilon,point,'products',products,'bits',maxbits,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--epsilon',type=int,default=1);ap.add_argument('--point',choices=['r1','rs1'],default='r1');ap.add_argument('--save-to');a=ap.parse_args();out=run(a.epsilon,a.point)
 if a.save_to:write_new_archive(ROOT/a.save_to,out)
