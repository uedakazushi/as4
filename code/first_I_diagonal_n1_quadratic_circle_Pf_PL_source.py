"""Actual Pf and all real/imag PL components on quadratic circle source.

Perphase changes and row contents divide only explicit base units.
Each nativepoly product bounded24000degree/40000bit/100kterms/1mproducts;
120s meaningfulstage/600s total/2GiB. Finite guide is never a proof.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_quadratic_circle_polynomial_seven_source.json'));z=fmpq_poly([]);o=fmpq_poly([1]);r=fmpq_poly([0,1]);unitpolys=[r,r-1,r+1,r*r+1];p=1009;products=0;maxdegree=0
 def dec(c):
  assert not c['imag']and c['den']==[[[0],'1']];d={m[0]:fmpq(v)for m,v in c['real']};return fmpq_poly([d.get(i,0)for i in range(max(d,default=-1)+1)])
 m1=[tuple(int(i==j)for i in range(7))for j in range(7)];m4=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)];C=[[{m:dec(c)for m,c in zip(m1,co)if dec(c)}for co in row]for row in s['actual_phase_scaled_polynomial_full_C']];labelsL=[lab for lab,row in s['actual_phase_scaled_original_real_imag_L_components']];L=[{m:dec(c)for m,c in zip(m1,row)if dec(c)}for lab,row in s['actual_phase_scaled_original_real_imag_L_components']]
 def ev(c):q=c(2);return int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
 CF=[[{m:ev(c)for m,c in co.items()if ev(c)}for co in row]for row in C]
 def fm(a,b):
  out={}
  for m,c in a.items():
   for n,d in b.items():mm=tuple(a+b for a,b in zip(m,n));out[mm]=(out.get(mm,0)+c*d)%p
  return{m:c for m,c in out.items()if c}
 @functools.cache
 def fp(ix):
  if not ix:return{(0,)*7:1}
  out={}
  for j in range(1,len(ix)):
   for m,c in fm(CF[ix[0]][ix[j]],fp(ix[1:j]+ix[j+1:])).items():out[m]=(out.get(m,0)+(-1)**(j+1)*c)%p
  return{m:c for m,c in out.items()if c}
 all_labels=list(itertools.combinations(range(12),8));FF=[[fp(lab).get(m,0)for m in m4]for lab in all_labels];rank=nmod_mat(FF,p).rank();chosen=None
 for excluded in [11,8]+[i for i in range(12)if i not in[11,8]]:
  selected=[i for i,lab in enumerate(all_labels)if excluded not in lab];rr=nmod_mat([FF[i]for i in selected],p).rank()
  if rr==rank:chosen=selected;break
 assert chosen is not None;PF=fp(tuple(range(6)));targetsfinite=[fm(PF,{m:ev(c)for m,c in row.items()if ev(c)})for row in L];aug=[nmod_mat([FF[i]for i in chosen]+[[tar.get(m,0)for m in m4]],p).rank()for tar in targetsfinite];print('FINITE_CIRCLE_ORIGINAL_PF_TARGET_RANKS',rank,aug,'excluded',excluded,'seconds',time.monotonic()-st,flush=True);assert all(rr==rank for rr in aug),'finiteguide negative;no polynomial PL identity attempted'
 def bound(v):
  nonlocal maxdegree
  maxdegree=max(maxdegree,v.degree());assert v.degree()<=24000 and len(v.coeffs())<=100000;assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in v.coeffs());return v
 def pmul(a,b):
  nonlocal products
  out={}
  for m,c in a.items():
   for n,d in b.items():
    products+=1;assert products<=1000000;mm=tuple(a+b for a,b in zip(m,n));out[mm]=bound(out.get(mm,z)+bound(c*d))
  return{m:c for m,c in out.items()if c}
 @functools.cache
 def pf(ix):
  if not ix:return{(0,)*7:o}
  out={}
  for j in range(1,len(ix)):
   for m,c in pmul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])).items():out[m]=bound(out.get(m,z)+(-1)**(j+1)*c)
  return{m:c for m,c in out.items()if c}
 def norm(row):
  g=z
  for c in row.values():g=g.gcd(c)
  scale=o;powers=[]
  for f in unitpolys:
   e=0
   while g:
    q,rem=divmod(g,f)
    if rem:break
    g=q;scale*=f;e+=1
   powers.append(e)
  return{m:c//scale for m,c in row.items()},powers
 pack=lambda row:[[list(m),list(map(str,c.coeffs()))]for m,c in sorted(row.items())];F=[];powers=[]
 for j,i in enumerate(chosen):
  row,pw=norm(pf(all_labels[i]));F.append(pack(row));powers.append(pw)
  if j%16==15:print('CIRCLE_ACTUAL_ORIGINAL_PF',j+1,'of165','seconds',time.monotonic()-st,'products',products,flush=True)
  assert time.monotonic()-st<600
 P=pf(tuple(range(6)));targets=[];tp=[]
 for row in L:tar,pw=norm(pmul(P,row));targets.append(pack(tar));tp.append(pw)
 out={'status':'EXACT_N1_QUADRATIC_CIRCLE_ORIGINAL165PF_AND_ALL_REAL_IMAG_PL_TARGETS_UNIT_NORMALIZED','parameters':['r'],'actual_original_Pf_labels':[list(all_labels[i])for i in chosen],'excluded_C_index':excluded,'actual_unit_normalized_original_Pf':F,'actual_source_unit_factor_powers':powers,'actual_L_component_labels':labelsL,'actual_unit_normalized_original_P_L_components':targets,'actual_target_unit_factor_powers':tp,'structural_unit_factor_order':['r','r-1','r+1','r^2+1'],'all_other_original_contents_retained':True,'actual_main_P':pack(P),'native_products':products,'native_max_degree':maxdegree,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_quadratic_circle_Pf_PL_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'products',products,'degree',maxdegree,flush=True);return out

if __name__=='__main__':run()
