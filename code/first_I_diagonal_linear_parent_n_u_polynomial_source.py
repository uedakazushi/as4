"""Physical n/u polynomial SFW+ell/m source for the rational parent.
Only true base units are removed. In particular n-1 is never inverted.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_linear_parent_nt_arithmetic import NTArithmetic

class NUArithmetic(Arithmetic):
 def __init__(self):
  super().__init__();self.C=fmpq_mpoly_ctx.get(('n','u'));self.h,self.u=self.C.gens();n,u=self.h,self.u;self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=(self.z,self.o);self.O=(self.o,self.o);self.units=[n,n+1,n-3,u,u-1,u+1,u*u+1]

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=NUArithmetic();b=NTArithmetic();n,u=a.h,a.u;z,o=a.Z,a.O;x=json.load(open(ROOT/'work/linear_parent_after_threeL_five_source.json'));raw=[[b.pdecode(c)for c in row]for row in x['actual_original_top_five_source_both_xi_components']];inverse=[[b.pdecode(c)for c in row]for row in x['actual_SFW_ell_m_coordinate_inverse']];top=[[b.ptotal(b.pmult(raw[i][k],inverse[k][j])for k in range(5))for j in range(5)]for i in range(12)]
 cache={};powercache={}
 def power(p,k):
  key=(str(p),k)
  if key not in powercache:powercache[key]=a.o if k==0 else a.pmul(power(p,k-1),p)
  return powercache[key]
 def poly_nt(row):
  key=tuple((tuple(m),str(q))for m,q in row)
  if key in cache:return cache[key]
  degree=max((m[1]for m,q in row),default=0);out=a.z
  for(i,j),q in row:out=a.bound(out+a.pmul(a.pmul(a.C.constant(fmpq(q))*power(n,i),power(u*u+1,j)),power(u,degree-j)))
  answer=a.norm(out,power(u,degree));cache[key]=answer;return answer
 def dec_nt(c):assert not c['imag'];return a.mul(poly_nt(c['real']),a.inv(poly_nt(c['den'])))
 xi=a.norm(u*u-1,u)
 def pair(c):return a.add(dec_nt(c[0]),a.mul(xi,dec_nt(c[1])))
 CC=[[[pair(c)for c in co]for co in row]for row in x['actual_SFW_ell_m_C_source_both_xi_components']];TT=[[pair(b.pencode(c))for c in row]for row in top];columns=[];scales=[];profiles=[]
 for j in range(5):
  D=a.o
  for row in CC:
   for co in row:d=co[j][1];D=a.pmul(D,d//D.gcd(d))
  a.unit(D);values=[a.pmul(co[j][0],D//co[j][1])for row in CC for co in row];G=a.z
  for p in values:G=G.gcd(p)
  U=a.o
  for f in a.units:
   while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  values=[p//U for p in values];scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);scales.append(scale);columns.append([a.poly(p)for p in values]);profiles.append([max(int(p.degrees()[k])for p in values)for k in range(2)])
  for ab,p in enumerate(values):i,k=divmod(ab,12);assert a.mul(a.poly(p),a.inv(scale))==CC[i][k][j]
  print('LINEAR_PARENT_N_U_POLYNOMIAL_COLUMN',j,'profile',profiles[-1],'products',a.products,'seconds',time.monotonic()-st,flush=True)
 TT=[[a.mul(v,scales[j])for j,v in enumerate(row)]for row in TT]
 for i,row in enumerate((4,5,11)):
  for j in range(5):assert TT[row][j]==(scales[j]if i==j else z)
 assert a.sub(a.mul(a.norm(u*u+1,u),a.norm(u*u+1,u)),a.mul(xi,xi))==a.poly(a.C.constant(4))
 out={'status':'ALL_CLOSED_LINEAR_PARENT_PHYSICAL_N_U_SFW_ELL_M_POLYNOMIAL_FIVE_SOURCE','workingunit_order':list(map(str,a.units)),'actual_polynomial_C_columns':[[a.encode(v)for v in row]for row in columns],'actual_original_top_five_source':[[a.encode(v)for v in row]for row in TT],'actual_SFW_to_polynomial_source_column_units':list(map(a.encode,scales)),'actual_C_column_n_u_degree_profiles':profiles,'all720_original_C_column_inverse_coefficients_exact':True,'all15_actual_SFW_top_coordinate_coefficients_exact':True,'parameter_cover':{'t':'u+u^-1','xi':'u-u^-1'},'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'top_coordinate_replay_native_products':b.products,'seconds':time.monotonic()-st,'scope':'OriginalrationalparentafterprovedThreeL,ALLclosedn!=-1,0,3,u(u2-1)(u2+1)nonzero,includingn1. Sourceonly;AS=>ell/mzeroNOTclaimed.'};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/linear_parent_n_u_polynomial_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALLCLOSED_LINEAR_N_U_POLYNOMIAL_SOURCE',profiles,a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
