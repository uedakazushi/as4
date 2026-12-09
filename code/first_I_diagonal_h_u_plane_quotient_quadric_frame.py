"""Small working-ring frame of the fifteen exact Pf/second-conic quotients."""
import json,math,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();h,u=a.h,a.u;a.units +=[h-u,h+u,h*u-1,h*u+1,u**4+1,3*u*u-2,2*u*u-3];z,o=a.Z,a.O;x=json.load(open(ROOT/'work/h_u_plane_Pf_conic_quotients.json'));mons=[(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1)];original=[];scales=[]
 for row in x['actual_fifteen_Pf_second_conic_quadratic_quotients']:
  pp={tuple(m):a.decode(v)for m,v in row};D=a.o
  for n,d in pp.values():D=a.pmul(D,d//D.gcd(d))
  G=a.z
  for n,d in pp.values():G=G.gcd(a.pmul(n,D//d))
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
   num=0;den=1
   for n,d in pp.values():
    for c in(n*(D//d)//U).to_dict().values():num=math.gcd(num,abs(int(c.numerator)));den=math.lcm(den,int(c.denominator))
   U=U*a.C.constant(fmpq(num,den))
  scale=a.norm(U,D)if pp else o;scales.append(scale);original.append([a.mul(pp.get(m,z),a.inv(scale))for m in mons])
 N=15;R=[list(row)for row in original];W=[[o if i==j else z for j in range(N)]for i in range(N)];piv=[];rank=0;unitcache={}
 def isunit(p):
  key=str(p)
  if key not in unitcache:
   try:a.unit(p);unitcache[key]=True
   except AssertionError:unitcache[key]=False
  return unitcache[key]
 while rank<5:
  candidates=[]
  for i in range(rank,N):
   for j in range(5):
    if j in piv or not R[i][j][0]:continue
    n,d=R[i][j]
    if isunit(n):candidates.append(((len(n.to_dict())+len(d.to_dict()),max(map(int,n.degrees())),j,i),i,j))
  if not candidates:break
  _,i,j=min(candidates);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];inv=a.inv(R[rank][j]);R[rank]=[a.mul(v,inv)for v in R[rank]];W[rank]=[a.mul(v,inv)for v in W[rank]]
  for i in range(N):
   if i==rank or not R[i][j][0]:continue
   value=R[i][j];R[i]=[a.sub(v,a.mul(value,w))for v,w in zip(R[i],R[rank])];W[i]=[a.sub(v,a.mul(value,w))for v,w in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('QUOTIENT_QUADRIC_UNIT_PIVOT',rank,mons[j],'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 for i,row in enumerate(R[rank:],rank):
  for j,v in enumerate(row):
   if v[0]:print('REMAINING_QUOTIENT_ENTRY',i,j,str(v[0].factor())[:600],str(v[1].factor())[:200],flush=True)
 for i in range(rank):
  for j in range(5):assert a.total(a.mul(W[i][k],original[k][j])for k in range(N))==R[i][j]
 out={'status':'UNIT_QUADRIC_QUOTIENT_FRAME_COMPLETE'if rank==5 else'PARTIAL_UNIT_QUADRIC_QUOTIENT_FRAME','phase2_monomials':list(map(list,mons)),'workingunit_and_completed_strata_factor_order':list(map(str,a.units)),'unit_pivot_rank':rank,'actual_pivot_columns':piv,'actual_reduced_rows':[[a.encode(v)for v in row]for row in R],'actual_reduced_positive_source_weights':[[a.encode(v)for v in row]for row in W],'actual_source_unit_scales':list(map(a.encode,scales)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/h_u_plane_quotient_quadric_frame.json').write_text(json.dumps(out,indent=2)+'\n');print('QUOTIENT_QUADRIC_UNIT_FRAME_RESULT','rank',rank,'products',a.products,'degrees',a.maxdegrees,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':run()
