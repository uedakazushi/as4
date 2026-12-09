"""Positive P^2 identities on both split off-plane lines, no new poles."""
import json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();h,u=a.h,a.u;a.units.append(u**4+1);z,o=a.Z,a.O;data=json.load(open(ROOT/'work/h_u_offplane_split_branches.json'))
 def add(A,B):
  out=dict(A)
  for k,v in B.items():out[k]=a.add(out.get(k,z),v)
  return{k:v for k,v in out.items()if v[0]}
 def scale(A,c):return{k:a.mul(v,c)for k,v in A.items()if v[0]and c[0]}
 def mul(A,B):
  out={}
  for m,v in A.items():
   for n,w in B.items():k=tuple(x+y for x,y in zip(m,n));out[k]=a.add(out.get(k,z),a.mul(v,w))
  return{k:v for k,v in out.items()if v[0]}
 def monicdivide(A,c):
  # Homogeneous division by F+c*ell. Every leading coefficient is one.
  R=dict(A);Q={};L={(1,0):o,(0,1):c}
  while R:
   m=max(R)
   if not m[0]:break
   v=R[m];n=(m[0]-1,m[1]);Q[n]=a.add(Q.get(n,z),v);R=add(R,scale(mul({n:v},L),a.neg(o)))
  assert not R,('MONIC_LINEAR_NOT_FACTOR',R);return Q
 def encode(A):return[[list(m),a.encode(v)]for m,v in sorted(A.items())]
 out=[]
 for branch,record in enumerate(data['branches']):
  signal.alarm(120);P={tuple(m):a.decode(c)for m,c in record['actual_P_branch_remainder']};PF=[{tuple(m):a.decode(c)for m,c in row}for row in record['actual_Pf15_branch_remainders']]
  c=a.norm(16*h*(2*h+1)*(u*u-1),(h-1)**2*(h+1))if branch==0 else a.norm(16*h*(u*u-1),(h-1)*(h+1));L={(1,0):o,(0,1):c};L2=mul(L,L);param=h-u*u if branch==0 else h*h-u*u;par3=a.poly(param**3);invpar3=a.inv(par3)
  QP=scale(monicdivide(monicdivide(P,c),c),invpar3);qs=[];scales=[]
  for pf in PF:
   q=scale(monicdivide(monicdivide(pf,c),c),invpar3)
   for v in q.values():a.unit(v[1])
   D=a.o
   for n,d in q.values():D=D*(d//D.gcd(d))
   G=a.z
   for n,d in q.values():G=G.gcd(n*(D//d))
   U=a.o
   if G:
    for f in a.units:
     while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
    # Also remove the nonzero rational scalar content.
    vals=[v for n,d in q.values()for v in(n*(D//d)//U).to_dict().values()];numeric=vals[0]if vals else 1
    import math
    num=0;den=1
    for v in vals:num=math.gcd(num,abs(int(v.numerator)));den=math.lcm(den,int(v.denominator))
    U=U*a.C.constant(fmpq(num,den))
   sc=a.norm(U,D)if q else o;scales.append(sc);qs.append(scale(q,a.inv(sc)))
  mons=[(2,0),(1,1),(0,2)];R=[[q.get(m,z)for m in mons]for q in qs];W=[[o if i==j else z for j in range(15)]for i in range(15)];piv=[];rank=0
  while rank<3:
   candidates=[]
   for i in range(rank,15):
    for j in range(3):
     if j in piv or not R[i][j][0]:continue
     try:a.unit(R[i][j][0])
     except AssertionError:continue
     n,d=R[i][j];candidates.append(((len(n.to_dict())+len(d.to_dict()),j,i),i,j))
   if not candidates:break
   _,i,j=min(candidates);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];inv=a.inv(R[rank][j]);R[rank]=[a.mul(v,inv)for v in R[rank]];W[rank]=[a.mul(v,inv)for v in W[rank]]
   for i in range(15):
    if i==rank or not R[i][j][0]:continue
    v=R[i][j];R[i]=[a.sub(x,a.mul(v,y))for x,y in zip(R[i],R[rank])];W[i]=[a.sub(x,a.mul(v,y))for x,y in zip(W[i],W[rank])]
   piv.append(j);rank+=1
  closed_q0_Bezout=None
  if branch==0 and rank==2:
   assert piv==[2,1]
   # Complete the scalar coefficient ideal without inverting h^2+1.
   # g=h^2+1, T=h-u^2, g-(h+u^2)*T=u^4+1.
   g=a.poly(h*h+1);T=a.poly(h-u*u);unit=a.mul(R[4][0],a.inv(g));a.unit(unit[0]);a.unit(unit[1]);wg=[a.mul(v,a.inv(unit))for v in W[4]]
   assert R[4][1:]==[z,z]
   Q=a.mul(a.sub(a.add(R[5][0],R[6][0]),a.mul(a.poly(a.C.constant(32)),T)),a.inv(g));a.unit(Q[1]);wt=[a.mul(a.sub(a.add(v,w),a.mul(Q,c)),a.poly(a.C.constant(fmpq(1,32))))for v,w,c in zip(W[5],W[6],wg)]
   newW=[a.mul(a.sub(v,a.mul(a.poly(h+u*u),w)),a.inv(a.poly(u**4+1)))for v,w in zip(wg,wt)]
   for j in range(3):assert a.total(a.mul(newW[i],qs[i].get(mons[j],z))for i in range(15))==(o if j==0 else z)
   R[2]=[o,z,z];W[2]=newW
   for i in range(2):
    value=R[i][0];R[i]=[a.sub(v,a.mul(value,w))for v,w in zip(R[i],R[2])];W[i]=[a.sub(v,a.mul(value,w))for v,w in zip(W[i],W[2])]
   piv.append(0);rank=3;closed_q0_Bezout={'g':'h^2+1','T':'h-u^2','only_extra_inverse':'u^4+1','actual_unit_residual4_over_g':a.encode(unit),'actual_Q_for_residual5_plus6_minus32T':a.encode(Q),'all45_F2_positive_coefficients_exact':True}
  target=[L2.get(m,z)for m in mons];weights=[a.total(a.mul(target[piv[k]],W[k][i])for k in range(rank))for i in range(15)];reconstructed={}
  for i,q in enumerate(qs):reconstructed=add(reconstructed,scale(q,weights[i]))
  print('BINARY_P_NILPOTENCE_FRAME',branch,'rank',rank,'pivots',piv,'L2_exact',reconstructed==L2,'products',a.products,flush=True)
  if reconstructed!=L2:
   diagnostic={'branch':branch,'actual_primitive_quadrics':[encode(q)for q in qs],'reduced_rows':[[a.encode(c)for c in row]for row in R],'reduced_weights':[[a.encode(c)for c in row]for row in W],'target':list(map(a.encode,target)),'pivots':piv};(ROOT/'work/h_u_binary_nilpotence_partial.json').write_text(json.dumps(diagnostic,indent=2)+'\n')
   for i,row in enumerate(R[rank:],rank):
    for j,v in enumerate(row):
     if v[0]:print('REMAINING_BINARY_PIVOT',i,j,str(v[0].factor()),str(v[1].factor()),flush=True)
  assert reconstructed==L2,('L2_NOT_IN_UNIT_QUADRIC_SPAN',branch)
  # Pf_i = param^3 * L^2 * scale_i * q_i, P=param^3*L^2*QP.
  # P^2 = sum_i (param^3*QP^2*weights_i/scale_i) Pf_i.
  base=scale(mul(QP,QP),par3);positive=[scale(base,a.mul(weights[i],a.inv(scales[i])))for i in range(15)];replayed={}
  for weight,pf in zip(positive,PF):replayed=add(replayed,mul(weight,pf))
  assert replayed==mul(P,P),('ALL_SEVEN_P_SQUARE_COEFFICIENTS',branch)
  for pp in positive+[QP]:
   for v in pp.values():a.unit(v[1])
  out.append({'branch':branch,'actual_common_monic_linear':encode(L),'actual_parameter_common_factor':str(param),'actual_mainP_after_param3_and_L2_division':encode(QP),'actual_fifteen_primitive_quadrics':[encode(q)for q in qs],'actual_primitive_quadric_scales':list(map(a.encode,scales)),'unit_pivot_rank':rank,'closed_q0_Bezout':closed_q0_Bezout,'actual_L2_positive_weights':list(map(a.encode,weights)),'actual_P_square_positive_Pf15_weights':[encode(q)for q in positive],'all_seven_P_square_coefficients_exact':True})
 result={'status':'BOTH_OFFPLANE_BRANCHES_MAIN_P_SQUARE_POSITIVELY_IN_ORIGINAL_PF15','branches':out,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/h_u_binary_P_nilpotence.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS_BOTH_OFFPLANE_P_SQUARE_IDENTITIES',a.products,a.maxdegrees,a.maxbits,result['seconds'],flush=True);return result
if __name__=='__main__':run()
