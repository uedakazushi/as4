"""Unit quadric frame in actual beta coordinates on the closed C=k=0 source."""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_C_zero_k_zero_original_Q_four.json'));b=list(map(a.decode,x['actual_beta_coordinate_on_four_source']));assert b[3]==z;a.unit(b[1][0]);a.unit(b[1][1]);U=[[z for j in range(4)]for i in range(4)];U[0][0]=o;U[2][1]=o;U[3][2]=o;U[1]=[a.neg(a.mul(b[0],a.inv(b[1]))),a.neg(a.mul(b[2],a.inv(b[1]))),z,a.inv(b[1])];oldmons=list(map(tuple,x['actual_phase2_monomials']));mons=sorted(oldmons,reverse=True);ix={m:j for j,m in enumerate(mons)};products=[]
 for m in oldmons:
  i,j=[q for q in range(4)for repeat in range(m[q])];row=[z for _ in mons]
  for h,l in itertools.product(range(4),repeat=2):at=ix[tuple(int(q==h)+int(q==l)for q in range(4))];row[at]=a.add(row[at],a.mul(U[i][h],U[j][l]))
  products.append(row)
 Q=[]
 for co in x['actual_original15Q']:Q.append([a.total(a.mul(a.decode(v),products[i][j])for i,v in enumerate(co))for j in range(10)])
 R=[list(row)for row in Q];W=[[o if i==j else z for j in range(15)]for i in range(15)];rank=0;piv=[]
 added=False
 while rank<10:
  if rank==6 and not added:
   assert piv==[0,1,2,3,4,8]
   E=[a.sub(a.mul(a.poly(a.C.constant(3)),c),a.mul(a.poly(a.C.constant(4)),d))for c,d in zip(R[8],R[7])]
   EW=[a.sub(a.mul(a.poly(a.C.constant(3)),c),a.mul(a.poly(a.C.constant(4)),d))for c,d in zip(W[8],W[7])]
   a.unit(E[5][0]);a.unit(E[5][1]);R.append(E);W.append(EW);added=True
  cand=[]
  for j in range(10):
   if j in piv:continue
   for i in range(rank,len(R)):
    if not R[i][j][0]:continue
    try:a.unit(R[i][j][0]);a.unit(R[i][j][1]);cand.append((j,len(R[i][j][0].to_dict())+len(R[i][j][1].to_dict()),i))
    except AssertionError:pass
  assert cand,(rank,added)
  j,_,i=min(cand);R[i],R[rank]=R[rank],R[i];W[i],W[rank]=W[rank],W[i];iv=a.inv(R[rank][j]);R[rank]=[a.mul(v,iv)for v in R[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(len(R)):
   if i==rank or not R[i][j][0]:continue
   factor=R[i][j];R[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(R[i],R[rank])];W[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('C0_K0_BETA_MONIC_Q',rank,'phase',mons[j],'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
  if rank==8:break
 for i,j in itertools.product(range(len(R)),range(10)):assert a.total(a.mul(W[i][h],Q[h][j])for h in range(15))==R[i][j],('ALL150_POSITIVE_ORIGINAL_Q_COEFFICIENTS',i,j)
 out={'status':'EXACT_C0_K0_UNIT_BETA_QUADRIC_FRAME','actual_old_four_from_S_F_G_beta':[[a.encode(v)for v in row]for row in U],'actual_phase2_monomials':list(map(list,mons)),'actual_original15Q_on_beta_coordinates':[[a.encode(v)for v in row]for row in Q],'rank':rank,'actual_pivot_columns':piv,'actual_necessary_monic_quadrics':[[a.encode(v)for v in row]for row in R[:rank]],'actual_positive_monic_from_original15Q_weights':[[a.encode(v)for v in row]for row in W[:rank]],'actual_remaining_rows':[[a.encode(v)for v in row]for row in R[rank:]],'actual_remaining_positive_original_weights':[[a.encode(v)for v in row]for row in W[rank:]],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_C_zero_k_zero_beta_quadric_frame.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_K0_BETA_QUADRIC_FRAME',rank,piv,a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
