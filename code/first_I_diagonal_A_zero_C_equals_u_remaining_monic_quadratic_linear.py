"""Global remaining KJHL-unit one-ratio source: positive monic quadratic.
A polynomial n-division makes a leading Bezout without any extra gate;
reduce every actual univariate Q to positive affine-linear necessities.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;z,o=a.Z,a.O;J=r-2*k-1;H=r-3*k-2;K=r*k-k*k-k-1;L=n*r+r*r-r+1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,J,H,K,L];x=json.load(open(ROOT/'work/A_zero_C_equals_u_remaining_univariate_Q_source.json'));records=x['actual_univariate_source_records'];Q=[[a.decode(v)for v in row['primitive_coefficients']]for row in records];by={rec['source_original_frame_index']:i for i,rec in enumerate(records)};i3,i4=by[3],by[4];C0=K*L*(r-1)**4*(k+1)**6;P10=r*J*(n+r)-(r-1)*(k+1);q3=a.mul(Q[i3][2],a.inv(a.poly(C0)));q4=a.mul(Q[i4][2],a.inv(a.poly(C0)));assert q4==a.poly(-P10);rem=q3;quot=z
 while rem[0].degrees()[0]>0:
  deg=int(rem[0].degrees()[0]);assert rem[1].degrees()[0]<=0;coeff=a.norm(a.C.from_dict({(0,)+m[1:]:c for m,c in rem[0].to_dict().items()if m[0]==deg}),rem[1]);v=a.mul(a.mul(coeff,a.inv(a.poly(r*J))),a.poly(n**(deg-1)));quot=a.add(quot,v);rem=a.sub(rem,a.mul(v,a.poly(P10)))
 assert rem==a.poly((r-1)**2*(k+1)**3);a.unit(rem[0]);w3=a.inv(a.mul(a.poly(C0),rem));w4=a.mul(quot,w3);monic=[a.add(a.mul(w3,p),a.mul(w4,q))for p,q in zip(Q[i3],Q[i4])];assert monic[2]==o;linear=[[a.sub(row[j],a.mul(row[2],monic[j]))for j in range(2)]for row in Q];polyrows=[];scales=[]
 for row in linear:
  D=a.o
  for p,d in row:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in row];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  sc=a.norm(D,U);a.unit(sc[0]);a.unit(sc[1]);rr=[a.mul(v,sc)for v in row];polyrows.append(rr);scales.append(sc)
 R=[list(row)for row in polyrows];W=[[o if i==j else z for j in range(len(R))]for i in range(len(R))];rank=0;piv=[]
 while rank<2:
  choices=[]
  for i in range(rank,len(R)):
   for j,v in enumerate(R[i]):
    if j in piv or not v[0]:continue
    try:a.unit(v[0]);choices.append((len(v[0].to_dict())+len(v[1].to_dict()),j,i))
    except AssertionError:pass
  if not choices:break
  _,j,i=min(choices);R[i],R[rank]=R[rank],R[i];W[i],W[rank]=W[rank],W[i];iv=a.inv(R[rank][j]);R[rank]=[a.mul(v,iv)for v in R[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(len(R)):
   if i==rank:continue
   c=R[i][j];R[i]=[a.sub(v,a.mul(c,w))for v,w in zip(R[i],R[rank])];W[i]=[a.sub(v,a.mul(c,w))for v,w in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('CU_REMAINING_LINEAR_UNIT_PIVOT',rank,j,'products',a.products,'seconds',time.monotonic()-st,flush=True)
 for i,row in enumerate(R):
  for j in range(2):assert a.total(a.mul(W[i][h],polyrows[h][j])for h in range(len(polyrows)))==row[j]
 out={'status':'ACTUAL_REMAINING_ONE_RATIO_POSITIVE_MONIC_QUADRATIC_AND_AFFINE_LINEAR_NECESSITIES','actual_leading_Bezout_indices':[i3,i4],'actual_leading_Bezout_weights':[a.encode(w3),a.encode(w4)],'actual_P10_division_quotient':a.encode(quot),'actual_P10_division_workingunit_remainder':a.encode(rem),'actual_monic_quadratic_coefficients':list(map(a.encode,monic)),'actual_raw_affine_linear_necessary_rows':[[a.encode(v)for v in row]for row in linear],'actual_affine_linear_unit_scales':list(map(a.encode,scales)),'actual_affine_linear_rows':[[a.encode(v)for v in row]for row in polyrows],'rank':rank,'actual_pivot_columns':piv,'actual_reduced_affine_linear_rows':[[a.encode(v)for v in row]for row in R],'actual_positive_affine_linear_row_weights':[[a.encode(v)for v in row]for row in W],'all_monic_and_linear_positive_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_remaining_monic_quadratic_linear.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_REMAINING_MONIC_QUADRATIC_LINEAR_SOURCE','rank',rank,'pivots',piv,a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
