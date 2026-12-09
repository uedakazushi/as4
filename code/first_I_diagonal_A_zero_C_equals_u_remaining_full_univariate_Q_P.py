"""Complete the one-ratio AS source with actual S from Sb, SF/SG and PfP.
The monic quadratic reduces both cubic positive necessities and actualP
to affine-linear forms, all in the declared KJHL-unit parameter ring.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;z,o=a.Z,a.O;J=r-2*k-1;H=r-3*k-2;K=r*k-k*k-k-1;L=n*r+r*r-r+1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,J,H,K,L];q=json.load(open(ROOT/'work/A_zero_C_equals_u_remaining_univariate_Q_source.json'));m=json.load(open(ROOT/'work/A_zero_C_equals_u_remaining_monic_quadratic_linear.json'));src=json.load(open(ROOT/'work/A_zero_C_equals_u_KJHL_unit_five_frame_affine_r_source.json'));ff=list(map(a.decode,q['actual_f_from_x']));gg=list(map(a.decode,q['actual_g_from_x']));monic=list(map(a.decode,m['actual_monic_quadratic_coefficients']));assert monic[2]==o;ctx=fmpq_mpoly_ctx.get(('n','r','s','f','g','k'));index={v:i for i,v in enumerate(src['source_original_frame_indices'])};polys=[fmpq_mpoly(t,ctx)for t in src['source_texts']]
 def conv(P,Q):
  out=[z for _ in range(len(P)+len(Q)-1)]
  for i,p in enumerate(P):
   for j,q in enumerate(Q):out[i+j]=a.add(out[i+j],a.mul(p,q))
  return out
 fp=[[o],ff,conv(ff,ff)];gp=[[o],gg,conv(gg,gg)]
 def evaluate(p,ss):
  groups={}
  for mm,c in p.to_dict().items():assert mm[2]<=1 and sum(mm[2:5])<=2;groups.setdefault(mm[2:5],{})[(mm[0],mm[1],mm[5])]=c
  out=[z,z,z,z]
  for (s,f,g),dd in groups.items():
   vals=conv(conv([o]if not s else ss,fp[f]),gp[g]);coef=a.poly(a.C.from_dict(dd))
   for j,v in enumerate(vals):out[j]=a.add(out[j],a.mul(coef,v))
  assert out[3]==z or any(mm[2]for mm in p.to_dict());return out
 sb=polys[index[2]];assert all(mm[3]==mm[4]==0 for mm in sb.to_dict()if mm[2]);gamma=a.poly(a.C.from_dict({(mm[0],mm[1],mm[5]):c for mm,c in sb.to_dict().items()if mm[2]}));a.unit(gamma[0]);a.unit(gamma[1]);raw=evaluate(sb,[z]);assert raw[3]==z;ss=[a.mul(a.neg(v),a.inv(gamma))for v in raw[:3]];assert evaluate(sb,ss)==[z,z,z,z]
 def reduce_monic(values):
  out=list(values)+[z]*(4-len(values));a3=out[3];out[1]=a.sub(out[1],a.mul(a3,monic[0]));out[2]=a.sub(out[2],a.mul(a3,monic[1]));out[3]=z;a2=out[2];out[0]=a.sub(out[0],a.mul(a2,monic[0]));out[1]=a.sub(out[1],a.mul(a2,monic[1]));out[2]=z;quotient=[a2,a3];back=conv(monic,quotient);back[0]=a.add(back[0],out[0]);back[1]=a.add(back[1],out[1]);assert back==list(values)+[z]*(4-len(values)), 'FULL_MONIC_DIVISION_MULTIPLYBACK';return out[:2],quotient
 def normalize(row):
  D=a.o
  for p,d in row:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in row];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);answer=[a.mul(v,scale)for v in row];return answer,scale
 extra=[];rows=[[a.decode(v)for v in row]for row in m['actual_affine_linear_rows']]
 for original in(0,1):
  values=evaluate(polys[index[original]],ss);linear,quotient=reduce_monic(values);norm,scale=normalize(linear);extra.append({'original_frame_index':original,'actual_cubic_coefficients':list(map(a.encode,values)),'actual_monic_division_quotient':list(map(a.encode,quotient)),'actual_raw_linear_remainder':list(map(a.encode,linear)),'actual_unit_normalization':a.encode(scale),'actual_linear_necessary_row':list(map(a.encode,norm))});rows.append(norm);print('CU_FULL_EXTRA_LINEAR',original,'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 Pvalues=evaluate(fmpq_mpoly(src['actual_P_text'],ctx),ss);assert Pvalues[3]==z;Pline,Pquot=reduce_monic(Pvalues);PN,PS=normalize(Pline);rank=0;piv=[];R=[list(row)for row in rows];W=[[o if i==j else z for j in range(len(R))]for i in range(len(R))]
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
  piv.append(j);rank+=1
 for i,row in enumerate(R):
  for j in range(2):assert a.total(a.mul(W[i][h],rows[h][j])for h in range(len(rows)))==row[j]
 for v in ss+Pline+PN:
  a.unit(v[1])
 out={'status':'ACTUAL_COMPLETE_ONE_RATIO_SOURCE_WITH_SF_SG_AND_PRINCIPAL_P_REDUCED_BY_POSITIVE_MONIC_QUADRATIC','actual_S_from_x':list(map(a.encode,ss)),'actual_S_unit_coefficient':a.encode(gamma),'actual_extra_SF_SG_linear_necessities':extra,'actual_complete_affine_linear_necessary_rows':[[a.encode(v)for v in row]for row in rows],'rank':rank,'actual_pivot_columns':piv,'actual_reduced_affine_linear_rows':[[a.encode(v)for v in row]for row in R],'actual_positive_affine_linear_row_weights':[[a.encode(v)for v in row]for row in W],'actual_P_quadratic_coefficients':list(map(a.encode,Pvalues[:3])),'actual_P_monic_division_quotient':list(map(a.encode,Pquot)),'actual_P_raw_linear_remainder':list(map(a.encode,Pline)),'actual_P_unit_linear_normalization':a.encode(PS),'actual_P_normalized_linear_remainder':list(map(a.encode,PN)),'actual_P_remainder_is_zero':all(v==z for v in Pline),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_remaining_full_univariate_Q_P.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_COMPLETE_UNIVARIATE_SOURCE','rank',rank,'PZERO',out['actual_P_remainder_is_zero'],a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
