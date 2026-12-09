"""C=0,k*K!=0: native positive beta-linear elimination to two phases.
An explicit univariate-k Bezout gives the G coefficient1 away from one
recorded octic u pole; all other roots remain a required closed proof case.
"""
import json,itertools,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_diagonal_A_zero_k_zero_positive_support_replay import parse
INPUT='research_inputs/first_I_diagonal_A_zero_C_zero_G_coefficient_Bezout_weights.json.gz'

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();K=u*u*k-k*k-k-1;H=31*u**8-108*u**6+100*u**4-8*u*u-23;a.units.extend([k,K,H]);z,o=a.Z,a.O;a.names={name:a.poly(g)for name,g in zip(('n','u','C','k'),a.C.gens())};x=json.load(open(ROOT/'work/A_zero_C_zero_nonzero_k_AS_linear.json'));Qsrc=json.load(open(ROOT/'work/A_zero_C_zero_all_ratio_original_Q_four.json'));L=[[a.decode(v)for v in row]for row in x['actual_linear_rows']];W=[[a.decode(v)for v in row]for row in x['actual_positive_original15Q_blinear_weights']];weights=[parse(a,t)for t in archive(INPUT)['weights']];assert len(weights)==2
 for v in weights:assert all(int(d)<=0 for j,d in enumerate(v[1].degrees())if j!=1);a.unit(v[1])
 G=[a.total(a.mul(w,L[i][j])for w,i in zip(weights,(0,9)))for j in range(4)];GW=[a.total(a.mul(w,W[i][j])for w,i in zip(weights,(0,9)))for j in range(15)];assert G[2]==o
 original=[[a.decode(v)for v in row]for row in Qsrc['actual_original15Q']];columns=[3,6,8,9]
 for j in range(10):assert a.total(a.mul(w,original[i][j])for i,w in enumerate(GW))==(G[columns.index(j)]if j in columns else z)
 assert L[1][:3]==[a.poly(4*K),a.poly(4*K),z];d=a.mul(L[1][3],a.inv(a.poly(4*K)));T=[[a.neg(o),a.neg(d)],[o,z],[a.sub(G[0],G[1]),a.sub(a.mul(G[0],d),G[3])],[z,o]]
 for j in range(2):assert a.total(a.mul(G[h],T[h][j])for h in range(4))==z and a.total(a.mul(L[1][h],T[h][j])for h in range(4))==z
 raw=[[a.decode(v)for v in row]for row in Qsrc['actual_original_top_polynomial_four_source']];top=[[a.total(a.mul(raw[i][h],T[h][j])for h in range(4))for j in range(2)]for i in range(12)];scales=[];polycols=[]
 for j in range(2):
  D=a.o
  for row in top:D=a.pmul(D,row[j][1]//D.gcd(row[j][1]))
  a.unit(D);pp=[a.pmul(row[j][0],D//row[j][1])for row in top];content=a.z
  for p in pp:content=content.gcd(p)
  U=a.o
  if content:
   for f in a.units:
    while not content.is_constant()and not content%f:content=content//f;U=a.pmul(U,f)
  pp=[p//U for p in pp];sc=a.norm(D,U);a.unit(sc[0]);a.unit(sc[1]);polycols.append(pp);scales.append(sc)
  for p,row in zip(pp,top):assert a.mul(row[j],sc)==a.poly(p)
  print('C0_KUNIT_TOP_TWO_COLUMN',j,'degrees',[max(int(p.degrees()[h])for p in pp)for h in range(4)],'products',a.products,'seconds',time.monotonic()-st,flush=True)
 out={'status':'ACTUAL_AS_NECESSARY_C0_K_UNIT_TWO_SOURCE_AWAY_FROM_RECORDED_OCTIC_U_POLE','actual_octic_extra_u_pole':a.encode(a.poly(H)),'actual_G_coefficient_Bezout_weights':list(map(a.encode,weights)),'actual_positive_original15Q_b_times_Glinear_weights':list(map(a.encode,GW)),'actual_Glinear_row':list(map(a.encode,G)),'actual_four_from_F_beta_two_source':[[a.encode(v)for v in row]for row in T],'actual_unit_polynomial_column_scales':list(map(a.encode,scales)),'actual_original_top_polynomial_two_source':[[a.encode(a.poly(polycols[j][i]))for j in range(2)]for i in range(12)],'actual_old_beta_equals_unit_times_last_phase':a.encode(scales[1]),'all10_positive_Glinear_and_two_linear_zero_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_zero_K_unit_AS_two_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_K_UNIT_AS_TWO_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
