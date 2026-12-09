"""Literal originalQ15 on the four-kernel over the C=u, all remaining ratios closed branch.
Compose actual top coordinates first, then unit-clear columns, keeping beta.
"""
import itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.append(k);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_equals_u_all_ratio_unit_four_kernel.json'));old=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));N=[[a.decode(c)for c in row]for row in x['actual_seven_from_four_kernel']];
 def spec(v):
  def pp(p):
   dd={}
   for m,c in p.to_dict().items():
    at=(m[0],m[1]+m[2],0,m[3]);dd[at]=dd.get(at,0)+c
   return a.C.from_dict(dd)
  return a.norm(pp(v[0]),pp(v[1]))
 raw=[[spec(a.decode(c))for c in row]for row in old['actual_original_top_from_seven_beta_phases']];perm=[0,1,2,3];N=[[row[j]for j in perm]for row in N];T=[[a.total(a.mul(raw[i][h],N[h][j])for h in range(7))for j in range(4)]for i in range(12)];scales=[];top=[]
 for j in range(4):
  D=a.o
  for row in T:D=a.pmul(D,row[j][1]//D.gcd(row[j][1]))
  a.unit(D);pp=[a.pmul(row[j][0],D//row[j][1])for row in T];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  pp=[p//U for p in pp];scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);scales.append(scale);top.append(pp)
  for p,row in zip(pp,T):assert a.mul(row[j],scale)==a.poly(p)
  print('CU_ALLK_TOP_POLYNOMIAL_COLUMN',j,'degrees',[max(int(p.degrees()[h])for p in pp)for h in range(4)],'products',a.products,'seconds',time.monotonic()-st,flush=True)
 T=[[a.poly(top[j][i])for j in range(4)]for i in range(12)];NN=[[a.mul(N[i][j],scales[j])for j in range(4)]for i in range(7)];assert NN[2]==[z,z,z,scales[3]]
 qraw=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');texts=qraw['known_six_quadrics']+[r['quadric']for r in qraw['records']]+[qraw['reflected_quadric']];ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));mons=[tuple(m.count(i)for i in range(4))for m in itertools.combinations_with_replacement(range(4),2)];mi={m:j for j,m in enumerate(mons)};tp=[o];t=a.norm(u*u+1,u)
 for j in range(16):tp.append(a.mul(tp[-1],t))
 parsed=[];used=set()
 for text in texts:
  row={}
  for m,c in fmpq_mpoly(text,ctx).to_dict().items():
   ids=tuple(j for j in range(12)for repeat in range(m[j]));assert len(ids)==2;used.add(ids);v=a.mul(a.poly(a.C.constant(c)*n**(m[12]+m[13])),tp[m[14]]);row[ids]=a.add(row.get(ids,z),v)
  parsed.append(row)
 products={}
 for i,j in sorted(used):
  row=[z for _ in mons]
  for h,l in itertools.product(range(4),repeat=2):at=mi[tuple(int(v==h)+int(v==l)for v in range(4))];row[at]=a.add(row[at],a.mul(T[i][h],T[j][l]))
  products[i,j]=row
 Q=[];units=[]
 for idx,co in enumerate(parsed):
  signal.alarm(120);rr=[a.total(a.mul(v,products[ids][j])for ids,v in co.items())for j in range(10)];D=a.o
  for p,d in rr:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in rr];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  pp=[p//U for p in pp];s=a.norm(U,D);a.unit(s[0]);a.unit(s[1]);Q.append(pp);units.append(s)
  for p,c in zip(pp,rr):assert a.mul(a.poly(p),s)==c
  print('CU_ALLK_ORIGINAL_Q_FOUR',idx,'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True);assert time.monotonic()-st<600
 out={'status':'ACTUAL_ORIGINAL15Q_POLYNOMIAL_FOUR_SOURCE_ON_THE_C_EQUALS_U_ALL_OTHER_RATIO_BRANCH','actual_phase_names':['S','F','G','b'],'actual_seven_from_polynomial_four_source':[[a.encode(c)for c in row]for row in NN],'actual_original_top_polynomial_four_source':[[a.encode(c)for c in row]for row in T],'actual_unit_column_scales':list(map(a.encode,scales)),'actual_beta_coordinate_unit_times_last_phase':a.encode(scales[3]),'actual_phase2_monomials':list(map(list,mons)),'actual_original15Q':[[a.encode(a.poly(p))for p in row]for row in Q],'actual_original_Q_unit_scales':list(map(a.encode,units)),'all150_original_Q_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_all_ratio_original_Q_four.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_ALLK_ORIGINAL_Q_FOUR',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
