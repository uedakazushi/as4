"""Original fifteen quadrics on the genuine allclosed four-source C=k=0."""
import itertools,json,math,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));y=json.load(open(ROOT/'work/parent_A_zero_C_zero_k_zero_four_source.json'));b=json.load(open(ROOT/'work/parent_A_zero_all_closed_source_audit.json'));p=json.load(open(ROOT/'work/parent_A_zero_C_zero_k_zero_P_source.json'));E=[[a.decode(c)for c in row]for row in b['actual_seven_coordinate_extractor']];N=[[a.decode(c)for c in row]for row in y['actual_kernel_basis']];scales=list(map(a.decode,p['actual_column_unit_scales']));A=[[a.mul(a.total(a.mul(E[i][j],N[j][h])for j in range(12)),a.inv(scales[h]))for h in range(4)]for i in range(7)]
 def spec(v):
  def pp(t):return a.C.from_dict({m:q for m,q in t.to_dict().items()if not m[2]and not m[3]})
  return a.norm(pp(v[0]),pp(v[1]))
 A=[[spec(c)for c in row]for row in A];m4=[tuple(t.count(j)for j in range(4))for t in itertools.combinations_with_replacement(range(4),2)];mi={m:j for j,m in enumerate(m4)};m7=list(map(tuple,x['actual_phase2_monomials']));products=[]
 for m in m7:
  i,j=tuple(q for q in range(7)for repeat in range(m[q]));row=[z for _ in m4]
  for h,l in itertools.product(range(4),repeat=2):at=mi[tuple(int(q==h)+int(q==l)for q in range(4))];row[at]=a.add(row[at],a.mul(A[i][h],A[j][l]))
  products.append(row)
 Q=[];unit=[]
 for row in x['actual_original15Q']:
  rr=[a.total(a.mul(spec(a.decode(c)),products[i][j])for i,c in enumerate(row))for j in range(10)];D=a.o
  for n,d in rr:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(n,D//d)for n,d in rr];G=a.z
  for t in pp:G=G.gcd(t)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  pp=[t//U for t in pp];s=a.norm(U,D);a.unit(s[0]);a.unit(s[1]);Q.append(pp);unit.append(s)
  for t,v in zip(pp,rr):assert a.mul(a.poly(t),s)==v
 out={'status':'EXACT_ACTUAL_C0_K0_FOUR_PHASE_ORIGINAL15Q_WITH_UNIT_NORMALIZATIONS','actual_seven_phase_from_polynomial_four_phase':[[a.encode(c)for c in row]for row in A],'actual_phase2_monomials':list(map(list,m4)),'actual_original15Q':[[a.encode(a.poly(t))for t in row]for row in Q],'actual_original_Q_unit_scales':list(map(a.encode,unit)),'actual_beta_coordinate_on_four_source':list(map(a.encode,A[2])),'all150_original_Q_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_C_zero_k_zero_original_Q_four.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_K0_ORIGINAL15Q_FOUR_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
