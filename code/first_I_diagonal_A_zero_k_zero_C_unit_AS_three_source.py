"""AS-only three-source at A=k=0,C*(u-C)!=0 using the known nonzero beta.
A positive original-Q combination is b*(F+alpha*S+gamma*b); coefficient of
F*b is a working unit at k=0. No parameter gate is discarded.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.extend([C,u-C]);z,o=a.Z,a.O;fr=json.load(open(ROOT/'work/A_zero_C_unit_quadric_unit_frame.json'));q=json.load(open(ROOT/'work/A_zero_C_unit_original_Q_four.json'))
 def spec(v):
  def pp(p):return a.C.from_dict({m:c for m,c in p.to_dict().items()if not m[3]})
  return a.norm(pp(v[0]),pp(v[1]))
 R=[[spec(a.decode(v))for v in row]for row in fr['actual_quadric_rows']];W=[[spec(a.decode(v))for v in row]for row in fr['actual_positive_original15Q_weights']];Q=[[spec(a.decode(v))for v in row]for row in q['actual_original15Q']];factor=a.poly((u*u+2)/2);E=[a.sub(v,a.mul(factor,w))for v,w in zip(R[4],R[3])];EW=[a.sub(v,a.mul(factor,w))for v,w in zip(W[4],W[3])];assert [j for j,c in enumerate(E)if c[0]]==[3,6,9];a.unit(E[6][0]);a.unit(E[6][1])
 for j in range(10):assert a.total(a.mul(w,Q[i][j])for i,w in enumerate(EW))==E[j]
 alpha=a.mul(E[3],a.inv(E[6]));gamma=a.mul(E[9],a.inv(E[6]));T=[[o,z,z],[a.neg(alpha),z,a.neg(gamma)],[z,o,z],[z,z,o]];oldmons=list(map(tuple,q['actual_phase2_monomials']));mons=[tuple(m.count(i)for i in range(3))for m in itertools.combinations_with_replacement(range(3),2)];mi={m:j for j,m in enumerate(mons)};products=[]
 for m in oldmons:
  i,j=[h for h in range(4)for repeat in range(m[h])];row=[z for _ in mons]
  for h,l in itertools.product(range(3),repeat=2):at=mi[tuple(int(v==h)+int(v==l)for v in range(3))];row[at]=a.add(row[at],a.mul(T[i][h],T[j][l]))
  products.append(row)
 rows=[];scales=[]
 for i,co in enumerate(Q):
  rr=[a.total(a.mul(v,products[h][j])for h,v in enumerate(co))for j in range(6)];D=a.o
  for p,d in rr:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in rr];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  pp=[p//U for p in pp];s=a.norm(U,D);a.unit(s[0]);a.unit(s[1]);rows.append(pp);scales.append(s)
  for p,v in zip(pp,rr):assert a.mul(a.poly(p),s)==v
  print('A0_K0_CUNIT_ORIGINAL_Q_THREE',i,'products',a.products,'degree',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 out={'status':'AS_NECESSARY_A0_K0_THREE_SOURCE_WITH_BETA_NONZERO_ON_C_TIMES_U_MINUS_C_UNIT','actual_positive_original15Q_b_times_linear_weights':list(map(a.encode,EW)),'actual_b_times_linear_quadric':list(map(a.encode,E)),'actual_workingunit_F_b_coefficient':a.encode(E[6]),'actual_four_from_S_G_beta_three_source':[[a.encode(v)for v in row]for row in T],'actual_phase2_monomials':list(map(list,mons)),'actual_original15Q_three_source':[[a.encode(a.poly(p))for p in row]for row in rows],'actual_unit_row_scales':list(map(a.encode,scales)),'all10_positive_blinear_and90_original_Q_three_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_k_zero_C_unit_AS_three_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_A0_K0_CUNIT_AS_THREE_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
