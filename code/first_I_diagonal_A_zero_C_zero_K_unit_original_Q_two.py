"""Actual original15Q on the beta-unit two-source at C=0,k*K!=0."""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();K=u*u*k-k*k-k-1;H=31*u**8-108*u**6+100*u**4-8*u*u-23;a.units.extend([k,K,H]);z,o=a.Z,a.O;src=json.load(open(ROOT/'work/A_zero_C_zero_K_unit_AS_two_source.json'));T=[[a.decode(v)for v in row]for row in src['actual_original_top_polynomial_two_source']]
 qraw=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');texts=qraw['known_six_quadrics']+[r['quadric']for r in qraw['records']]+[qraw['reflected_quadric']];ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));mons=[tuple(m.count(i)for i in range(2))for m in itertools.combinations_with_replacement(range(2),2)];mi={m:j for j,m in enumerate(mons)};tp=[o];t=a.norm(u*u+1,u)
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
  for h,l in itertools.product(range(2),repeat=2):at=mi[tuple(int(v==h)+int(v==l)for v in range(2))];row[at]=a.add(row[at],a.mul(T[i][h],T[j][l]))
  products[i,j]=row
 Q=[];units=[]
 for idx,co in enumerate(parsed):
  signal.alarm(120);rr=[a.total(a.mul(v,products[ids][j])for ids,v in co.items())for j in range(3)];D=a.o
  for p,d in rr:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in rr];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  pp=[p//U for p in pp];s=a.norm(U,D);a.unit(s[0]);a.unit(s[1]);Q.append(pp);units.append(s)
  for p,c in zip(pp,rr):assert a.mul(a.poly(p),s)==c
  print('A0_CUNIT_ORIGINAL_Q_FOUR',idx,'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True);assert time.monotonic()-st<600
 out={'status':'ACTUAL_ORIGINAL15Q_TWO_SOURCE_C0_K_UNIT_AWAY_FROM_RECORDED_OCTIC','actual_phase_names':['F','b'],'actual_phase2_monomials':list(map(list,mons)),'actual_original15Q':[[a.encode(a.poly(p))for p in row]for row in Q],'actual_original_Q_unit_scales':list(map(a.encode,units)),'all45_original_Q_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_zero_K_unit_original_Q_two.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_K_UNIT_ORIGINAL_Q_TWO',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
