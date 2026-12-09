"""Independent polynomial remainder replay at both final finite B poles.

QQ[h]/f, then a monic s-quadratic; all56 original cubic coefficients.
No number-field embedding or finite point is inferred. Integer24000/
40000bit/100000terms/1mproducts;120s/600s/2GiB unchanged.
"""
import itertools,json,resource,signal,time,sys
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT


def run(case='leading'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_B_curve_even_polynomial_source.json'));w=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_B_curve_finite_{case}_QQ_identity.json'));F=fmpq_poly(list(map(fmpq,w['h_monic_polynomial'])));q=[fmpq_poly(list(map(fmpq,c)))for c in w['s_monic_quadratic_coefficients_h_basis']];X=fmpq_poly([0,1]);C=fmpq_mpoly_ctx.get(('h','s'));z,o=C.constant(0),C.constant(1);md=[0,0];mb=0;mt=0;products=0
 def bound(p):
  nonlocal mb,mt
  dd=p.to_dict();mt=max(mt,len(dd));assert len(dd)<=100000
  for j,a in enumerate(p.degrees()):md[j]=max(md[j],int(a));assert a<=24000
  for v in dd.values():
   b=max(abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length());mb=max(mb,b);assert b<=40000
  return p
 def ib(p):bound(C.from_dict({(j,0):v for j,v in enumerate(p.coeffs())if v}));return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def source(c):assert not c['imag']and c['den']==[[[0,0],'1']];return bound(C.from_dict({tuple(m):fmpq(v)for m,v in c['real']}))
 def rem_h(p):return ib(p%F)
 raw=[X**3-X*X-X-1,X**5+3*X**3-X*X+3,-3*X**6+X**4-3*X**3-X,X**6+X**5+X**4-X**3];raw=list(map(rem_h,raw));assert F.gcd(F.derivative()).degree()==0
 if case=='leading':assert not raw[3];lead=raw[2];expected=q
 else:
  assert case=='n5half';lead=raw[3];expected=[q[0],q[0]+q[1],q[1]+q[2],q[2]]
 assert all(rem_h(lead*c)==a for a,c in zip(raw,expected));gg,s0,t0=lead.xgcd(F);assert gg.degree()==0 and s0*lead+t0*F==gg
 dh=F.degree();W=[[bound(C.from_dict({(j,i):fmpq(c[i*dh+j])for i in range(2)for j in range(dh)if fmpq(c[i*dh+j])}))for c in row]for row in w['positive_original_Q_times_six_variables_QQ_basis']];Q=[{tuple(m):source(c)for m,c in row}for row in r['Q']];P={tuple(m):source(c)for m,c in r['actual_main_P']};units=[tuple(int(i==j)for i in range(6))for j in range(6)];out={}
 for j,row in enumerate(Q):
  for k,wc in enumerate(W[j]):
   if not wc:continue
   for m,c in row.items():
    loc=tuple(a+b for a,b in zip(m,units[k]));out[loc]=bound(out.get(loc,z)+mul(wc,c))
 for m in[tuple(a.count(j)for j in range(6))for a in itertools.combinations_with_replacement(range(6),3)]:
  residual=bound(out.get(m,z)-P.get(m,z));coeff={}
  for (a,b),v in residual.to_dict().items():coeff.setdefault(int(b),{})[int(a)]=v
  cc=[rem_h(fmpq_poly([coeff.get(j,{}).get(i,0)for i in range(max(coeff.get(j,{}),default=-1)+1)]))for j in range(max(coeff,default=-1)+1)]
  for j in range(len(cc)-1,1,-1):
   co=cc[j]
   if co:
    for k in range(2):cc[j-2+k]=rem_h(ib(cc[j-2+k]-ib(co*q[k])))
   cc[j]=fmpq_poly([0])
  assert all(not c for c in cc),m
 out={'status':'INDEPENDENT_ALL56_ORIGINAL_POLYNOMIAL_PHASE_COEFFICIENT_REMAINDERS_EXACT_ZERO_ON_FINITE_B_POLE','case':case,'all56_original_polynomial_remainders_mod_h_then_s_quadratic_exact_zero':True,'actual_B_factorization_mod_h_exact':True,'s_quadratic_leading_unit_positive_Bezout':{'gcd':list(map(str,gg.coeffs())),'coefficient_s':list(map(str,s0.coeffs())),'coefficient_t':list(map(str,t0.coeffs()))},'discarded_B_component_only_s_plus_one_base_unit':case=='n5half','integerclearing_max_degree':md,'integerclearing_max_bits':mb,'integerclearing_max_terms':mt,'integer_products':products,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_B_curve_finite_{case}_integer_replay.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],case,'seconds',time.monotonic()-st,'degree/bits',md,mb,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'leading')
