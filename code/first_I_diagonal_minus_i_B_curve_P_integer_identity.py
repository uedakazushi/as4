"""Independent original polynomial-source replay modulo actual B(h,s).

Clear only final h-denominators, then exact polynomial division by B and
fresh quotient multiplication at all56 cubic phase coefficients. This
does not invert the B leading coefficient at any closed point.
Integer24000degree/40000bit/100000terms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_B_curve_even_polynomial_source.json'));w=json.load(open(ROOT/'work/first_I_diagonal_minus_i_B_curve_two_cubic_P_weights_WIP.json'));cr=json.load(open(ROOT/'work/first_I_diagonal_minus_i_B_curve_cubic_polynomial_source.json'));C=fmpq_mpoly_ctx.get(('h','s'));z,o=C.constant(0),C.constant(1);products=0;md=[0,0];mb=0;mt=0
 def bound(p):
  nonlocal mb,mt
  dd=p.to_dict();mt=max(mt,len(dd));assert len(dd)<=100000
  for j,a in enumerate(p.degrees()):md[j]=max(md[j],int(a));assert a<=24000
  for v in dd.values():
   b=max(abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length());mb=max(mb,b);assert b<=40000
  return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def source(c):assert not c['imag']and c['den']==[[[0,0],'1']];return bound(C.from_dict({tuple(m):fmpq(v)for m,v in c['real']}))
 def leaf(c):
  assert not c['imag'];pol=lambda a:bound(C.from_dict({(int(m[0]),0):fmpq(v)for m,v in a}));return pol(c['real']),pol(c['den'])
 Q=[{tuple(m):source(c)for m,c in row}for row in r['Q']];P={tuple(m):source(c)for m,c in r['actual_main_P']};WW=[[list(map(leaf,c))for c in row]for row in w['positive_original_Q_times_six_variables']];D=o
 for row in WW:
  for c in row:
   for n,d in c:D=mul(D,d//D.gcd(d))
 Wr=[]
 for row in WW:
  nr=[]
  for c in row:
   q=z
   for j,(n,d)in enumerate(c):
    assert D%d==0;term=mul(n,D//d);q=bound(q+bound(C.from_dict({(m[0],m[1]+j):v for m,v in term.to_dict().items()})))
   nr.append(q)
  Wr.append(nr)
 B=z
 for j,c in enumerate(cr['actual_B_cubic_raw_coefficients']):
  n,d=leaf(c);assert d==o;B=bound(B+C.from_dict({(m[0],j):v for m,v in n.to_dict().items()}))
 units=[tuple(int(i==j)for i in range(6))for j in range(6)];out={};print('B_CURVE_FINAL_H_WEIGHT_LCD','degree',D.degrees(),'seconds',time.monotonic()-st,flush=True)
 for j,row in enumerate(Q):
  for h,wc in enumerate(Wr[j]):
   if not wc:continue
   for m,qc in row.items():
    loc=tuple(a+b for a,b in zip(m,units[h]));out[loc]=bound(out.get(loc,z)+mul(wc,qc))
  print('B_CURVE_ORIGINAL_POLYNOMIAL_Q_REPLAY',j,'seconds',time.monotonic()-st,'degree',md,'bits',mb,flush=True)
 quotients=[]
 for m in[tuple(a.count(j)for j in range(6))for a in itertools.combinations_with_replacement(range(6),3)]:
  residual=bound(out.get(m,z)-mul(D,P.get(m,z)));assert residual%B==0,m;quot=bound(residual//B);assert mul(quot,B)==residual;quotients.append([[list(map(int,mm)),str(v)]for mm,v in sorted(quot.to_dict().items())])
 dp={int(m[0]):v for m,v in D.to_dict().items()};DU=fmpq_poly([dp.get(j,0)for j in range(max(dp,default=-1)+1)]);DR=fmpq_poly(list(reversed(DU.coeffs())));g,a,b=DU.xgcd(DR)
 def ib(q):return bound(C.from_dict({(j,0):v for j,v in enumerate(q.coeffs())if v}))
 ib(g);ib(a);ib(b);assert ib(a*DU+b*DR)==ib(g)
 out={'status':'EXACT_ORIGINAL_POLYNOMIAL_B_CURVE_POSITIVE_P_ALL56_COEFFICIENTS_WITHOUT_LEADING_LOCALIZATION','positive_original_Q_times_six_variables':w['positive_original_Q_times_six_variables'],'all56_actual_polynomial_B_quotient_replays_exact':True,'all56_actual_B_polynomial_quotients':quotients,'no_B_leading_coefficient_inverted_in_final_integer_identity':True,'actual_final_weight_h_denominator_lcm':list(map(str,DU.coeffs())),'actual_reciprocal_denominator':list(map(str,DR.coeffs())),'exact_QQ_reciprocal_Bezout_gcd':list(map(str,g.coeffs())),'exact_QQ_reciprocal_Bezout_s':list(map(str,a.coeffs())),'exact_QQ_reciprocal_Bezout_t':list(map(str,b.coeffs())),'integerclearing_max_degree':md,'integerclearing_max_bits':mb,'integerclearing_max_terms':mt,'integer_products':products,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_B_curve_P_integer_identity.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'LCDdegree',DU.degree(),'reciprocalgcddegree',g.degree(),'degree/bits',md,mb,flush=True);return out


if __name__=='__main__':run()
