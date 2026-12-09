"""Independent all56 original Q3 coefficient replay with integer clearing.

Final coefficient poles are audited, not silently localized away.
Integer24000degree/40000bit/100000terms/1mproducts;scalar1600 input;
120s/600s/2GiB. This verifies a positive P implication only on its pole open.
"""
import itertools,json,resource,signal,time,sys
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT


def run(branch='linear'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));w=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_fullQ_good_order_P_weights_WIP.json'));r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_unsplit_fifteenQ.json'));C=fmpq_mpoly_ctx.get(tuple(r['parameters']));z,o=C.constant(0),C.constant(1);products=0;md=[0]*len(r['parameters']);mt=0
 def bound(q):
  nonlocal mt
  d=q.to_dict();assert len(d)<=100000,'integer100000terms';mt=max(mt,len(d))
  for i,a in enumerate(q.degrees()):md[i]=max(md[i],int(a));assert a<=24000,'integerdegree24000'
  assert all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in d.values()),'integer40000bit';return q
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def dec(q):
  assert not q['imag'],'real-coefficient marker frame required';p=lambda a:bound(C.from_dict({tuple(m):fmpq(v)for m,v in a}));return p(q['real']),p(q['den'])
 def lcm(a,b):return mul(a,b//a.gcd(b))
 W=[[dec(q)for q in row]for row in w['positive_original_Q_times_six_variables']];Q=[{tuple(m):dec(q)for m,q in row}for row in r['Q']];P={tuple(m):dec(q)for m,q in r['actual_main_P']};DW,DQ,DP=o,o,o
 for row in W:
  for a,d in row:DW=lcm(DW,d)
 for row in Q:
  for a,d in row.values():DQ=lcm(DQ,d)
 for a,d in P.values():DP=lcm(DP,d)
 D=lcm(mul(DW,DQ),DP);print('MINUS_I_MARKER_P_INTEGER_LCD',branch,'seconds',time.monotonic()-st,'degree',md,'maxterms',mt,flush=True);units=[tuple(int(i==j)for i in range(6))for j in range(6)];out={}
 for j,row in enumerate(Q):
  for h,(wr,wd)in enumerate(W[j]):
   if not wr:continue
   for m,(qr,qd)in row.items():
    nn=tuple(a+b for a,b in zip(m,units[h]));den=mul(wd,qd);assert D%den==0;term=mul(mul(wr,qr),D//den);out[nn]=bound(out.get(nn,z)+term)
  print('MINUS_I_MARKER_P_ORIGINAL_Q_REPLAY',branch,j,'seconds',time.monotonic()-st,'degree',md,'maxterms',mt,flush=True)
 mons=[tuple(w.count(j)for j in range(6))for w in itertools.combinations_with_replacement(range(6),3)]
 for m in mons:
  a,d=P.get(m,(z,o));assert out.get(m,z)==mul(a,D//d)
 fac=[(str(q/q.leading_coefficient()),int(e))for q,e in DW.factor()[1]];report={'status':'EXACT_POSITIVE_ORIGINAL_FULL_Q3_MAIN_P_IDENTITY_ALL56_INTEGER_COEFFICIENTS','branch':branch,'parameters':r['parameters'],'positive_original_Q_times_six_variables':w['positive_original_Q_times_six_variables'],'all56_original_coefficient_replays_exact_zero':True,'actual_final_positive_weight_denominator_factors':fac,'integerclearing_max_degree':md,'integerclearing_max_terms':mt,'integer_products':products,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_fullQ_good_order_P_integer_identity.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],branch,'seconds',time.monotonic()-st,'factor_profiles',[(q[:100],e)for q,e in fac],'integerdegree',md,'maxterms',mt,'products',products,flush=True);return report


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'linear')
