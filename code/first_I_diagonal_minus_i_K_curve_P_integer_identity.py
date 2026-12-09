"""Independent all56 quadratic-field original P coefficient replays.

Two polynomial limbs are checked with d2=t4-4t2+36,without fraction
normalization. Integer24000degree/40000bit/100000terms/1mproducts;
120s/600s/2GiB unchanged. Closed-pole coverage separately required.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_K_curve_original_source.json'));w=json.load(open(ROOT/'work/first_I_diagonal_minus_i_K_curve_P_weights_WIP.json'));z,o=fmpq_poly([0]),fmpq_poly([1]);products=0;md=0;mb=0;mt=0
 def bound(p):
  nonlocal md,mb,mt
  md=max(md,int(p.degree()));mt=max(mt,len(p.coeffs()));assert p.degree()<=24000 and len(p.coeffs())<=100000
  for c in p.coeffs():
   b=max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());mb=max(mb,b);assert b<=40000
  return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def pol(a):
  d={int(m[0]):fmpq(v)for m,v in a};return bound(fmpq_poly([d.get(j,0)for j in range(max(d,default=-1)+1)]))
 def base(c):assert not c['imag'];return pol(c['real']),pol(c['den'])
 def dec(c):return[base(a)for a in c]
 def lcm(a,b):return mul(a,b//a.gcd(b))
 W=[[dec(c)for c in row]for row in w['positive_original_Q_times_six_variables']];Q=[{tuple(m):dec(c)for m,c in row}for row in r['Q']];P={tuple(m):dec(c)for m,c in r['actual_main_P']};sq,sd=base(r['base_square']);DW,DQ,DP=o,o,o
 for row in W:
  for c in row:
   for n,d in c:DW=lcm(DW,d)
 for row in Q:
  for c in row.values():
   for n,d in c:DQ=lcm(DQ,d)
 for c in P.values():
  for n,d in c:DP=lcm(DP,d)
 D=lcm(mul(mul(DW,DQ),sd),DP);units=[tuple(int(i==j)for i in range(6))for j in range(6)];out={};print('K_CURVE_INTEGER_LCD','Ddegree',D.degree(),'DWdegree',DW.degree(),'seconds',time.monotonic()-st,flush=True)
 for j,row in enumerate(Q):
  for h,wc in enumerate(W[j]):
   if not any(a for a,d in wc):continue
   for m,qc in row.items():
    mm=tuple(a+b for a,b in zip(m,units[h]));acc=out.setdefault(mm,[z,z])
    for i,k in itertools.product(range(2),repeat=2):
     wn,wd=wc[i];qn,qd=qc[k]
     if not wn or not qn:continue
     num=mul(wn,qn);den=mul(wd,qd)
     if i==k==1:num=mul(num,sq);den=mul(den,sd)
     assert D%den==0;acc[(i+k)%2]=bound(acc[(i+k)%2]+mul(num,D//den))
  print('K_CURVE_ORIGINAL15Q_INTEGER_REPLAY',j,'seconds',time.monotonic()-st,'degree',md,'bits',mb,flush=True)
 mons=[tuple(w.count(j)for j in range(6))for w in itertools.combinations_with_replacement(range(6),3)]
 for m in mons:
  a=P.get(m,[(z,o),(z,o)]);b=out.get(m,[z,z])
  for limb in range(2):pn,pd=a[limb];assert D%pd==0 and b[limb]==mul(pn,D//pd),(m,limb)
 DR=fmpq_poly(list(reversed(DW.coeffs())));g,a,b=DW.xgcd(DR);bound(g);bound(a);bound(b);assert bound(mul(a,DW)+mul(b,DR))==g
 out={'status':'EXACT_REMAINING_K_CURVE_POSITIVE_MAIN_P_IDENTITY_ALL56_ORIGINAL_COEFFICIENTS_BOTH_FIELD_LIMBS','base_square':r['base_square'],'positive_original_Q_times_six_variables':w['positive_original_Q_times_six_variables'],'all56_times2_original_field_limb_integer_coefficient_replays_exact_zero':True,'actual_final_weight_denominator_lcm':list(map(str,DW.coeffs())),'actual_reciprocal_denominator':list(map(str,DR.coeffs())),'exact_QQ_reciprocal_Bezout_gcd':list(map(str,g.coeffs())),'exact_QQ_reciprocal_Bezout_s':list(map(str,a.coeffs())),'exact_QQ_reciprocal_Bezout_t':list(map(str,b.coeffs())),'integerclearing_max_degree':md,'integerclearing_max_bits':mb,'integerclearing_max_terms':mt,'integer_products':products,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_K_curve_P_integer_identity.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'LCDdegree',DW.degree(),'reciprocalgcddegree',g.degree(),'degree/bits',md,mb,flush=True);return out


if __name__=='__main__':run()
