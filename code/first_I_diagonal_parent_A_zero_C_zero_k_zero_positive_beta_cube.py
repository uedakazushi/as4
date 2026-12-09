"""ALLclosed beta^3 identity; remove all mixed n/u poles by an explicit Bezout.
The two genuine cubic S-pairs alone generate beta^3 over the working ring.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;n,u,C,k=a.C.gens();x=json.load(open(ROOT/'work/parent_A_zero_C_zero_k_zero_beta_cubic_Spairs.json'));frame=json.load(open(ROOT/'work/parent_A_zero_C_zero_k_zero_beta_quadric_frame.json'));records=[next(r for r in x['records']if r['pair']==pair)for pair in([0,1],[0,3])];coeffs=[a.decode(r['coefficient'])for r in records];polys=[];scales=[]
 for c in coeffs:
  p=c[0];U=a.o
  for f in a.units:
   while not p.is_constant()and not p%f:p=p//f;U=a.pmul(U,f)
  lc=p.leading_coefficient();p=p/lc;U=U*lc;w=a.norm(c[1],U);a.unit(w[0]);a.unit(w[1]);assert a.mul(c,w)==a.poly(p);polys.append(p);scales.append(w)
 p0,p1=polys;delta=(p0-p1)//(n-2);assert a.pmul(delta,n-2)==p0-p1;a.unit(delta);R=4*(u*u+1)**2;quotient=(p0-R)//(n-2);assert a.pmul(quotient,n-2)+R==p0;a.unit(R)
 v=a.norm(quotient,delta);w0=a.mul(a.sub(o,v),a.inv(a.poly(R)));w1=a.mul(v,a.inv(a.poly(R)));weights=[a.mul(w,c)for w,c in zip((w0,w1),scales)];assert a.total(a.mul(w,c)for w,c in zip(weights,coeffs))==o
 final=[{}for _ in range(15)]
 for w,rec in zip(weights,records):
  for row,V in zip(rec['actual_original15Q_linear_weights'],final):
   for m,c in row:m=tuple(m);V[m]=a.add(V.get(m,z),a.mul(w,a.decode(c)))
 final=[{m:c for m,c in row.items()if c[0]}for row in final]
 for row in final:
  for c in row.values():a.unit(c[1])
 mons=list(map(tuple,frame['actual_phase2_monomials']));original=[{m:a.decode(v)for m,v in zip(mons,row)if v['real']}for row in frame['actual_original15Q_on_beta_coordinates']];actual={}
 for W,Q in zip(final,original):
  for m,w in W.items():
   for p,c in Q.items():at=tuple(i+j for i,j in zip(m,p));actual[at]=a.add(actual.get(at,z),a.mul(w,c))
 actual={m:c for m,c in actual.items()if c[0]};assert actual=={(0,0,0,3):o},'ALL20_PHASE_AND_ALL_PARAMETER_COEFFICIENTS_OF_BETA_CUBE'
 out={'status':'ALL_CLOSED_C0_K0_ACTUAL_BETA_CUBE_POSITIVE_IN_ORIGINAL15Q_WITH_ONLY_WORKINGUNIT_DENOMINATORS','actual_selected_Spair_pairs':[[0,1],[0,3]],'actual_selected_Spair_coefficients':list(map(a.encode,coeffs)),'actual_Spair_coefficient_primitive_polynomials':[a.encode(a.poly(p))for p in polys],'actual_unit_primitive_scales':list(map(a.encode,scales)),'actual_difference_divided_by_n_minus2_unit':a.encode(a.poly(delta)),'actual_common_value_at_n2_workingunit':a.encode(a.poly(R)),'actual_polynomial_division_quotient':a.encode(a.poly(quotient)),'actual_Bezout_weights_on_Spair_coefficients':list(map(a.encode,weights)),'actual_final_original15Q_linear_positive_beta_cube_weights':[[[list(m),a.encode(v)]for m,v in sorted(row.items())]for row in final],'all20_original_phase_and_all_parameter_coefficients_exact':True,'all_final_denominators_are_declared_workingunits':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_C_zero_k_zero_positive_beta_cube.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL_CLOSED_C0_K0_POSITIVE_BETA_CUBE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
