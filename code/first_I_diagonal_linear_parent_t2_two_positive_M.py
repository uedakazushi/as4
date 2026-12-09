"""All-n closed t2=2 positivebetaPM identity;every n coefficient exact.

QQ[t]/(t2-2) fieldweights and actualPf timeslinearphases/n powers.
Discoveryindicesonly;freshconstantQQsolveandnativefullcoefficientreplay.
Native24000/40000bit/100kterms/1mproducts;2m cells;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_t2_two_reduced_source.json'));g=archive('research_inputs/first_I_diagonal_linear_parent_t2_two_positive_M_actual_indices.json.gz');z=fmpq_poly([]);tt=fmpq_poly([0,1]);phi=tt*tt-2;ctx=fmpq_mpoly_ctx.get(('n','t'));zero=ctx.constant(0)
 def dec(row):
  out={}
  for m,co in row:
   for a,b,c in co:key=(tuple(m),a);out[key]=out.get(key,z)+fmpq_poly([0]*b+[fmpq(c)])
  return out
 rows=list(map(dec,s['actual_closed_unit_normalized_Pf']));target=dec(s['actual_closed_beta_times_P_M']);variables=[g['actual_Pf_phase_and_nshift_variables'][i]for i in g['source_square_variable_indices']];equations=[(tuple(m),a)for m,a in g['source_square_coefficient_equations']];rank=len(variables);N=2*rank;assert rank==len(equations)and N*N<=2000000;assert g['individual_target_positive_selectors'][0]['annihilator']['coefficients']==[1]
 def coef(i,k,shift,m,a):
  mm=list(m);mm[k]-=1
  return rows[i].get((tuple(mm),a-shift),z)if mm[k]>=0 and a>=shift else z
 A=fmpq_mat([[(coef(i,k,shift,m,a)*tt**power%phi)[component]for i,k,shift in variables for power in range(2)]for m,a in equations for component in range(2)]);B=fmpq_mat([[target.get((m,a),z)[component]]for m,a in equations for component in range(2)]);print('GENERAL_LINEAR_CLOSED_BETA_PM_CONSTANTQQ_SYSTEM',N,'cells',N*N,'seconds',time.monotonic()-st,flush=True);X=A.solve(B,algorithm='dixon');weights={};bits=0
 for j,(i,k,shift)in enumerate(variables):
  for power in range(2):
   c=X[2*j+power,0];bits=max(bits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert bits<=40000
   if c:weights.setdefault((i,k),{})[(shift,power)]=c
 nativeF=[{tuple(m):ctx.from_dict({(a,b):fmpq(c)for a,b,c in co})for m,co in row}for row in s['actual_closed_unit_normalized_Pf']];nativeTarget={tuple(m):ctx.from_dict({(a,b):fmpq(c)for a,b,c in co})for m,co in s['actual_closed_beta_times_P_M']};products=0;maxdegree=[0,0];maxbits=bits
 def reduce(c):
  nonlocal maxbits
  for j,d in enumerate(c.degrees()):maxdegree[j]=max(maxdegree[j],int(d));assert d<=24000
  dd={}
  for(a,b),v in c.to_dict().items():key=(a,b%2);dd[key]=dd.get(key,fmpq(0))+v*2**(b//2)
  out=ctx.from_dict(dd);assert len(out)<=100000
  for v in out.to_dict().values():maxbits=max(maxbits,abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length())
  assert maxbits<=40000;return out
 replay={}
 for(i,k),co in weights.items():
  W=ctx.from_dict(co)
  for m,c in nativeF[i].items():
   products+=1;assert products<=1000000;mm=list(m);mm[k]+=1;mm=tuple(mm);replay[mm]=reduce(replay.get(mm,zero)+reduce(W*c))
 cols=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),5)];assert all(replay.get(m,zero)==nativeTarget.get(m,zero)for m in cols);out={'status':'EXACT_ALL_N_RATIONAL_PARENT_CLOSED_T2_TWO_POSITIVE_BETA_PM_IDENTITY','identity':'primitivebeta*unitnormalizedP*M=sum W_ik(n,t)*z_k*unitnormalizedactualPf_i modulo t2-2;NO additional n annihilator','coefficient_field':'QQ[t]/(t^2-2),keep ALL n coefficients;both geometric t roots','actual_positive_weights':[[i,k,[[int(a),int(b),str(v)]for(a,b),v in sorted(co.items())]]for(i,k),co in sorted(weights.items())],'all462_phase_and_all_n_and_both_field_coefficients_replayed_exact':True,'constant_QQ_dimension':N,'constant_QQ_matrix_cells':N*N,'native_products':products,'native_max_parameter_degrees_before_reduction':maxdegree,'native_max_coefficient_bit_length':maxbits,'no_extra_closed_n_values_excluded':True,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/first_I_diagonal_linear_parent_t2_two_positive_M.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'products',products,'degrees',maxdegree,'bits',maxbits,'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
