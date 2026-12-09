"""Positive original-Q cubic S-pairs; no generic parameter inversion."""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_C_zero_k_zero_beta_quadric_frame.json'));assert x['rank']==8;mons=list(map(tuple,x['actual_phase2_monomials']));Q=[{m:a.decode(v)for m,v in zip(mons,row)if v['real']}for row in x['actual_necessary_monic_quadrics']];W=[[a.decode(v)for v in row]for row in x['actual_positive_monic_from_original15Q_weights']];leads=[max(q)for q in Q];assert all(q[m]==o for q,m in zip(Q,leads));b3=(0,0,0,3)
 def add(A,B,c=o):
  A=dict(A)
  for m,v in B.items():A[m]=a.add(A.get(m,z),a.mul(c,v))
  return{m:v for m,v in A.items()if v[0]}
 def shift(A,m,c=o):return{tuple(i+j for i,j in zip(q,m)):a.mul(v,c)for q,v in A.items()if v[0]and c[0]}
 records=[]
 for i,j in itertools.combinations(range(8),2):
  lcm=tuple(max(v,w)for v,w in zip(leads[i],leads[j]))
  if sum(lcm)!=3:continue
  di=tuple(v-w for v,w in zip(lcm,leads[i]));dj=tuple(v-w for v,w in zip(lcm,leads[j]));R=add(shift(Q[i],di),shift(Q[j],dj),a.neg(o));V=[add({di:v}if v[0]else{},{dj:w}if w[0]else{},a.neg(o))for v,w in zip(W[i],W[j])];steps=0
  while True:
   choices=[(m,k)for m in R for k,lm in enumerate(leads)if all(v>=w for v,w in zip(m,lm))]
   if not choices:break
   m=max(m for m,k in choices);k=next(k for mm,k in choices if mm==m);dd=tuple(v-w for v,w in zip(m,leads[k]));factor=R[m];R=add(R,shift(Q[k],dd,factor),a.neg(o));V=[add(v,{dd:a.mul(factor,w)}if w[0]else{},a.neg(o))for v,w in zip(V,W[k])];steps+=1;assert steps<100
  assert not R or list(R)==[b3],(i,j,R);c=R.get(b3,z)
  if c[0]:
   print('C0_K0_CUBIC_SPAIR',i,j,'coefficient',str(c[0].factor())[:300],flush=True);records.append({'pair':[i,j],'coefficient':a.encode(c),'actual_original15Q_linear_weights':[[[list(m),a.encode(v)]for m,v in sorted(row.items())]for row in V]})
 # Independent native multiplication against all original Q3 coefficients.
 original=[{m:a.decode(v)for m,v in zip(mons,row)if v['real']}for row in x['actual_original15Q_on_beta_coordinates']]
 for rec in records:
  actual={}
  for row,q in zip(rec['actual_original15Q_linear_weights'],original):
   for m,v in row:actual=add(actual,shift(q,tuple(m),a.decode(v)))
  assert actual=={b3:a.decode(rec['coefficient'])},('ALL20_ORIGINAL_CUBIC_COEFFICIENTS',rec['pair'])
 out={'status':'EXACT_C0_K0_POSITIVE_ORIGINAL_Q_CUBIC_SPAIR_CONTENTS','records':records,'all_original20_phase_and_parameter_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_C_zero_k_zero_beta_cubic_Spairs.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_K0_CUBIC_SPAIRS',len(records),a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
