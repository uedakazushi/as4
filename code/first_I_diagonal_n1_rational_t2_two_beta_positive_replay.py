"""Fresh native replay of beta in (original15Q,165Pf,rP-1).

Coefficient field QQ[a]/(a4+1); all embeddings, t=a-a3,xi=a+a3.
Candidate weights are immutable input,not trusted backend zero output.
Each coefficient product is a bounded QQ[a] native polynomial product;
degree24000/40000bit/100kterms/1m products,120s/600s/2GiB.
"""
import gzip,json,resource,signal,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive

WEIGHTS='research_inputs/first_I_diagonal_n1_rational_t2_two_original_beta_positive_weights.json.gz'

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_rational_t2_two_numberfield_ideal_source.json'));w=archive(WEIGHTS);z=fmpq_poly([]);a=fmpq_poly([0,1]);phi=a**4+1;products=0;maxbits=0;maxadegree=0;maxterms=0
 def bound(c):
  nonlocal maxbits,maxadegree
  maxadegree=max(maxadegree,c.degree());assert c.degree()<=24000 and len(c.coeffs())<=100000
  for v in c.coeffs():maxbits=max(maxbits,abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length())
  assert maxbits<=40000;return c
 def dec(row,rr=0):return{(rr,)+tuple(m):bound(fmpq_poly(list(map(fmpq,c)))%phi)for m,c in row}
 source=[dec(row)for row in s['actual_original15Q']+s['actual_Pf']];unit=dec(s['actual_P'],1);unit[(0,)*8]=fmpq_poly([-1]);source.append(unit);target=dec(s['actual_beta12_div_one_minus_i']);assert len(source)==181==len(w['weights']);result={};nonzero=0
 for index,(ww,row)in enumerate(zip(w['weights'],source)):
  weights={tuple(m):bound(fmpq_poly(list(map(fmpq,c)))%phi)for m,c in ww};nonzero+=bool(weights)
  for m,c in weights.items():
   for n,d in row.items():
    products+=1;assert products<=1000000;mm=tuple(a+b for a,b in zip(m,n));v=bound(c*d)%phi;result[mm]=bound(result.get(mm,z)+v);maxterms=max(maxterms,len(result));assert maxterms<=100000
  if index%30==29:print('CLOSED_BETA_NATIVE_REPLAY',index+1,'of181','products',products,'terms',len(result),'seconds',time.monotonic()-st,flush=True)
  assert time.monotonic()-st<600
 result={m:c for m,c in result.items()if c};assert result==target,'actual positive beta identity coefficient mismatch'
 out={'status':'EXACT_ORIGINAL_T2_TWO_PUNIT_SOURCE_HAS_ZERO_NIL_PLUS_PAIRING','identity':'beta12/(1-i) = sum W_Q*original_Q + sum W_Pf*actual_original_8Pf + W_unit*(r*actual_P-1)','coefficient_field':'QQ[a]/(a^4+1),t=a-a^3,xi=a+a^3;all four characteristiczero embeddings','actual_beta':s['actual_beta12_div_one_minus_i'],'all_original_source_coefficients_remultiplied_and_reduced_exact':True,'source_count':181,'nonzero_weight_count':nonzero,'native_products':products,'native_max_a_polynomial_degree_before_reduction':maxadegree,'native_max_coefficient_bit_length':maxbits,'native_max_accumulator_terms':maxterms,'candidate_backend_internal_product_count':'Uninstrumented;not used as proof. Fresh native coefficient replay is the evidence.','seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_rational_t2_two_beta_positive_replay.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'products',products,'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
