from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly
import json,time,hashlib,sympy as S
start=time.monotonic();r=json.load(open('work/7818_frozen_generic_L_denominator_S21_division.json'));text=r['records'][0]['remaining_denominator']
ctx=fmpq_mpoly_ctx.get(('k','tau'));D=fmpq_mpoly(text,ctx);degree=int(D.degrees()[0]);ref=ctx.from_dict({(degree-int(a),int(b)):q for(a,b),q in D.to_dict().items()})
other=fmpq_mpoly(r['records'][1]['remaining_denominator'],ctx)
same_up_to_QQ_scalar=D/next(iter(D.to_dict().values()))==other/next(iter(other.to_dict().values()))
assert ref and ctx.from_dict({(degree-int(a),int(b)):q for(a,b),q in ref.to_dict().items()})==D
G=D.gcd(ref);assert D%G==0 and ref%G==0
Path('work/8052_generic_denominator_reciprocal_gcd.json').write_text(json.dumps(dict(status='EXACT_RECIPROCAL_DENOMINATOR_GCD_DIAGNOSTIC_NOT_A_BEZOUT_COVER',D_terms=len(D),D_degrees=[int(a)for a in D.degrees()],D_literal_sha256=hashlib.sha256(text.encode()).hexdigest(),two_target_residual_denominators_same_up_to_QQ_scalar=same_up_to_QQ_scalar,reciprocal_definition='k^39 D(1/k,tau)',reflected_terms=len(ref),gcd_terms=len(G),gcd_degrees=[int(a)for a in G.degrees()],gcd_polynomial=str(G),both_exact_polynomial_divisions_checked=True,unit_ideal_or_original_target_necessity_proved=False,reflection_action_on_the_three_targets_still_to_be_checked=True,seconds=time.monotonic()-start),indent=2)+'\n')
print('RECIPROCAL_D_GCD',len(G),G.degrees(),time.monotonic()-start,flush=True)
