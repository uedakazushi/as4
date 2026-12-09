from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau'));one=ctx.constant(1);lines=[s.strip().rstrip(';')for s in Path('work/6008_unique_Pf_coefficients/coefficients.txt').read_text().splitlines()if s.strip()];assert len(lines)==39

def parse(s):
 if ')/('in s:
  a,b=s.split(')/(',1);assert a.startswith('(')and b.endswith(')');num,den=fmpq_mpoly(a[1:],ctx),fmpq_mpoly(b[:-1],ctx)
 else:num,den=fmpq_mpoly(s,ctx),one
 assert den;return num,den
fractions=[parse(s)for s in lines];a=json.load(open('work/5900_conditional_parameter_module.json'))['targets'][0];D0=fmpq_mpoly(a['denominator'],ctx)
for j,(num,den)in enumerate(fractions[33:]):assert not num*D0+den*fmpq_mpoly(a['linear_coefficients'][j+3],ctx),('EXACT_FLAG_COEFFICIENT_MISMATCH',j)
D=one
for num,den in fractions[:33]:D=D//D.gcd(den)*den
N=[num*(D//den)*D0 for num,den in fractions[:33]];ids=json.load(open('work/5896_conditional472_matrix.json'))['source_indices'];assert len(ids)==466 and all(j<675 for j in ids[:433])and all(675<=j<708 for j in ids[433:]);report={'status':'ALL39_RF_PROPOSALS_RETURNED_AND_LAST6_EXACTLY_MATCH_A0_NOT_MEMBERSHIP_PROOF','rational_functions':39,'exact_last6_flag_comparisons':6,'original_Pf_source_indices':ids[433:],'common_denominator':str(D),'cleared_Pf_numerators_for_PA0':list(map(str,N)),'common_denominator_degrees':list(map(int,D.degrees())),'common_denominator_terms':len(D),'maximum_cleared_numerator_degrees':[max(int(p.degrees()[j])for p in N if p)for j in range(2)],'remaining_obligation':'Prove commonD*PA0-sum33 clearedPfN_i*originalPhi_i belongs to ORIGINALQ15 times quadratics overQQ(k,tau); no Qmembership proof yet, so original A0 necessity remains open.','seconds':time.monotonic()-st};Path('work/6019_unique_Pf_proposal_exact_flag_audit.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Ddegrees',report['common_denominator_degrees'],'Dterms',len(D),'seconds',report['seconds'],flush=True)
