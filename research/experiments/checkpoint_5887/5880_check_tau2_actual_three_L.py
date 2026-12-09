import json,itertools,sys
from pathlib import Path
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from exact_number_field_polynomial import NumberFieldPolynomial
f=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));d=json.load(open('work/5831_minusone_tau2_six_candidate_RUR.json'));mod=fmpq_poly([1,0,0,0,1]);xi=fmpq_poly([0,1]);ii=xi*xi;T=(xi-xi**3)%mod;one=fmpq_poly([1]);zero=fmpq_poly([]);weights=[0,1,0,1,1,0,1,0,1,0,0,1];pc=fmpq_mpoly_ctx.get(('x','y','t'))
for sg in[1,-1]:
 kap=one+sg*ii;Z=[]
 for cs in d['top12_polynomials']:
  v=zero
  for c in reversed(cs):v=(v*kap+fmpq(c))%mod
  Z.append(v)
 V=[v*T**b%mod for v,b in zip(Z,weights)];L=[]
 for row in f['linear_rows']:
  out=zero
  for j,text in enumerate(row):
   co=zero
   for ex,c in fmpq_mpoly(text,pc).to_dict().items():co=(co+c*(-1)**int(ex[0]+ex[1])*T**int(ex[2]))%mod
   out=(out+co*V[j])%mod
  L.append(out)
 print('ACTUAL_MINUSONE_TAU2_EXTRA_THREE_L',sg,list(map(str,L)),flush=True)
