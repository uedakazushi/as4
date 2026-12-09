from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,fmpz_mpoly
st=time.monotonic();r=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_finite_necessity_exceptions.json'));pc=fmpq_mpoly_ctx.get(('x','y'));H=fmpq_mpoly(r['plane_factor_H'],pc);d={};minimum=min((int(a)-int(b))//3 for a,b in H.to_dict())
for (a,b),c in H.to_dict().items():assert (a-b)%3==0;d[(int(b),(int(a)-int(b))//3-minimum)]=c
ic=fmpq_mpoly_ctx.get(('s','q'));s,q=ic.gens();A=ic.from_dict(d);mind=min(int(a) for a,b in d);A=A//s**mind;degree=int(A.degrees()[1]);B=ic.from_dict({(int(a)+3*int(b),degree-int(b)):c for (a,b),c in A.to_dict().items()});g=min(int(a) for a,b in B.to_dict())
B=B//s**g;assert A.gcd(B).is_constant();print('INVARIANT_PAIR_DEGREES',list(map(int,A.degrees())),list(map(int,B.degrees())),len(A),len(B),time.monotonic()-st,flush=True);report={'status':'PREPARED_INVARIANT_FINITE_H_REFLECTION_INTERSECTION','invariants':'s=xy,q=x^3','q_laurent_minimum':minimum,'s_removed':mind,'H_invariant':str(A),'H_reflected_invariant':str(B),'seconds':time.monotonic()-st};Path('work/4783_tzero_exception_invariant_pair.json').write_text(json.dumps(report,indent=2)+'\n');print([a for a in dir(A) if 'result' in a or 'elimin' in a],flush=True)
