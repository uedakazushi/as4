from pathlib import Path
import sys,json
sys.path.insert(0,str(Path('code').resolve()))
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_resonant_Szero_V11zero_exclusion import sources_from_original,rational_unit_multiple
ctx=fmpq_mpoly_ctx.get(('z','A','B','C','D','f','j','p','x','y'));fresh,P=sources_from_original(Path('.'),ctx)
lines=Path('work/5151_Szero_V11zero_Gamma_satP.in').read_text().splitlines();I=[fmpq_mpoly(s.strip(),ctx)for s in'\n'.join(lines[2:]).split(',')]
assert len(I)==32;scalars=[rational_unit_multiple(a,b)for a,b in zip(I[:31],fresh)];scaleP=rational_unit_multiple(I[31],P)
print('PASS_FRESH_ALL31_ORIGINAL_SOURCE_BINDINGS_AND_P',[str(q)for q in scalars],str(scaleP),flush=True)
