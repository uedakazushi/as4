from pathlib import Path
import sys,json,time
sys.path.insert(0,'code')
from curve_generic_reduced_sources import original_reduced_sources,NAMES
from univariate_rational_groebner import RationalUnivariateGroebner
from flint import fmpq_mpoly
start=time.monotonic();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_q_minus25_complete.json'));src=original_reduced_sources(Path.cwd(),inp);A=RationalUnivariateGroebner(NAMES);ls=Path('work/4353_reduced_generic_CAS.txt').read_text().splitlines();i=ls.index('REDUCED_GENERIC_CURVE_GENS=21');G=[fmpq_mpoly(s.rstrip(','),A.ctx)for s in ls[i+1:-1]];leading=[A.leading(g)for g in G]
for i,f in enumerate(src['generators']):assert A.reduce_zero(f,G,leading),i
Path('work/4357_fresh_reduced_generic.sing').write_text(src['CAS_source']);print('PASS_ALL31_FRESH_ORIGINAL_REDUCED_INPUTS_QQq',A.steps,time.monotonic()-start,flush=True)
