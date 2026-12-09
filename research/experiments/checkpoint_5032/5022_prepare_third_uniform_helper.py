from pathlib import Path
import json,gzip
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul'
source=Path('work/4999_third_component_elliptic_preparation.py').read_text();a=source.index('st=time.monotonic();hs=');b=source.index('def encode(v):',a);body=source[a:b];body=body.replace("verify_full_models(Path.cwd())","verify_full_models(root)").replace("family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","family=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())");body+='return {\'B\':BU,\'K\':KU,\'E\':EU,\'F\':F,\'W\':W,\'R\':R,\'model_seconds\':time.monotonic()-st}\n'
header='''"""Fresh third candidate, invariant descent and normalized elliptic radicand."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_full_candidates import verify_full_models
'''
Path('code/first_I_resonant_third_rational_model.py').write_text(header+'\ndef construct_third_model(root):\n'+''.join(' '+line+'\n'for line in body.splitlines()))
kd=json.load(open('work/5018_third_component_degree2_filtration_verified.json'));pd=json.load(open('work/5013_third_point_exact_source_verified.json'));d=json.load(open('work/4999_third_component_elliptic_exact_u_model.json'));witness=json.load(open('work/5020_third_component_full_norm_rank_witnesses_verified.json'))
literals={'s_square':d['s_square'],'f_square':d['f_square'],'aux_square':pd['aux_square'],'four_cycle_points':pd['points'],'fixed_left_kernels':kd['fixed_left_kernels'],'pair_left_kernels':kd['pair_left_kernels'],'complete32_embedding_positive_witnesses':witness}
with gzip.GzipFile('research_inputs/'+slug+'_literals.json.gz','wb',mtime=0)as f:f.write((json.dumps(literals,separators=(',',':'))+'\n').encode())
print('PREPARED_FRESH_SOURCE_AND_COMPRESSED_EXACT_LITERALS',Path('research_inputs/'+slug+'_literals.json.gz').stat().st_size)
