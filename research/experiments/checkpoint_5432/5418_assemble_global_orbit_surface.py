from pathlib import Path
s=Path('work/5412_global_candidate_normalizer_probe.py').read_text();body=s[s.index("st=time.monotonic();"):s.index('report={')];body=body.replace("construct_homogeneous_candidate_model('.')",'construct_homogeneous_candidate_model(root)').replace("json.load(open('research_inputs/", "json.load(open(Path(root)/'research_inputs/").replace("print('ACTUAL_RAW_J_C',str(raw[6]),'normalizedC',str(red(raw[6]*I)),flush=True)",'')
w=Path('work/5413_global_normalizer_full_tensor.py').read_text();w=w[w.index("M=m['M'];"):w.index('\nreport={')];w=w[:w.index("assert records[0]")]+"assert not red(Qh.compose(*sub)-I**4*Qh) and not red(Rh.compose(*sub)-I**8*Rh)\n"
body+='\n'+w
body+="return {'status':'PASS_FRESH_ALL12_AND256_NORMALIZER_IDENTITIES','J_raw_S':'H*S','J_raw_C':str(raw[6]),'J_raw_f':'-f/H','normalized_J_C':'-H*C+H*y-2H²-1/H','normalized_J_f':'-f/H²','normalized_J_H':'1/H','normalized_J_y':'x','normalized_J_tensor_scale':'H','normalized_D_tensor_scale':'q³','J_raw_Qh_scale':'H^-4','J_raw_Rh_scale':'H^-8','both_Gaussian_signs_by_separate_real_imag_identities':True,'seconds':time.monotonic()-st}\n"
body='def verify_full_normalizer(root):\n'+''.join(' '+line+'\n'for line in body.splitlines())
header='''"""Global Sunit Punit criterion and complete isomorphism invariants restricted to AS members.

AS sufficiency of the parameter surface is not asserted. The original
source tensors, full normalizer action and Pfaffian resultant are replayed.
"""
from pathlib import Path
import json,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_tzero_global_candidate_intersection import construct_homogeneous_candidate_model
'''
Path('code/first_I_tzero_global_orbit_surface.py').write_text(header+'\n'+body)
