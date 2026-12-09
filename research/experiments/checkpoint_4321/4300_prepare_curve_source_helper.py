from pathlib import Path
s=Path('work/4236_xy_one_mu3_invariant_CAS.py').read_text();a=s.index('a=[0,1,1,2');b=s.index('for name,chart');body=s[a:b];ret="return {'base':base,'source':source,'P':P,'C_coefficients':coefs,'quadric_coefficients':qmetadata,'free_x_weights':af,'C_row_x_weights':rr}\n";head='''from pathlib import Path
import json,itertools,functools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly

def fresh_mu3_curve_sources(ROOT,inp):
 source=ROOT/inp['split_verifier'];s=source.read_text();s=s[:s.index("p=inp['prime']")];ns={'__file__':str(source.resolve())};exec(compile(s,'fresh_global_split_prefix_only','exec'),ns)
 D,Qd,pc,B,free=[ns[k]for k in ['D','Qd','pc','B','free']]
''';Path('code/formI_mu3_curve_QQ_sources.py').write_text(head+''.join(' '+l+'\n'for l in(body+ret).splitlines()))
