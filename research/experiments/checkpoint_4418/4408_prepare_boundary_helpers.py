from pathlib import Path
s=Path('work/4400_export_small_boundary.py').read_text();start=s.index('st=time.monotonic()');body=s[start:];body=body.replace("st=time.monotonic();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_linear_necessity.json'));data=fresh_mu3_curve_sources(Path.cwd(),inp);", "st=time.monotonic();data=fresh_mu3_curve_sources(ROOT,inp);")
body=body.replace("p=Path('work/4400_small_boundary_M4.bin')","p=Path(output)")
end=body.index("meta={'status':");body=body[:end]+body[end:].split(";Path('work/4400_small_boundary_M4.json')")[0]+"\nreturn meta\n"
header='''"""Original curve M4 boundary after the globally necessary two linear equations."""
from pathlib import Path
import json,itertools,functools,struct,math,hashlib,time
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
from flint import fmpq,fmpq_mpoly_ctx

def export_polynomial_boundary_M4(ROOT,inp,output):
 parent=json.loads((ROOT/'research_inputs'/(Path(inp['split_verifier']).stem.removeprefix('verify_')+'.json')).read_text())
 for key in ['family_input','quadric_input']:
  assert parent[key]==inp[key] and hashlib.sha256((ROOT/parent[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
'''
Path('code/curve_polynomial_boundary_M4.py').write_text(header+'\n'.join(' '+line for line in body.splitlines())+'\n')
s=Path('work/4402_small_boundary_polynomial_probe.py').read_text();body=s[s.index("f=io.BytesIO"):s.index('p=1000000007')];body=body.replace("Path('work/4400_small_boundary_M4.bin')","Path(path)").replace(' and ns==810 and nt==6','');body=body.replace("q=fmpq_poly([0,1]);D=q*(q+1)*(q+25)*(9*q+1)*(4*q+1);cols=[];scales=[]","cols=[];scales=[]")
header='''"""Normalize a univariate integer M4 matrix only by units supported on D."""
from pathlib import Path
import io,struct,math
from flint import fmpq_poly

def normalize_localized_M4(path,D):
'''
Path('code/univariate_M4_literal_normalization.py').write_text(header+'\n'.join(' '+line for line in body.splitlines())+'\n return ns,nt,cols,scales\n')
