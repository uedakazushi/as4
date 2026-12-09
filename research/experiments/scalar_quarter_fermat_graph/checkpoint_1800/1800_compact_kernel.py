import sys,json,hashlib
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from pathlib import Path
name=sys.argv[1];formal=Path('certificates/scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json');rec=next(r for r in json.loads(formal.read_text())['families'] if r['name']==name);mapping={'two_mixed_open':'twoABC_open','three_mixed':'threeABC','two_mixed_boundary':'twoABC_boundary'};compact=json.load(open('work/1759_'+mapping[name]+'_kernel.json'));params=s.symbols(' '.join(rec['parameters']),real=True,seq=True);loc=dict(zip(rec['parameters'],params));K=s.QQ.frac_field(*params)
def matrix(data):return DomainMatrix.from_Matrix(s.Matrix([[s.sympify(x,locals=loc) for x in row] for row in data])).convert_to(K).to_sparse()
U=matrix(rec['kernel']);V=matrix(compact['kernel']);assert U.matmul(V.extract(rec['free_rows'],range(9)))==V
assert V.extract(compact['free'],range(9)).to_Matrix()==s.eye(9)
allowed={j for j,p in enumerate(params) if str(p) in rec['inverted_parameters']}
for row in V.to_list():
 for co in row:
  assert len(co.denom)==1 and all(not e or j in allowed for j,e in enumerate(next(iter(co.denom))))
out=dict(rec);out['kernel']=compact['kernel'];out['free_rows']=compact['free'];out['allowed_unit_parameters']=rec['inverted_parameters'];out['scope']='Complete kernel coordinate change,all allowed parameter values,verified from uniform unit-pivot basis;no AS/rank-six assertion.';out['uniform_certificate_sha256']=hashlib.sha256(formal.read_bytes()).hexdigest();Path('work/1800_'+name+'_compact_unit_data.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS uniform complete compact basis',name,flush=True)
# Native all-parameter SS sparsity probe only.
prefix=Path('work/1791_native_PSS_residue_fast.py').read_text().split('P=pf(tuple(range(6)))',1)[0];prefix=prefix.replace(';params=s.symbols',";rec=json.load(open('work/1800_'+name+'_compact_unit_data.json'));params=s.symbols");exec(prefix)
P=pf(tuple(range(6)));print('COMPACT SS',name,'w_monomials',len({m[:9] for m in P.to_dict()}),'total_terms',len(P),'den_clear',den_clear,flush=True)
