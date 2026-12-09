import sys,json,gzip
from pathlib import Path
import sympy as s
sys.path.insert(0,str(Path.cwd()/'code'))
from scalar_quarter_twelve_pfaffian_model import build_model
R,variables,initial,units,grades=build_model();full_raw=json.loads(gzip.decompress(Path('work/657_certified_stage1_basis.json.gz').read_bytes()));full=[R.from_dict({tuple(mon):R.domain.from_sympy(s.Rational(co))for mon,co in pp})for pp in full_raw];lookup={tuple(pp.terms()):j for j,pp in enumerate(full)};out={};root=Path('research_inputs/scalar_quarter_twelve_rowspaces');manifest=json.loads((root/'manifest.json').read_text())
for name in manifest['stages'][1]['blocks']:
 data=json.loads(gzip.decompress((root/name).read_bytes()));mons=[tuple(mon)for mon in data['monomials']]
 for entries in data['rref_rows']:
  divisor=tuple(min(mons[k][j]for k,co in entries)if j in units else 0 for j in range(15));degree=max(sum(mons[k])for k,co in entries)-sum(divisor)
  if degree<=4:
   pp=R.from_dict({tuple(a-b for a,b in zip(mons[k],divisor)):R.domain.from_sympy(s.Rational(co))for k,co in entries});key=tuple(pp.terms());assert key in lookup;out[key]=pp
basis=list(out.values());selection=[lookup[tuple(pp.terms())]for pp in basis];assert len(set(selection))==len(selection);counts={};cubecharges={}
for pp in basis:
 degree=max(map(sum,pp));counts[degree]=counts.get(degree,0)+1
 if degree==3:
  charge={sum(a*b for a,b in zip(mon,grades))%4 for mon in pp};assert len(charge)==1;c=next(iter(charge));cubecharges[c]=cubecharges.get(c,0)+1
Path('work/659_stage2_parent_selection.json').write_text(json.dumps({'select_inputs':selection,'parent_verified_basis_size':len(full),'new_basis_size':len(basis),'degrees':counts,'cubic_charges':cubecharges},indent=2)+'\n');Path('work/659_stage2_input_basis.json.gz').write_bytes(gzip.compress(json.dumps([[(list(mon),str(co))for mon,co in pp.terms()]for pp in basis]).encode(),compresslevel=9));print('NEW_PARENT',len(basis),counts,cubecharges,flush=True)
