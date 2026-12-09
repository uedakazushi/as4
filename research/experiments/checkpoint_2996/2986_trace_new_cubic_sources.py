import json
from pathlib import Path
D=json.loads(Path('work/2983_iterated_cubic_extraction.json').read_text());Q=json.loads(Path('work/2972_functional_quartic_module.json').read_text());seen=set();S=set();zeroseen=set()
def basis(i):
 if i in seen:return
 seen.add(i);n=Q['basis_DAG'][i]
 if i<464:return
 if n['origin']=='source':S.add(n['source'])
 elif n['origin']=='pair_source_sum':S.update(n['sources'])
 else:raise ValueError(n['origin'])
 for j,c in n.get('reductions',[]):basis(j)
def zero(i):
 if i in zeroseen:return
 zeroseen.add(i);node=D['zero_basis_DAG'][i]
 for k in node.get('sources',[node.get('source')]):basis(k)
 for j,c in node['reductions']:zero(j)
for node in D['cubic_DAG']:
 basis(node['source'])
 for j,c in node['reductions']:zero(j)
out={'new_cubics':len(D['cubic_DAG']),'zero_basis_ancestors':len(zeroseen),'full_basis_ancestors':len(seen),'source700_leaves':sorted(S),'extra_quartics_needed':[k for k in sorted(S)if k>=687]};Path('work/2986_new_cubic_source_dependencies.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
