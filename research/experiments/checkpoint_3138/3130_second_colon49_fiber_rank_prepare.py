from pathlib import Path
p=Path('work/3117_all472_generic_fiber_rank.py').read_text();needle='from flint import nmod_mat\n';new="""from flint import nmod_mat
import gzip,pickle
from importlib import import_module
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary');C49=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['basis_count']):
  rec,x,e,loc=pickle.load(st);C49.append(codec.unpack_polynomial(rec,ctx))
assert len(C49)==49
selection=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());Q13=[fmpq_mpoly(extra['nonzero_chart_equations'][r['equation_index']]['divided_equation'],ctx)for r in selection['selected']];assert len(Q13)==13
sources=[p for ix,p in nn['sources']]+[C*g[j]for C in C49 for j in range(12)]+Q13;assert len(sources)==1096
""";assert p.count(needle)==1;p=p.replace(needle,new).replace('3117_all472_generic_fiber_rank','3130_second_colon49_generic_fiber_rank');Path('work/3130_second_colon49_generic_fiber_rank.py').write_text(p)
