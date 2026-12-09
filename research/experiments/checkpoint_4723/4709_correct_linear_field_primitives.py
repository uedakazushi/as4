from pathlib import Path
import shutil
for name in ['finite_filtration','orbit_maps']:
 p=Path('work/4707_'+name+'.py');shutil.copy2(p,Path('work/4709_initial_'+name+'.py'));log=Path('work/4707_'+name+'.txt')
 if log.exists():shutil.copy2(log,'work/4709_initial_'+name+'.txt')
 s=p.read_text();idx=s.index('\ndef run(') if name=='finite_filtration' else s.index('st=time.monotonic()');s=s[:idx]+"\nfrom exact_gaussian_closed_primitive import simplify\n"+s[idx:];p.write_text(s)
Path('work/4709_degree_one_field_failure_explained.txt').write_text('Four n=-3/2 Gaussian factors are linear. The old primitive helper tried to vectorize unreduced T, violating degree<1. New child exact_gaussian_closed_primitive reduces T before the full QQ Krylov basis. Parent pinned helper is unchanged. Higher three fields had passed; no AS claim for failed four fields until fresh replay.\n')
