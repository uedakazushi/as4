from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly,fmpq_mat
sys.path.insert(0,'code')
from diagonal_quadratic_coefficient_orbit_maps import verify_quadratic_coefficient_orbit_maps
reports=[];lengths=[]
for rec in json.load(open('work/4671_quadratic_coefficient_reduced_coordinates.json')):
 label=rec['label'];literal=json.loads(gzip.decompress(Path('work/4667_'+label+'_chart0/finite_algebra_literal.json.gz').read_bytes()));M=[fmpq_mat([[fmpq(c) for c in row] for row in mat]) for mat in [literal['n_scalar_matrix']]+literal['multiplication_matrices']];E=fmpq_mat([[fmpq(c) for c in row] for row in literal['Punit_idempotent']]);L=rec['separating_shift']*E
 for c,B in zip(rec['separating_weights_n_and_W8'],M):L=L+c*(E*B)
 cp=L.charpoly();zero=next(j for j,c in enumerate(cp.coeffs()) if c);factor=cp//fmpq_poly([0,1])**zero;co,fs=factor.factor();spectrum=[];sf=fmpq_poly([1]);doubled=fmpq_poly([1])
 for f,e in fs:
  spectrum.extend([int(e)]*int(f.degree()));sf=sf*(f/f.leading_coefficient())
  if e==2:doubled=doubled*(f/f.leading_coefficient())
 assert list(map(str,sf.coeffs()))==rec['squarefree_polynomial'];expected=[1]*16+[2]*4 if label=='fzero_quadratic' else [1]*24;assert sorted(spectrum)==expected;lengths.append({'label':label,'joint_geometric_local_lengths':sorted(spectrum),'QQ_factors':[{'coefficients':list(map(str,f.coeffs())),'degree':int(f.degree()),'local_length':int(e)} for f,e in fs],'double_point_polynomial':list(map(str,doubled.coeffs()))});Path('work/4676_quadratic_coefficient_local_lengths.json').write_text(json.dumps(lengths,indent=2)+'\n')
 r=verify_quadratic_coefficient_orbit_maps(Path.cwd(),rec,literal)
 if label=='fzero_quadratic':
  G=fmpq_poly([fmpq(c) for c in rec['squarefree_polynomial']]);gm=fmpq_poly([fmpq(c) for c in r['g_map']]);assert G.gcd(gm-fmpq_poly([0,1]))==doubled
 reports.append(r);Path('work/4676_quadratic_coefficient_orbit_maps.json').write_text(json.dumps(reports,indent=2)+'\n')
