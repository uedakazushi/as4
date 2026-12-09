from pathlib import Path
import json,gzip,hashlib,struct,io,shutil
P='scalar_quarter_two_point_balanced_nondeg_';slug=P+'form_I_xy_one_all_closed_complete'
# Standalone native operations, no heuristic choices on verification.
shutil.copy2('work/4452_replay_unit_operations.cpp','code/native_curve_unit_operations.cpp')
s=Path('work/4439_exact_polynomial_minor.cpp').read_text();a=s.index('fmpz_mat_t B;fmpz_mat_init(B,n,n);');b=s.index('std::ofstream out(argv[2]);',a);s=s[:a]+s[b:];s=s.replace('PASS_EXACT_POLYNOMIAL_DETERMINANT_DEGREE_BOUND_AND_INTEGER_INTERPOLATION','PASS_EXACT_FLINT_FFLU_POLYNOMIAL_DETERMINANT').replace('<<bound+1<<",\\"coefficients','<<0<<",\\"coefficients').replace('fmpz_mat_clear(B);','');Path('code/native_curve_polynomial_minor.cpp').write_text(s)
# Reusable exact constant-matrix lower rank checks in the finite coefficient algebras.
s=Path('work/4455_fixed_algebraic_rank_cover.py').read_text();a=s.index('st=time.monotonic()');body=s[a:];body=body.replace("st=time.monotonic();factor_data=json.load(open('work/4446_common_bad_factors.json'));f=io.BytesIO(Path('work/4412_full_homogeneous_M4.bin').read_bytes());","st=time.monotonic();f=io.BytesIO(Path(matrix_path).read_bytes());")
a=body.index("Path('work/4455_fixed_algebraic_rank_cover.json')");body=body[:a]+"return {'status':'PASS_ALL_COMMON_BAD_FACTORS_EXACT_CHAR0_RANK_LOWER_BOUNDS_BY_CONSTANT_MINORS','records':records,'seconds':time.monotonic()-st}\n";imports='''"""Characteristic-zero lower ranks from regular representations and nonzero constant minors."""
from pathlib import Path
import io,struct,json,time,math,itertools
from flint import fmpq,fmpq_poly,nmod_poly,nmod_mat

def verify_finite_rank_cover(matrix_path,factor_data):
''';Path('code/curve_fixed_algebraic_rank_cover.py').write_text(imports+'\n'.join(' '+l for l in body.splitlines())+'\n')
ops=Path('research_inputs')/(slug+'_operations.txt');ops.write_text(Path('work/4451_recorded_initial_134_operations.txt').read_text()+Path('work/4454_recorded_remaining_29_operations.txt').read_text());assert sum(l.startswith('P ')for l in ops.read_text().splitlines())==163
metadata=json.load(open('work/4437_minor_candidates.json'));minors=[]
for case,path in [(0,'work/4437_minor_0.bin'),(1,'work/4437_minor_1.bin')]:
 f=io.BytesIO(Path(path).read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];assert [r32()for _ in range(4)]==[0x4153344B,0,39,0];cols=[]
 for j in range(39):
  key,n=r32(),r32();entries=[]
  for _ in range(n):
   row,nn=r64(),r32();ts=[]
   for _ in range(nn):
    e,ln=r32(),r32();ts.append([e,f.read(ln).decode()])
   entries.append([row,sorted(ts)])
  cols.append({'source_key':key,'entries':sorted(entries)})
 rec=metadata['minors'][case];assert [c['source_key']for c in cols]==rec['source_keys'];det=json.load(open('work/4442_minor_0_exact.json'if case==0 else'work/4443_minor_1_exact.json'));assert det['status']=='PASS_EXACT_POLYNOMIAL_DETERMINANT_DEGREE_BOUND_AND_INTEGER_INTERPOLATION'and det['integer_determinants_verified']==1497
 minors.append({'case':case,'columns':cols,'removed_scalar_polynomials':rec['removed_scalar_polynomials'],'determinant':det})
literal={'remaining_row_keys':metadata['original_rows'],'minors':minors};lp=Path('research_inputs')/(slug+'_minor_literals.json.gz');lp.write_bytes(gzip.compress((json.dumps(literal,indent=2)+'\n').encode(),mtime=0))
fp=Path('research_inputs')/(slug+'_fixed_factor_data.json');shutil.copy2('work/4446_common_bad_factors.json',fp)
old=json.load(open('research_inputs/'+P+'form_I_xy_one_all_closed_linear_necessity.json'));keys=['family_input','quadric_input','split_verifier','curve_source_helper','necessity_proof'];d={k:old[k]for k in keys}
extra={'full_M4_helper':'code/curve_polynomial_full_M4.py','projection_helper':'code/curve_quartic_quotient_projection.py','native_operations':'code/native_curve_unit_operations.cpp','native_minor':'code/native_curve_polynomial_minor.cpp','fixed_rank_helper':'code/curve_fixed_algebraic_rank_cover.py','operations':str(ops),'minor_literals':str(lp),'fixed_factor_data':str(fp),'allclosed_linear_proof':'research/proofs/'+(P+'form_I_xy_one_all_closed_linear_necessity').upper()+'.tex','constructed_closed_open_proof':'research/proofs/'+(P+'form_I_xy_one_minus9_quarter_constructed_AS').upper()+'.tex','constructed_closed_open_certificate':'certificates/'+P+'form_I_xy_one_minus9_quarter_constructed_AS_certificate.json'}
for key,suffix in [('one','q_one_complete'),('minusone','q_minus_one_empty'),('discriminant','discriminant_pair_complete'),('minus25','q_minus25_complete'),('reflected','all_closed_existence')]:
 extra[key+'_proof']='research/proofs/'+(P+'form_I_xy_one_'+suffix).upper()+'.tex';extra[key+'_certificate']='certificates/'+P+'form_I_xy_one_'+suffix+'_certificate.json'
d.update(extra);keys+=list(extra);d['pinned_paths']=keys
for k in keys:d[k+'_sha256']=hashlib.sha256(Path(d[k]).read_bytes()).hexdigest()
d.update(scope='All closed t=0,xy=1 original P-unit rank-six candidates: empty atq=-1; otherwise scheme length8, eight reduced KoszulAS points awayfromq²+34q+1=0 and six geometric KoszulAS points with lengths2,2,1,1,1,1 onthat pair. Full fixed-projection isomorphism and automorphism data inherited.',expected_full_binary_sha256=json.load(open('work/4432_fresh_full_projection.json'))['export']['binary_sha256'],expected_projected_binary_sha256=json.load(open('work/4432_fresh_full_projection.json'))['projection']['projected_binary_sha256'],basis_monomial_keys=json.load(open('work/4413_full_augmented_basis.json'))['basis_monomial_keys'],expected_unit_pivots=163,expected_Euclidean_operations=71)
Path('research_inputs',slug+'.json').write_text(json.dumps(d,indent=2)+'\n');print('PREPARED_PERMANENT_INPUT',lp.stat().st_size,len(keys),flush=True)
