from pathlib import Path
import hashlib,json,shutil
P='scalar_quarter_two_point_balanced_nondeg_';slug=P+'form_I_xy_one_generic_linear_boundary_reduction';src=json.load(open('research_inputs/'+P+'form_I_xy_one_q_minus25_complete.json'));paths={k:src[k]for k in ['family_input','quadric_input','split_verifier','curve_source_helper','necessity_proof']};paths.update(matrix_export_helper='code/curve_exact_univariate_M4.py',native_source='code/native_univariate_QQ_sparse.cpp')
for key,old,suffix in [('boundary_pivots','work/4347_boundary_all328_pivots.txt','_boundary_pivots.txt'),('full_pivots','work/4351_full455_pivots.txt','_full_pivots.txt'),('linear_coefficients','work/4351_linear_target_coefficients.json','_linear_coefficients.json')]:
 p=Path('research_inputs/'+slug+suffix);shutil.copy2(old,p);paths[key]=str(p)
inp={'scope':'Geometric generic t0,xy1 over QQ(q),q=x³: original Punit rank6 candidates have U8!=0 and obey two additional homogeneous linear conditions LA,LB. Noallclosed assertion; arbitrary nonzero q polynomials are inverted.','expected_boundary_pivots':328,'expected_full_pivots':455,'expected_boundary_binary_sha256':json.load(open('work/4338_boundary_QQ_M4.json'))['binary_sha256'],'expected_full_binary_sha256':json.load(open('work/4348_full_QQ_linear_M4.json'))['binary_sha256'],'pinned_paths':list(paths),**paths}
for k,v in paths.items():inp[k+'_sha256']=hashlib.sha256(Path(v).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
