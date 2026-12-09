from pathlib import Path
import json,hashlib,tempfile,sys,time
root=Path.cwd();sys.path.insert(0,str(root/'code'));from first_I_double_cubic_conditional_marker_exclusion import verify_conditional_marker_exclusion
st=time.monotonic();ip=root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_conditional_marker_exclusion.json';inp=json.load(open(ip))
for p,h in inp['pinned_sha256'].items():
 with(root/p).open('rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h,p
scratch=Path(tempfile.mkdtemp(prefix='as4-k2-geometry-source-'));print('FRESH_SIX_FIVE_GEOMETRY_SOURCE_SCRATCH',scratch,flush=True);r=verify_conditional_marker_exclusion(root,inp,scratch);assert r['status']=='PASS_CONDITIONAL_GENERIC_DOUBLE_THREE_ADDITIONAL_LINEAR_FOUR_POINT_SET_NON_AS'
names=['5889_double_surface_conditional_model.json','5906_conditional_six_free_model.json','5907_six_free_marker_tests.json','5936_five_after_quadric_K_model.json','5940_five_all258_three_PL.json'];checks=[]
for name in names:
 a=json.load(open(scratch/'work'/name));b=json.load(open(root/'work'/name));a.pop('seconds',None);b.pop('seconds',None);assert a==b,('FRESH_MODEL_COEFFICIENT_MISMATCH',name);checks.append(name)
out={'status':'PASS_FRESH_ORIGINAL_N_C_NINE_SIX_FIVE_SOURCE_POLYNOMIALS_MATCH_ALL_NEW_KAPPA2_CERTIFICATE_INPUTS','scratch':str(scratch),'all_semantic_models_checked':checks,'fresh_generic_parent_source_replay':r,'scope':'Only freshsourcebinding; genericparentgeometryisNOTusedasclosedcoefficienttheorem. NewallrowNN/gcd/specialtau6over7/closedmarkerplaneidentification remain separate obligations.','seconds':time.monotonic()-st};(root/'work/6483_fresh_six_five_geometry_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
