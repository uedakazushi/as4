from pathlib import Path
import json,hashlib
P='scalar_quarter_two_point_balanced_nondeg_';slug=P+'form_I_xy_one_recovered_values_exhaustion';src=json.load(open('research_inputs/'+P+'form_I_xy_one_discriminant_pair_complete.json'));paths={k:src[k]for k in ['split_verifier','curve_source_helper','family_input','quadric_input','necessity_proof','normalizer_proof']};paths.update(parent_constructed_certificate='certificates/'+P+'form_I_xy_one_minus9_quarter_constructed_AS_certificate.json',parent_constructed_proof='research/proofs/'+(P+'form_I_xy_one_minus9_quarter_constructed_AS').upper()+'.tex');lit=[]
for name,val in [('minus9','-9'),('minus_quarter','-1/4')]:
 ss=Path('work/4292_'+name+'_one.txt').read_text().splitlines();a=ss.index('MU3_v11_one_GENERATORS=24')+1;b=ss.index('MU3_CURVE_QQ_GEOMETRY_DONE');lit.append({'q':val,'groebner_basis':[z.rstrip(',')for z in ss[a:b]]})
p=Path('certificates/'+slug+'_literal.json');p.write_text(json.dumps({'records':lit,'standard_monomials':json.load(open('work/4286_small_GB_check.json'))['standard_monomials']},indent=2)+'\n');paths['literal_data']=str(p);inp={'scope':'Allclosed t0,xy1,q=x³=-9 or-1/4: original Punit/rank6 candidate scheme eight reduced KoszulASpoints; fourclasses/Nak, AutGm. Extends678 fromconstructedtofulloriginalcandidate.','pinned_paths':list(paths),**paths}
for k,v in paths.items():inp[k+'_sha256']=hashlib.sha256(Path(v).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
