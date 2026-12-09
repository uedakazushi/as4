from pathlib import Path
from fractions import Fraction
import json,hashlib
full=json.load(open('work/7375_degree2_raw_full_six_points.json'));cached=json.load(open('work/7376_degree2_raw_cached_restriction.json'));assert full['complete_modular_kernel']==cached['complete_modular_kernel']and full['modular_rank']==1655 and full['modular_nullity']==7
paths=json.load(open('work/7378_all_restricted_paths.json'));dims=[];signature=[x[-1][0]for x in full['complete_modular_kernel']]
for p in paths:
 d=json.load(open(p));assert d['modular_rank']==1655 and d['modular_nullity']==7 and[x[-1][0]for x in d['complete_modular_kernel']]==signature;dims.append([d['prime'],d['modular_rank'],d['modular_nullity']])
co=json.load(open('work/7379_six_point_positive_QQ_candidates.json'))['reconstructed'];assert len(co)==7
for j,col in enumerate(co):
 assert[Fraction(col['QQ_coefficients'][i])for i in signature]==[Fraction(j==i)for i in range(7)]
positive=json.load(open('work/7380_actual_seven_degree2_relations_report.json'));assert positive['valid_relations']==7 and positive['parent_columns_parsed']==637 and positive['input_raw_sha256']=='b308d4fd7f40914112ae74e1f693a8a1aebe1b749589340cca63dabf28a27dc2';assert all(x['valid']and x['successful_integer_identities']==637 and x['actual_target_plusone_negatives']==3 for x in positive['relations'])
r=dict(status='PASS_GLOBAL_RAW_DEGREE_AT_MOST_TWO_COVECTOR_SPACE_EXACTLY_SEVEN_DIMENSIONAL',variables=1662,modular_rank_lower_bound=1655,necessary_constraint_rows=13995,prime_profiles=dims,independent_direct_and_restricted_modular_kernel_equal=True,QQ_independence_free_coordinates=signature,QQ_free_coordinate_submatrix_identity=True,full_actual_positive_basis_rows=7,all_actual_source_target_ZZ_identities=4459,real_target_plusone_rejections=21,scope='Complete basis only for raw coefficient polynomial total degree<=2 on the specified 277-row primary, not all rational row relations, source membership, AS exclusion or full classification.',evidence_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in ['work/7375_degree2_raw_full_six_points.json','work/7376_degree2_raw_cached_restriction.json','work/7379_six_point_positive_QQ_candidates.json','work/7380_actual_seven_degree2_relations_report.json']});Path('work/7385_complete_bounded_degree2_covector_space.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
