from pathlib import Path
import json,gzip,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_all_closed_parameter_quotient';assert len(json.load(open('work/4594_diagonal_two_unit_domain_replay.json')))==2;assert json.load(open('work/4595_diagonal_finite_closed_profiles.json'))['unresolved']==[];assert json.load(open('work/4596_fixed_literal_certificate.json'))['status']=='PASS_INDEPENDENT_LITERAL_QQ_THREE_FIXED_DIAGONAL_QUOTIENTS'
inp={'scope':'ALL CLOSED first-I t=0,x=y=n: actual COMMUTATIVE nine-parameter quotient grades0..4 stratified; no original noncommutative Hilbert/AS sufficiency/candidate exhaustion assertion','source_helper':'code/diagonal_original_sources.py','unit_helper':'code/diagonal_closed_unit_domain.py','cover_helper':'code/diagonal_two_basis_cover.py','fixed_helper':'code/diagonal_fixed_quotient_certificate.py','finite_helper':'code/discriminant_closed_fiber_minors.py','family_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','quadric_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','three_linear_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_all_closed_three_linear_necessities_certificate.json','three_linear_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DIAGONAL_ALL_CLOSED_THREE_LINEAR_NECESSITIES.tex','local_Cramer_lemma':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DISCRIMINANT_ALL_CLOSED_AS_EXCLUSION.tex','proof':'research/proofs/'+slug.upper()+'.tex'}
for j,base,prefix,inventory in [(0,'4582_diagonal_commutative_vectors','4586','4587_diagonal_unit_bad_inventory'),(1,'4589_diagonal_permuted_vectors','4590','4591_permuted_unit_bad_inventory')]:
 for d in [2,3,4]:
  for kind,src,ext in [('coordinates','work/'+base+'/d'+str(d)+'_coordinates.json.gz','.json.gz'),('pivots','work/'+prefix+'_d'+str(d)+'_all_pivots.txt','.txt')]:
   key=kind+'_'+str(j)+'_d'+str(d);inp[key]='research_inputs/'+slug+'_'+key+ext;shutil.copy2(src,inp[key])
 key='unit_inventory_'+str(j);inp[key]='research_inputs/'+slug+'_'+key+'.json.gz';Path(inp[key]).write_bytes(gzip.compress(Path('work/'+inventory+'.json').read_bytes(),mtime=0))
for key,src in [('cover_certificate','4592_diagonal_two_basis_cover'),('finite_profiles','4595_diagonal_finite_closed_profiles'),('fixed_rank_records','4593_exact_fixed_diagonal_quotients')]:
 inp[key]='research_inputs/'+slug+'_'+key+'.json.gz';Path(inp[key]).write_bytes(gzip.compress(Path('work/'+src+'.json').read_bytes(),mtime=0))
for value,name in [(1,'one'),(-1,'minus_one'),(3,'three')]:
 folder=Path('research_inputs/'+slug+'_fixed_'+name);folder.mkdir(exist_ok=True)
 for d in [2,3,4]:
  key='fixed_'+name+'_d'+str(d);inp[key]=str(folder/('d'+str(d)+'_coordinates.json.gz'));shutil.copy2('work/4593_fixed_n'+str(value)+'/d'+str(d)+'_coordinates.json.gz',inp[key])
inp['pinned_paths']=[k for k in inp if k!='scope']
for k in inp['pinned_paths']:inp[k+'_sha256']=hashlib.sha256(Path(inp[k]).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n');print('ALL_CLOSED_PARAMETER_QUOTIENT_INPUT_PINNED')
