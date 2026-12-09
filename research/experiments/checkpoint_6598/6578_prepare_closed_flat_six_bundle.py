from pathlib import Path
import hashlib,json,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_flat_six_exclusion';dest=Path('research/experiments/checkpoint_6578');dest.mkdir(exist_ok=True)
def sha(path):
    with open(path,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
sources=['6552_general_K_small_quadric_integer_frame.py','6554_K_on_two_actual_coefficient_curves.py','6561_alternative_K_curves_actual_frames.py','6570_K_curves_golden_source_frames.py','6576_all_closed_flat_six_K_domain_audit.py','6580_half_kappa_global_J_five_model.py','6581_half_kappa_five_marker_power_actual_frames.py','6582_half_kappa_alternative_five_marker_actual_frames.py','6588_half_kappa_J_closed_marker_audit.py'];items=[]
for name in sources:
    p=Path('work')/name;target=dest/name;shutil.copy2(p,target);items.append({'archive':str(target),'gzip':False,'scratch_name':name,'uncompressed_sha256':sha(p)})
rows=[(sources[0],[],'6552_general_K_small_quadric_actual_frame','6553_general_K_small_quadric_integer_rows',10,21,[7000+i for i in range(5)])]
for builder,number,proofs in [(sources[1],'6554',['6557_F1_PK_integer_rows','6559_F2_PK_integer_rows']),(sources[2],'6561',['6565_F1_alternative_PK_integer_rows','6566_F2_alternative_PK_integer_rows']),(sources[3],'6570',['6573_F1_golden_PK_integer_rows','6574_F2_golden_PK_integer_rows'])]:
    for label,proof in zip(['F1','F2'],proofs):rows.append((builder,[label],number+'_'+label+'_PK_actual_frame',proof,114,126,[100000]))
rows += [('6581_half_kappa_five_marker_power_actual_frames.py',[],'6581_five_Ppower1_actual_frame','6585_half_marker_integer_rows',59,70,[100000,100001]),('6582_half_kappa_alternative_five_marker_actual_frames.py',[],'6582_five_Ppower1_actual_frame','6586_half_marker_integer_rows',59,70,[100000,100001])]
frames=[]
for builder,args,matrix,proof,ns,nr,keys in rows:
    literals=[]
    for i in range(len(keys)):
        p=Path('work')/(proof+'.target'+str(i)+'.literal.json.gz');target=dest/p.name;shutil.copy2(p,target);literals.append(str(target))
    frames.append({'builder':builder,'builder_args':args,'matrix':matrix+'.bin','matrix_sha256':sha(Path('work')/(matrix+'.bin')),'proof_prefix':proof,'sources':ns,'all_word_rows':nr,'target_keys':keys,'integer_literals':literals})
parent='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_conditional_marker_exclusion.json';pins=dict(json.load(open(parent))['pinned_sha256']);parents={}
for suffix in ['closed_conditional_marker_exclusion','simple_marked_plane_all_closed_exclusion']:
    path='certificates/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_'+suffix+'_certificate.json';parents[path]=json.load(open(path))['status'];pins[path]=sha(path)
for p in[parent,'code/first_I_double_cubic_closed_flat_six.py','code/verify_'+slug+'.py']+[r['archive']for r in items]+[p for f in frames for p in f['integer_literals']]:pins[p]=sha(p)
inp={'schema_version':1,'scope':'First-I double-root surface kappa=r^3,tau=T^2, all closed coefficient points with kappa*tau*(kappa^2-1)*(tau-4)!=0. Every original selected-Punit/rank6 candidate ASSUMED in the fixed explicit flat-six image G6 satisfies the global v5-monic equation J=Ktilde/kappa=0 and is NON-AS by the closed marker-plane theorem. J is proved, not assumed; kappa=-1/2 is included using a separate nonsingular five-chart and two all-row marker certificates. Original global flat-six containment and all-closed L/A necessities, excluded coefficients and other Pzero charts remain open. Both Nakayama signs and all roots.','parents':parents,'conditional_closed_parent_input':parent,'archive_sources':items,'K_frames':frames[:7],'half_frames':frames[7:],'pinned_sha256':pins,'limitations':['Fixed flat-six containment is an explicit assumption, not original coefficient-surface exhaustion.','Original L/A all-closed necessity and additional-rankdrop loci remain open.','Base excludes only kappa0/plusminus1 and tau0/4; kappa=-1/2 is included.','No reducedness, point count, full AS4, independent audit or novelty claim.','No external CAS or FireFly is called by the native verification.']}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n');print('PREPARED_CLOSED_FLAT_SIX_INPUT',len(pins),flush=True)
