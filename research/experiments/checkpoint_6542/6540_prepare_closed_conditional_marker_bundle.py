from pathlib import Path
import gzip,hashlib,json,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_conditional_marker_exclusion';dest=Path('research/experiments/checkpoint_6540');dest.mkdir(exist_ok=True)
def sha(p):
    with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
rows=[('6501_general_five_marker_degree4_probe.py','6501_general_five_two_marker_actual_frame','6503_general_five_two_marker_integer_rows'),('6507_general_five_marker_k2_regular_frame.py','6507_general_five_two_marker_actual_frame','6509_general_five_two_marker_integer_rows'),('6514_general_five_marker_on_f_curve_probe.py','6514_general_five_two_marker_actual_frame','6516_general_five_two_marker_integer_rows'),('6517_general_five_marker_on_g_curve_probe.py','6517_general_five_two_marker_actual_frame','6519_general_five_two_marker_integer_rows'),('6520_general_five_marker_on_h_curve_probe.py','6520_general_five_two_marker_actual_frame','6522_general_five_two_marker_integer_rows'),('6523_general_five_marker_on_quadratic_k_probe.py','6523_general_five_two_marker_actual_frame','6525_general_five_two_marker_integer_rows'),('6529_general_five_marker_on_qf_probe.py','6529_general_five_two_marker_actual_frame','6531_general_five_two_marker_integer_rows'),('6505_general_five_marker_alternative_frame.py','6505_general_five_two_marker_actual_frame','6533_general_five_alternative_integer_rows')]
items=[]
for name in [r[0]for r in rows]+['6462_fixed_actual_frame_and_negative.py','6536_native_eight_frame_closed_domain_cover.py','6539_general_closed_marker_plane_audit.py']:
    p=Path('work')/name;target=dest/name;shutil.copy2(p,target);items.append({'archive':str(target),'gzip':False,'scratch_name':name,'uncompressed_sha256':sha(p)})
frames=[]
for builder,frame,proof in rows:
    literals=[]
    for i in range(2):
        p=Path('work')/(proof+'.target'+str(i)+'.literal.json.gz');target=dest/p.name;shutil.copy2(p,target);literals.append(str(target))
    frames.append({'builder':builder,'matrix':frame+'.bin','matrix_sha256':sha(Path('work')/(frame+'.bin')),'proof_prefix':proof,'integer_literals':literals})
parent='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_conditional_marker_exclusion.json';pins=dict(json.load(open(parent))['pinned_sha256']);parents={}
for suffix in ['conditional_marker_exclusion','simple_marked_plane_all_closed_exclusion']:
    path='certificates/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_'+suffix+'_certificate.json';parents[path]=json.load(open(path))['status'];pins[path]=sha(path)
for p in [parent,'code/first_I_double_cubic_closed_conditional_marker.py','code/verify_'+slug+'.py']+[a['archive']for a in items]+[p for f in frames for p in f['integer_literals']]:pins[p]=sha(p)
inp={'schema_version':1,'scope':'First-I double-root surface kappa=r^3,tau=T^2 with kappa*tau*(kappa^2-1)*(tau-4)*(2*kappa+1)!=0, all closed coefficient points. Conditional on an original selected-Punit/rank6 candidate lying in the fixed explicit flat-six frame G6 and satisfying normalized K=0, it lies in the original simple-marker plane and is NON-AS. Both Nakayama signs/all roots. Original L/A necessity, actual flat-six containment and K necessity across all closed parameters are NOT proved here.','parents':parents,'source_parent_input':parent,'archive_sources':items,'frames':frames,'pinned_sha256':pins,'limitations':['Explicit flat-six containment and K=0 are assumptions, not outputs.','The original additional A rows can drop rank; no automatic six-kernel containment across such loci.','The declared base excludes kappa0/plusminus1,tau0/4,and2kappa+1=0.','No point-count, reducedness, other-chart exhaustion, full AS4 classification, independent audit or novelty claim.','FireFly/CAS discovery is not invoked by native verification.']}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n');print('PREPARED_CLOSED_CONDITIONAL_MARKER_INPUT',len(pins),flush=True)
