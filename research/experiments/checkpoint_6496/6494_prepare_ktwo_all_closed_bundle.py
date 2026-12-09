from pathlib import Path
import json,gzip,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_all_closed_AS_exclusion';dest=Path('research/experiments/checkpoint_6494');dest.mkdir(exist_ok=True)
def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
names=['6348_prepare_conditional_additional_L_module.py','6431_specialize_conditional_A0_at_original_k2.py','6445_add_all_original_pfaffians_to_conditional_k2.py','6475_fixed_rational_tau_nine_Pw_source.py','6478_fixed_tau6over7_QQ_lifts.py','6431_conditional_k2_known_unit_prefix_pivots.txt','6467_k2_closed_K_quadric_identities.py','6473_half_tau_PK_constant_membership.py','6482_five_marker_power_actual_frames.py','6486_alternative_five_marker_actual_frames.py','6487_two_five_marker_denominator_gcd.py','6489_closed_k2_marker_plane_audit.py','6462_fixed_actual_frame_and_negative.py'];items=[]
for name in names:
 p=Path('work')/name;target=dest/name;compressed=p.stat().st_size>100000
 if compressed:
  target=Path(str(target)+'.gz')
  with gzip.GzipFile(str(target),'wb',mtime=0)as f:f.write(p.read_bytes())
 else:shutil.copy2(p,target)
 items.append({'archive':str(target),'gzip':compressed,'scratch_name':name,'uncompressed_sha256':sha(p)})
literals=[]
for prefix in ['6485_five_marker_integer_rows','6486_five_marker_integer_rows']:
 group=[]
 for i in range(2):
  p=Path('work')/(prefix+'.target'+str(i)+'.literal.json.gz');target=dest/p.name;shutil.copy2(p,target);group.append(str(target))
 literals.append(group)
frames=['6478_fixed_tau6over7_actual_small_frame.bin','6467_k2_K_generic_actual_frame.bin','6467_k2_K_thirteen_tenths_actual_frame.bin','6473_half_tau_PK_actual_frame.bin','6482_five_Ppower1_actual_frame.bin','6486_five_Ppower1_actual_frame.bin'];expected={n:sha(Path('work')/n)for n in frames}
last='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_additional_linear_necessity.json';kit='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_three_linear_necessity.json';source='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_conditional_marker_exclusion.json';pins=dict(json.load(open(last))['pinned_sha256']);parents={}
for suffix in ['double_cubic_ktwo_closed_three_linear_necessity','double_cubic_ktwo_closed_additional_linear_necessity','double_cubic_simple_marked_plane_all_closed_exclusion','double_cubic_tau2_all_closed_AS_exclusion','double_cubic_tau4_all_closed_AS_exclusion','double_cubic_kplusone_curve_all_closed_exclusion','tzero_all_closed_classification']:
 p='certificates/scalar_quarter_two_point_balanced_nondeg_form_I_'+suffix+'_certificate.json';parents[p]=json.load(open(p))['status'];pins[p]=sha(p)
tzero='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_tzero_all_closed_classification.json';pins.update(json.load(open(tzero))['pinned_sha256'])
for p in [last,kit,source,tzero,'code/first_I_double_cubic_ktwo_all_closed_exclusion.py','code/verify_'+slug+'.py']+[x['archive']for x in items]+[p for group in literals for p in group]:pins[p]=sha(p)
inp={'schema_version':1,'scope':'First form x=(kappa+2)/r,y=(2kappa+1)/r^2,kappa=r^3=2, all closed t=T including0, both Nakayama signs and allr/Troots. Every candidate in the original globalN/selectedP-unit/rank-six chart is NON-AS. The t=0 point follows from the proved global tzero classification at Delta=0. For Tunit, originalL3/A3 necessity, the actual tau6over7 flat-six containment, all-row K/marker identities, closed univariate domains and closed original plane equality give exclusion. Other Pzero charts at nonzeroT and full AS4 classification remain open.','parents':parents,'pinned_sha256':pins,'source_parent_input':source,'original_source_kit_input':kit,'archive_sources':items,'marker_integer_literals':literals,'matrix_sha256':expected,'limitations':['Independent audit pending and novelty unsearched.','Only the specified original Punitrank6 chart is excluded for nonzeroT.','No candidate scheme reducedness, other-chart exhaustion or full AS4 classification asserted.','Optional CAS discovery is not invoked by the native verification.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n');print('PREPARED_WIP_KAPPA2_ALL_CLOSED_AS_INPUT',len(pins),flush=True)
