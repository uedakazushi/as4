from pathlib import Path
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='/tmp/as4-research/7930_projection_gap';prod='work/7928_project_S21_coordinates_for_discovery_only';ver='work/7929_verify_discovery_projection_retained_bytes_only'
C={10:{16:1},6000:{16:1,256:1}};parent=base+'_full.gz';isha=save(parent,matrix(C,1));rawlist=struct.pack('<IIIQ',0x41533443,30,1,16);rowlist=base+'_rows.bin';Path(rowlist).write_bytes(rawlist);rsha=hashlib.sha256(rawlist).hexdigest();subprocess.run([prod,parent,rowlist,base,isha,rsha],check=True);P=json.load(open(base+'_report.json'));out=base+'_matrix.bin.gz';osha=P['output_raw_sha256']
def verify(inp=parent,output=out,ih=isha,oh=osha,name='good',ok=True):
 q=subprocess.run([ver,inp,rowlist,output,base+'_'+name,ih,rsha,oh],capture_output=True,text=True);assert(q.returncode==0)==ok,(name,q.stdout,q.stderr)
verify();O,_,_=decode(out);assert O[10]==O[6000]=={16:S.Integer(1)};assert C[6000].get(256,0)-C[10].get(256,0)==1
neg=[];b=bytearray(gzip.open(out,'rb').read());b[-1]=ord('2');op=base+'_bad_retained.gz';oh=save(op,b);verify(output=op,oh=oh,name='actual_retained_cell_all_new_hashes',ok=False);neg.append('actual_retained_cell_all_new_hashes')
b=bytearray(gzip.open(out,'rb').read());b[8:16]=struct.pack('<II',2,0);op=base+'_bad_roles.gz';oh=save(op,b);verify(output=op,oh=oh,name='source_target_roles',ok=False);neg.append('source_target_roles')
verify(ih='0'*64,name='wrong_input_SHA',ok=False);neg.append('wrong_input_SHA');op=base+'_truncated.gz';Path(op).write_bytes(Path(out).read_bytes()[:-8]);verify(output=op,name='strict_output_gzip_trailer',ok=False);neg.append('strict_output_gzip_trailer')
# The data-copy verifier correctly makes no full-membership claim and accepts
# an unrelated omitted-coordinate change with a fresh full-parent hash.
C2={10:{16:1},6000:{16:1,256:2}};changed=base+'_changed_omitted_target.gz';h=save(changed,matrix(C2,1));verify(inp=changed,ih=h,name='omitted_target_does_not_change_retained_data');assert C2[6000][256]-C2[10].get(256,0)==2
assert P['full_parent_membership_equivalence_verified'] is False and P['Gauss_steps_added']==0
Path('work/7930_discovery_projection_independent_control_certificate.json').write_text(json.dumps(dict(status='PASS_DISCOVERY_PROJECTED_BYTE_FIDELITY_AND_EXACT_COUNTEREXAMPLE_TO_FULL_MEMBERSHIP_INFERENCE',negative_controls=neg,hand_exact_counterexample_source=[1,0],hand_exact_counterexample_target=[1,1],projected_target_equals_source=True,original_omitted_residual=1,changed_omitted_target_with_all_new_hashes_has_residual=2,full_membership_equivalence_asserted=False,omitted_coordinate_native_completion_checker_implemented=False,producer_source_sha256=hashlib.sha256(Path(prod+'.cpp').read_bytes()).hexdigest(),verifier_source_sha256=hashlib.sha256(Path(ver+'.cpp').read_bytes()).hexdigest()),indent=2)+'\n');print('DISCOVERY_BYTE_CONTROLS_AND_FULL_MEMBERSHIP_GAP_PASS',neg)
