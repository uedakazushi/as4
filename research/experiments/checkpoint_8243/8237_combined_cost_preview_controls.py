from pathlib import Path
import json,os,subprocess,struct
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='work/8237_combined_cost';X=k+7
C={10:{16:X+1,64:X},20:{16:X,64:X-1},30:{16:2*X,64:2*X-2},40:{16:2*X,64:2*X},6000:{16:2*X,64:2*X+5}}
parent=base+'_input.bin.gz';ih=save(parent,matrix(C,4))
scalar=base+'_scalar.bin.gz';sh=save(scalar,struct.pack('<IIIIII',0x41533456,21,0,1,20,1)+item(0,1))
def ops(entries,label):
 raw=struct.pack('<III',0x41533445,28,21)+txt(ih)+struct.pack('<I',len(entries))
 for a,b,q in entries:raw+=struct.pack('<III',a,1,b)+item(0,q)
 raw+=struct.pack('<I',2**32-1)+txt('protected_source_donors_only');path=base+'_'+label+'_ops.bin.gz';return path,save(path,raw)
ef,eh=ops([(30,20,2),(40,20,2)],'good')
def run(args,fds=(),ok=True):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=45);assert(p.returncode==0)==ok,(args,p.stdout,p.stderr)
prefix=base+'_preview';run(['work/8236_native',parent,ef,scalar,prefix,ih,eh,sh,'10','16'])
r=json.load(open(prefix+'_report.json'));scores=[json.loads(l)for l in open(prefix+'_scores.jsonl')];assert[(s['source'],s['take'])for s in scores]==[(30,True),(40,False)]
E=os.memfd_create('as4_combined_control_E',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);G=os.memfd_create('as4_combined_control_G',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
ep=base+'_actual_E';run(['work/8014_raw_source_E',parent,prefix+'_accepted_ops.bin.gz',ep,ih,r['accepted_ops_raw_sha256'],f'/proc/self/fd/{E}'],[E]);P=json.load(open(ep+'_report.json'))
assert(P['output_raw_sha256'],P['output_RAW_bytes'],P['output_NN'])==(r['predicted_E_raw_sha256'],r['predicted_output_RAW_bytes'],r['predicted_output_NN'])
gp=base+'_actual_G';run(['work/8005_native',f'/proc/self/fd/{E}',scalar,gp,P['output_raw_sha256'],sh,'10','16',f'/proc/self/fd/{G}'],[E,G]);Q=json.load(open(gp+'_report.json'))
assert(Q['output_raw_bytes'],Q['output_unknown_numerator_terms'])==(r['combined_E_G_RAW_bytes'],r['combined_E_G_NN'])
out=base+'_final_actual_for_independent_decode.bin.gz';save(out,os.pread(G,os.fstat(G).st_size,0));decoded,_,_=decode(out)
assert decoded=={20:{64:S.Integer(-1)},30:{},40:{},6000:{64:S.Integer(5)}}
os.close(E);os.close(G)
for label,entries in [('bad_row',[(30,20,3)]),('target_destination',[(6000,20,2)]),('changed_unit_donor',[(20,30,2)])]:
 path,sha=ops(entries,label);run(['work/8236_native',parent,path,scalar,base+'_'+label,ih,sha,sh,'10','16'],ok=False)
run(['work/8236_native',parent,ef,scalar,base+'_badsha','0'*64,eh,sh,'10','16'],ok=False)
Path('work/8237_combined_cost_preview_certificate.json').write_text(json.dumps(dict(status='PASS_COMBINED_E_G_COST_SELECTION_ACTUAL_FULL_E_AND_G_RAW_NN_SHA_INDEPENDENT_SYMPY_AND_FOUR_NEGATIVE_CONTROLS',accepted_column_benefits_after_G=True,rejected_column_smaller_after_ordinary_G=True,pre_E_actual_all_RAW_hash_and_counts_match=True,post_G_actual_all_RAW_counts_match=True,independent_full_output_Sympy_checked=True,wrong_row_target_destination_changed_unit_donor_and_wrong_SHA_rejected=True,membership_proof_claimed=False),indent=2)+'\n');print('COMBINED_E_G_COST_PREVIEW_CONTROLS_PASS')
