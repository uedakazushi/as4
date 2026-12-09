from pathlib import Path
import importlib.util,json
sp=importlib.util.spec_from_file_location('streamed_global','work/4682_verify_global_residual_stream.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
r=m.verify('work/4185_positive.bin','work/4185_control_proposal.txt','work/4683_positive');assert len(r['records'])==2 and r['all_rows_checked']==3
try:m.verify('work/4185_negative.bin','work/4185_control_proposal.txt','work/4683_negative')
except AssertionError as exc:
 msg=str(exc);assert 'QQ_GLOBAL_EXACT_IDENTITY_REJECTED' in msg and 'row=12' in msg
else:raise AssertionError('Corrupt NONMINOR source row was not rejected')
Path('work/4683_streamed_global_verifier_controls.json').write_text(json.dumps({'status':'PASS_POSITIVE_AND_NEGATIVE_NONMINOR_ROW_CONTROLS_FOR_STREAMED_VERIFIER','positive_targets':2,'rows_per_target':3,'negative_rejection':msg},indent=2)+'\n');print('PASS_STREAMED_EXACT_GLOBAL_NONMINOR_CONTROLS',flush=True)
