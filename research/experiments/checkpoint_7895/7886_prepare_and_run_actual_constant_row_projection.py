from pathlib import Path
import struct,hashlib,json
proposal=json.load(open('work/7881_proposed_QQ_constant_row_relations.json'));assert proposal['candidate_count']==2
raw=bytearray(struct.pack('<III',0x41533443,26,2))
for i,c in enumerate(proposal['candidates']):
 raw+=struct.pack('<QII',c['drop_word'],i,len(c['words']))
 for w,a in zip(c['words'],c['coefficients']):
  b=a.encode();raw+=struct.pack('<QI',w,len(b))+b+struct.pack('<21q',*([0]*21))+struct.pack('<III',1,0,1)+b'1'
p=Path('/tmp/as4-research/7886_constant_row_relations.bin');p.write_bytes(raw);Path('work/7886_actual_relation_input.json').write_text(json.dumps(dict(path=str(p),raw_sha256=hashlib.sha256(raw).hexdigest(),input_raw_sha256=proposal['input_raw_sha256'],all_char0_relations_pending=True),indent=2)+'\n')
s=Path('work/7877_run_actual_verified_unit_row_projection.py').read_text().replace('7876_unit_row_projection_independent_control_certificate','7885_general_unit_row_projection_independent_control_certificate').replace("startswith('PASS_INDEPENDENT_SYMPY_')","startswith('PASS_GENERAL_UNIT_ROW_')").replace("parent.endswith('batch29')","parent.endswith('row_projection01')")
a=s.index("rel=json.load(");b=s.index("prefix=",a)
s=s[:a]+"rel=json.load(open('work/7886_actual_relation_input.json'));assert rel['input_raw_sha256']==isha\n"+s[b:]
s=s.replace('7877','7886').replace('row_projection01','row_projection02').replace("parent.endswith('row_projection02')","parent.endswith('row_projection01')").replace('7874_stream_S21_unit_row_projection','7883_stream_S21_general_unit_row_projection').replace('7875_verify_restore_S21_unit_row_projection','7884_verify_restore_S21_general_unit_row_projection')
a=s.index('run([producer,');b=s.index("P=json.load(",a)
s=s[:a]+"run([producer,parent+'_matrix.bin.gz',rel['path'],prefix,isha,rel['raw_sha256']],'work/7886_actual_projection_produce.txt')\n"+s[b:]
s=s.replace("P['removed_rows']==7","P['removed_rows']==2").replace('==4851','==1386').replace("V['output_rows']==313","V['output_rows']==311").replace('literal_trace_version=25','literal_trace_version=26').replace('removed_rows=7','removed_rows=2').replace('output_rows=313','output_rows=311').replace('actual_row_integer_identities=4851','actual_row_integer_identities=1386').replace("['25']='7875 verify/restore; known-unit row relation projection, no source or target column deleted'","['26']='7884 verify/restore; general known-unit row relation projection'").replace('S21_original_source_rows=313','S21_original_source_rows=311').replace('S21_row_projection_operations_completed=1','S21_row_projection_operations_completed=2').replace('S21_row_relation_rows_removed=7','S21_row_relation_rows_removed=9').replace('7876_unit_row_projection_independent_control_certificate','7885_general_unit_row_projection_independent_control_certificate')
Path('work/7886_run_actual_verified_general_unit_row_projection.py').write_text(s)
exec(compile(s,'work/7886_run_actual_verified_general_unit_row_projection.py','exec'))
