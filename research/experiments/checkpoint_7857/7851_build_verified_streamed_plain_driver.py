from pathlib import Path
s=Path('work/7842_run_verified_compound_S21_source_cycle.py').read_text()
a=s.index('index=int(sys.argv[1]);');b=s.index("control=json.load(",a)
s=s[:a]+"index=int(sys.argv[1]);parent=sys.argv[2];parentcert=sys.argv[3];"+s[b:]
s=s.replace('work/7841_compound_source_AXPY_Gauss_control_certificate.json','work/7850_plain_stream_Gauss_control_certificate.json').replace("PASS_STREAMED_COMPOUND_","PASS_STREAMED_PLAIN_").replace('work/7839_stream_S21_source_AXPY_unit_Gauss','work/7846_stream_S21_plain_unit_Gauss').replace('work/7840_replay_stream_S21_source_AXPY_unit_Gauss','work/7847_replay_unified_stream_S21_unit_Gauss')
needle="with open('work/'+name+'_produce.txt','w') as f:";assert s.count(needle)==1
select="selection='work/'+name+'_unit_selection.json';subprocess.run(['work/7848_stream_S21_exact_unit_selector',parent+'_matrix.bin.gz',selection,P['output_raw_sha256']],check=True,stdout=subprocess.DEVNULL);M=json.load(open(selection));assert M['status'].startswith('PASS_EXACT_STREAMED_S21_KNOWN_UNIT_SOURCE_');ka=str(M['selected_source_key']);row=str(M['selected_word']);print('PLAIN_STREAMED_UNIT_PIVOT_SELECTED',index,ka,row,flush=True)\n"
s=s.replace(needle,select+needle).replace("[producer,parent+'_matrix.bin.gz',scalarfile,prefix,P['output_raw_sha256'],scalarsha,ka,kb,row]","[producer,parent+'_matrix.bin.gz',prefix,ka,row,P['output_raw_sha256']]")
s=s.replace("PASS_INDEPENDENT_LITERAL_S21_TRACE_COMBINED_","PASS_INDEPENDENT_LITERAL_S21_TRACE_STREAMED_")
s=s.replace("'source_axpy_operations':1,","'source_axpy_operations':0,").replace("'source_b':int(kb),","'source_b':None,").replace("'combined_literal_trace_version':22,","'literal_trace_version':23,'unit_selector_certificate':selection,").replace("literal known-unit elementary source AXPY followed by forced constructed-source known-unit pivot; column streaming","actual known-unit source Gauss chosen by streaming Markowitz metadata; column streaming")
s=s.replace("'22':'7840 verify or restore; elementary source AXPY plus known-unit Gauss'","'22':'7840 or7847 verify/restore; elementary source AXPY plus known-unit Gauss','23':'7847 verify/restore; streamed actual known-unit source Gauss'")
s=s.replace('Version21 uses7804; combined version22 uses7840 restore.','Version21 uses7804; combined version22 uses7840 or7847 restore; plain version23 uses7847 restore.')
s=s.replace('COMPOUND_','PLAIN_STREAM_');Path('work/7851_run_verified_streamed_plain_S21_cycle.py').write_text(s)
