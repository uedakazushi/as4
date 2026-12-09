from pathlib import Path
import json,hashlib
old=Path('work/7858_stream_S21_small_pool_batch_Gauss.cpp').read_text();preamble='''#include <zlib.h>
#include <cstring>
inline gzFile as4_resource_gzopen3(const char*path,const char*mode){return gzopen(path,std::strcmp(mode,"wb1")==0?"wb3":mode);}
#ifdef gzopen
#undef gzopen
#endif
#define gzopen as4_resource_gzopen3
''';body=old.replace('outterms>55000000','outterms>60000000').replace('WIP_BATCH_OUTPUT_TERM_GUARD_55M','WIP_BATCH_OUTPUT_TERM_GUARD_60M');assert body.replace('outterms>60000000','outterms>55000000').replace('WIP_BATCH_OUTPUT_TERM_GUARD_60M','WIP_BATCH_OUTPUT_TERM_GUARD_55M')==old
s=preamble+body;Path('work/7923_stream_S21_small_pool_batch_Gauss_60M_gzip3.cpp').write_text(s);oldcontrol=json.load(open('work/7860_streamed_batch_independent_control_certificate.json'));assert oldcontrol['producer_source_sha256']==hashlib.sha256(old.encode()).hexdigest()
Path('work/7923_resource_only_guard_and_gzip_compatibility.json').write_text(json.dumps(dict(status='EXACT_SOURCE_TEXT_COMPATIBILITY_RESOURCE_GUARD_AND_GZIP_ENCODING_ONLY_NO_ARITHMETIC_OR_TRACE_CHANGE',old_producer_source_sha256=hashlib.sha256(old.encode()).hexdigest(),new_producer_source_sha256=hashlib.sha256(s.encode()).hexdigest(),same_verifier_source_sha256=oldcontrol['verifier_source_sha256'],old_output_NN_guard=55000000,new_output_NN_guard=60000000,old_gzip_level=1,new_gzip_level=3,actual_free_space_guard_MiB_unchanged=32,actual_RSS_guard_MiB_unchanged=768,actual_time_admission_unchanged='pool_budget plus180seconds',exact_old_source_recovered_after_removing_codec_wrapper_and_resource_literals=True,matrix_RAW_serialization_unchanged=True,literal_trace_version_unchanged=24,scope='The wrapper changes gzopen wb1 to wb3 only; all read modes are forwarded unchanged. Arithmetic, pivots, multipliers, role validation and trace RAW are exact unchanged source. Independent controls and all actual input/output proofs remain required.'),indent=2)+'\n')
s=Path('work/7860_streamed_batch_independent_controls.py').read_text().replace('7858_stream_S21_small_pool_batch_Gauss','7923_stream_S21_small_pool_batch_Gauss_60M_gzip3').replace('7860','7924');Path('work/7924_60M_gzip3_streamed_batch_independent_controls.py').write_text(s)
