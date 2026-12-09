from pathlib import Path
import hashlib
p=Path('work/7840_replay_stream_S21_source_AXPY_unit_Gauss.cpp');s=p.read_text();assert hashlib.sha256(p.read_bytes()).hexdigest()=='b1518bb1d5d995f8aba86036c0a062cb2a8ea77d483e76040892209e9b4ff44b'
s=s.replace('if(r32(trace)!=0x41533454||r32(trace)!=22)throw std::runtime_error("explicit combined trace version22 required");','if(r32(trace)!=0x41533454)throw std::runtime_error("literal trace magic");auto traceversion=r32(trace);if(traceversion!=22&&traceversion!=23)throw std::runtime_error("explicit streamed trace22 or23 required");')
a=s.index('if(r32(trace)!=2)throw');b=s.index('\nActualInput first(',a)
s=s[:a]+r'''auto opcode=r32(trace);bool plain=traceversion==23&&opcode==1;if(!plain&&opcode!=2)throw std::runtime_error("literal trace operation type");auto ka=r32(trace);uint32_t kb=ka;uint64_t pr;RatUnit lambda;if(plain){pr=r64(trace);}else{kb=r32(trace);pr=r64(trace);auto litem=readitem(trace);if(ka==kb||litem.word||!known_unit(litem.value))throw std::runtime_error("literal AXPY roles or known lambda");lambda=litem.value;}uint32_t pivotkey;auto pivot=literal_column(trace,pivotkey);if(pivotkey!=ka||!pivot.count(pr)||!known_unit(pivot.at(pr)))throw std::runtime_error("literal actual or constructed source pivot not knownunit");if(r32(trace)!=ns+nt-1)throw std::runtime_error("literal Gaussian multiplier role count");auto p=pivot.at(pr);
'''+s[b:]
s=s.replace('if(!hasa||!hasb||!A.count(pr)||!B.count(pr))','if(!hasa||!A.count(pr)||(!plain&&(!hasb||!B.count(pr))))').replace('literal constructed pivot differs from actual A-minus-lambda-B integer identity','literal actual/constructed pivot integer identity failed')
s=s.replace('if(stop!="one_source_axpy_plus_one_known_unit_Gauss")','if(stop!=(plain?"one_plain_known_unit_Gauss":"one_source_axpy_plus_one_known_unit_Gauss"))')
s=s.replace('PASS_INDEPENDENT_LITERAL_S21_TRACE_COMBINED_SOURCE_AXPY_UNIT_GAUSS_','PASS_INDEPENDENT_LITERAL_S21_TRACE_STREAMED_KNOWN_UNIT_GAUSS_')
s=s.replace('\\"source_axpy_operations\\":1,','\\"source_axpy_operations\\":"<<(plain?0:1)<<",').replace('<<kb<<','<<(plain?std::string("null"):std::to_string(kb))<<')
s=s.replace('<<axpychecks<<",\\"actual_Gaussian_changed_cell_ZZ_identities', '<<(plain?0:axpychecks)<<",\\"actual_plain_pivot_integer_cell_identities\\":"<<(plain?axpychecks:0)<<",\\"actual_Gaussian_changed_cell_ZZ_identities')
s=s.replace('<<axpychecks+gausschecks<<','<<gausschecks+(plain?0:axpychecks)<<')
s=s.replace('Literal elementary source AXPY, constructed actual known-unit pivot,','Literal actual source pivot or elementary source AXPY with constructed known-unit pivot,')
Path('work/7847_replay_unified_stream_S21_unit_Gauss.cpp').write_text(s);print('UNIFIED_REPLAYER_SOURCE_CREATED',hashlib.sha256(s.encode()).hexdigest())
