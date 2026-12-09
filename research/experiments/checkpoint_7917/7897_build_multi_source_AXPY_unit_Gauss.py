from pathlib import Path
s=Path('work/7839_stream_S21_source_AXPY_unit_Gauss.cpp').read_text().replace('argc!=9','argc!=8')
a=s.index('uint32_t ka=');b=s.index('std::string prefix=',a)
s=s[:a]+'''uint32_t ka=std::stoul(argv[6]);uint64_t pr=std::stoull(argv[7]);'''+s[b:]
a=s.index('ActualInput scalar(');b=s.index('\nActualInput first',a)
s=s[:a]+'''ActualInput scalar(argv[2]);if(scalar.version!=21||scalar.ns||!scalar.nt||scalar.nt>64)throw std::runtime_error("literal donor scalar context bounded1to64");std::map<uint32_t,RatUnit>donors;uint64_t scalarentries=0;for(size_t j=0;j<scalar.nt;j++){uint32_t key;auto col=scalar.read(key,scalarentries);if(key==ka||col.size()!=1||!col.count(0)||!donors.emplace(key,col.at(0)).second)throw std::runtime_error("distinct literal donor keys and nonzero R coefficients required");}auto lsha=scalar.finish();if(lsha!=argv[5])throw std::runtime_error("full donor literal RAW SHA");''' +s[b:]
s=s.replace('Column A,B;bool hasA=false,hasB=false;','Column A;bool hasA=false;std::map<uint32_t,Column>B;').replace('key==ka||key==kb','key==ka||donors.count(key)').replace('B=std::move(c);hasB=true;','B.emplace(key,std::move(c));')
a=s.index('if(!hasA||');b=s.index('\nif(!pivot.count',a)
s=s[:a]+'''if(!hasA||B.size()!=donors.size()||!A.count(pr))throw std::runtime_error("actual source A/donor roles or pivot row absent");Column pivot=A;for(auto&[key,lambda]:donors)for(auto&[w,b]:B.at(key)){auto t=multiply(lambda,b);auto it=pivot.find(w);if(it==pivot.end())pivot.emplace(w,negate(t));else{auto v=add_or_subtract(it->second,t,true);if(nonzero(v))it->second=std::move(v);else pivot.erase(it);}}''' +s[b:]
s=s.replace('for(auto&[w,b]:B)awords.insert(w);','for(auto&[key,col]:B)for(auto&[w,b]:col)awords.insert(w);').replace('if(B.count(w))sum.push_back(multiply(lambda,B.at(w)));','for(auto&[key,lambda]:donors)if(B.at(key).count(w))sum.push_back(multiply(lambda,B.at(key).at(w)));')
s=s.replace('trace.u32(22)','trace.u32(27)').replace('trace.u32(2);trace.u32(ka);trace.u32(kb);trace.u64(pr);trace.item(0,lambda);','trace.u32(3);trace.u32(ka);trace.u64(pr);trace.u32(donors.size());for(auto&[key,lambda]:donors){trace.u32(key);trace.item(0,lambda);}')
s=s.replace('one_source_axpy_plus_one_known_unit_Gauss','multi_source_axpy_plus_one_known_unit_Gauss')
s=s.replace('<<kb','<<"null"').replace('\\\"source_axpy_operations\\\":1,','\\\"source_axpy_operations\\\":"<<donors.size()<<",').replace('\\\"source_b\\\":','\\\"source_b\\\":')
s=s.replace('CANDIDATE_STREAMED_S21_SOURCE_AXPY_PLUS_UNIT_GAUSS','CANDIDATE_STREAMED_S21_MULTI_SOURCE_AXPY_PLUS_UNIT_GAUSS')
Path('work/7897_stream_S21_multi_source_AXPY_unit_Gauss.cpp').write_text(s)
s=Path('work/7840_replay_stream_S21_source_AXPY_unit_Gauss.cpp').read_text().replace('r32(trace)!=22','r32(trace)!=27').replace('version22','version27')
a=s.index('if(r32(trace)!=2)');b=s.index('uint32_t pivotkey;',a)
s=s[:a]+'''if(r32(trace)!=3)throw std::runtime_error("multi source AXPY marker");auto ka=r32(trace);auto pr=r64(trace);auto nd=r32(trace);if(!nd||nd>64)throw std::runtime_error("bounded donor count");std::map<uint32_t,RatUnit>donors;for(size_t j=0;j<nd;j++){auto key=r32(trace);auto lit=readitem(trace);if(key==ka||lit.word||!donors.emplace(key,lit.value).second)throw std::runtime_error("distinct literal donor source roles");}''' +s[b:]
s=s.replace('Column A,B;bool hasa=false,hasb=false;','Column A;std::map<uint32_t,Column>B;bool hasa=false;').replace('key==ka||key==kb','key==ka||donors.count(key)').replace('B=std::move(c);hasb=true;','B.emplace(key,std::move(c));')
a=s.index('if(!hasa||');b=s.index('std::set<uint64_t>awords;',a)
s=s[:a]+'''if(!hasa||B.size()!=donors.size()||!A.count(pr))throw std::runtime_error("actual source A/donor roles or row absent");'''+s[b:]
s=s.replace('for(auto&[w,a]:B)awords.insert(w);','for(auto&[key,col]:B)for(auto&[w,a]:col)awords.insert(w);').replace('if(B.count(w))sum.push_back(multiply(lambda,B.at(w)));','for(auto&[key,lambda]:donors)if(B.at(key).count(w))sum.push_back(multiply(lambda,B.at(key).at(w)));')
s=s.replace('one_source_axpy_plus_one_known_unit_Gauss','multi_source_axpy_plus_one_known_unit_Gauss').replace('<<kb','<<"null"').replace('\\\"source_axpy_operations\\\":1,','\\\"source_axpy_operations\\\":"<<donors.size()<<",').replace('PASS_INDEPENDENT_LITERAL_S21_TRACE_COMBINED_SOURCE_AXPY_UNIT_GAUSS_','PASS_INDEPENDENT_LITERAL_S21_TRACE_MULTI_SOURCE_AXPY_UNIT_GAUSS_')
Path('work/7898_replay_restore_S21_multi_source_AXPY_unit_Gauss.cpp').write_text(s)
