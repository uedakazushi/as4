from pathlib import Path
s=Path('work/6927_known_factor_completion_prefix.cpp').read_text().replace('#include <set>','#include <set>\n#include <filesystem>',1)
a=s.index(' As4GzipOutput compact(prefix+"_factorized.bin.gz");')
s=s[:a]+r'''
 // Save the exact operator trace BEFORE expensive serialization. This is not a valid matrix checkpoint until export succeeds.
 {std::ofstream pv(prefix+"_pivots.txt");pv<<0<<" "<<pivots.size()<<"\n";for(auto[key,word]:pivots)pv<<key<<" "<<word<<"\n";if(!pv)throw std::runtime_error("pre-export pivot trace failed");}
 {std::ofstream pre(prefix+"_pre_export_arithmetic_checkpoint.json");pre<<"{\"status\":\"EXACT_ARITHMETIC_PREFIX_OPERATORS_SAVED_MATRIX_EXPORT_PENDING_NOT_A_VALID_RESUME_BINARY\",\"input\":\""<<argv[1]<<"\",\"completed_unit_pivots\":"<<pivots.size()<<",\"completion_events\":"<<completion_count<<",\"active_sources\":"<<active_sources<<",\"only_uniform_R13_membership_conclusions_authorized\":true,\"seconds_before_export\":"<<elapsed()<<"}\n";if(!pre)throw std::runtime_error("pre-export arithmetic report failed");}
 std::cout<<"EXACT_PREFIX_OPERATORS_SAVED_BEFORE_EXPORT pivots "<<pivots.size()<<" completions "<<completion_count<<" active_sources "<<active_sources<<" seconds "<<elapsed()<<std::endl;
 std::string final_compact=prefix+"_factorized.bin.gz",temporary_compact=final_compact+".incomplete";if(std::filesystem::exists(final_compact))throw std::runtime_error("output prefix already has a completed matrix; choose a fresh prefix");
''' +s[a:]
s=s.replace('As4GzipOutput compact(prefix+"_factorized.bin.gz");','As4GzipOutput compact(temporary_compact);',1)
s=s.replace('compact.close();if(!compact)throw std::runtime_error("compact output failure");','compact.close();if(!compact)throw std::runtime_error("compact output failure");std::filesystem::rename(temporary_compact,final_compact);',1)
s=s.replace('<<",\\\"initial_sources\\\":"<<ns','<<",\\\"only_uniform_R13_membership_conclusions_authorized\\\":true,\\\"initial_sources\\\":"<<ns',1)
Path('work/6951_export_resilient_known_factor_prefix.cpp').write_text(s)
