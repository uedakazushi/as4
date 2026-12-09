from pathlib import Path
s=Path('work/7345_stream_augmented_row_verifier_with_counters.cpp').read_text().replace('#include <iostream>','#include <iostream>\n#include <omp.h>')
s=s.replace('columns++;for(size_t id=0;id<rs.size();id++){', 'columns++;std::vector<std::string>errors(rs.size());\n#pragma omp parallel for schedule(dynamic,1)\nfor(long id=0;id<(long)rs.size();id++){try{')
a='r.valid=false;r.first_failure=key;if(saved.insert(key).second)';b='r.valid=false;r.first_failure=key;\n#pragma omp critical(as4_counter_snapshot)\n{if(saved.insert(key).second)';assert a in s;s=s.replace(a,b)
a='std::cout<<"ACTUAL_COUNTEREXAMPLE relation "<<id<<" key "<<key<<std::endl;continue;';b='std::cout<<"ACTUAL_COUNTEREXAMPLE relation "<<id<<" key "<<key<<std::endl;}continue;';assert a in s;s=s.replace(a,b)
a='r.negatives++;}}\n if(std::none_of';b='r.negatives++;}}catch(const std::exception&e){errors[id]=e.what();}}for(auto&e:errors)if(!e.empty())throw std::runtime_error(e);\n if(std::none_of';assert a in s;s=s.replace(a,b)
Path('work/7408_parallel_augmented_row_verifier.cpp').write_text(s)
s=Path('work/7349_row_verifier_counter_snapshot_controls.py').read_text().replace('work/7345_stream_augmented_row_verifier_with_counters','work/7408_parallel_augmented_row_verifier').replace('7349_','7408_');Path('work/7408_parallel_row_verifier_controls.py').write_text(s)
