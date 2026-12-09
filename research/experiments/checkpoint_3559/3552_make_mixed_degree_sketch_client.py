from pathlib import Path
s=Path('work/3545_global_weight_sketch_projection.cpp').read_text();old='std::vector<uint32_t> shifts=degree?std::vector<uint32_t>{0,1,256,65536}:std::vector<uint32_t>{0};';new='std::vector<uint32_t> shifts;for(int d=0;d<=2;d++)for(int a=0;a<=d;a++)for(int b=0;b<=d-a;b++)shifts.push_back(a|(b<<8)|((d-a-b)<<16));';assert old in s;s=s.replace(old,new)
old='for(size_t si=0;si<reps.size();si++){if((baseweight+';new='for(size_t si=0;si<reps.size();si++){if(j<ns0&&source<200000&&int((reps[si]&255)+((reps[si]>>8)&255)+((reps[si]>>16)&255))>degree)continue;if((baseweight+';assert old in s;s=s.replace(old,new)
s=s.replace('std::ofstream tg(std::string(argv[2])+"_target_groups.txt");','std::ofstream sm(std::string(argv[2])+"_source_shifts.txt");for(auto m:shifts)sm<<m<<" ";sm<<"\\n";std::ofstream tg(std::string(argv[2])+"_target_groups.txt");')
s=s.replace('std::cout<<"MU6_BLOCK weight "','std::cout<<"MIXED_DEGREE raw_Pf_multiplier_degree "<<degree<<" proved_quadric_multiplier_degree 2"<<std::endl;std::cout<<"MU6_BLOCK weight "')
s=s.replace('source_coefficient_degree','raw_Pf_multiplier_degree').replace('flint_set_num_threads(1)','flint_set_num_threads(3)')
Path('work/3552_mixed_degree_weight_sketch.cpp').write_text(s)
