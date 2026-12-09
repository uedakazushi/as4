from pathlib import Path
for old,new in [('work/4425_source_surjection_checked.cpp','work/4451_initial_prefix_record.cpp'),('work/4427_source_surjection_degree_first.cpp','work/4451_degree_prefix_record.cpp')]:
 s=Path(old).read_text();needle='std::vector<std::pair<uint32_t,uint64_t>>pivots;';assert needle in s;s=s.replace(needle,needle+'std::ofstream operations(std::string(argv[2])+"_operations.txt");')
 needle='uint32_t discoveryprime=0,totalsteps=ns;';assert needle in s;s=s.replace(needle,'uint32_t discoveryprime=0,totalsteps=argc>5?uint32_t(std::stoul(argv[5])):ns;')
 needle='auto dq=quotient_step(a,b);';assert needle in s;s=s.replace(needle,'operations<<"E "<<keys[ca]<<" "<<keys[cb]<<" "<<vkeys[pr]<<"\\n";'+needle)
 needle='if(!allowed_unit(p))throw std::runtime_error("pivot is not a D-unit");';assert needle in s;s=s.replace(needle,needle+'operations<<"P "<<keys[pc]<<" "<<vkeys[pr]<<"\\n";')
 Path(new).write_text(s)
