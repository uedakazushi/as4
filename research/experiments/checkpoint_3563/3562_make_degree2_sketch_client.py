from pathlib import Path
s=Path('work/3545_global_weight_sketch_projection.cpp').read_text();s=s.replace('degree>1','degree>2').replace('source degree must be0or1','source degree must be0or1or2')
a=s.index('std::vector<uint32_t> shifts=');b=s.index('int targetdegree=',a)
s=s[:a]+'''std::vector<uint32_t> shifts;for(int d=0;d<=degree;d++)for(int a=0;a<=d;a++)for(int b=0;b<=d-a;b++)shifts.push_back(a|(b<<8)|((d-a-b)<<16));'''+s[b:]
s=s.replace('nmod_mat_t ORIGINAL;nmod_mat_init_set(ORIGINAL,M);','')
a=s.index(' nmod_mat_t TR;');b=s.index(' uint32_t candidates=',a);s=s[:a]+s[b:]
s=s.replace('flint_set_num_threads(1)','flint_set_num_threads(3)')
s=s.replace('std::ofstream tg(std::string(argv[2])+"_target_groups.txt");','std::ofstream sm(std::string(argv[2])+"_source_shifts.txt");for(auto m:shifts)sm<<m<<" ";sm<<"\\n";std::ofstream tg(std::string(argv[2])+"_target_groups.txt");')
Path('work/3562_degree2_sketch_client.cpp').write_text(s)
