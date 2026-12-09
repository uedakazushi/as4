from pathlib import Path
s=Path('work/3562_degree2_sketch_client.cpp').read_text()
s=s.replace('if(monweight(m)==0)tshifts.push_back(m);','tshifts.push_back(m);')
s=s.replace('std::vector<int> targetgroups;','std::vector<int> targetgroups;std::vector<uint32_t> targetmons;')
s=s.replace('if(si==0)targetgroups.push_back(j-ns0);selectedGroup=j-ns0;','targetgroups.push_back(j-ns0);targetmons.push_back(reps[si]);selectedGroup=j-ns0;')
s=s.replace('nt!=targetgroups.size()*tshifts.size()','nt!=targetgroups.size()')
s=s.replace('for(auto g:targetgroups)tg<<g<<" ";tg<<"\\n";','for(size_t k=0;k<targetgroups.size();k++)tg<<targetgroups[k]<<" "<<targetmons[k]<<"\\n";')
s=s.replace('"multiplier_weight0_degree "','"multiplier_ALL_WEIGHTS_degree "')
Path('work/3568_crossweight_target_client.cpp').write_text(s)
