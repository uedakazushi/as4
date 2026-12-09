from pathlib import Path
s=Path('work/3605_parallel_univariate_fractionfree.cpp').read_text()
a=s.index('uint64_t divisions=0,updates=0;')
s=s[:a]+'''std::vector<std::pair<uint32_t,uint64_t>>replay;std::unordered_map<uint32_t,uint32_t>keyindex;for(uint32_t j=0;j<keys.size();j++)keyindex[keys[j]]=j;if(argc>4){std::ifstream sf(argv[4]);uint32_t key;uint64_t vk;while(sf>>key>>vk)replay.emplace_back(key,vk);if(replay.empty())throw std::runtime_error("empty pivot replay");}size_t replaypos=0;
'''+s[a:]
a=s.index(' for(uint32_t j=0;j<ns;j++)if(cols[j]');b=s.index(' if(!found)break;',a)
scan=s[a:b]
s=s[:a]+''' if(argc>4){if(replaypos>=replay.size())break;auto [key,vk]=replay[replaypos++];if(!keyindex.count(key)||!ids.count(vk))throw std::runtime_error("missing replay source/monomial");pc=keyindex.at(key);pr=ids.at(vk);if(pc>=ns||!cols[pc]||!cols[pc]->count(pr))throw std::runtime_error("invalid prescribed pivot");found=true;}else{
'''+scan+' }\n'+s[b:]
s=s.replace('std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);','long maxdeg=0,maxbits=0;size_t finalentries=0;std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);')
s=s.replace('if(cols[j])for(auto&[r,a]:*cols[j]){w64(vkeys[r]);','if(cols[j])for(auto&[r,a]:*cols[j]){maxdeg=std::max(maxdeg,fmpz_poly_degree(a.p));maxbits=std::max(maxbits,std::abs(fmpz_poly_max_bits(a.p)));finalentries++;w64(vkeys[r]);')
s=s.replace('state.close();if(!state)throw std::runtime_error("checkpoint write failed");','state.close();if(!state)throw std::runtime_error("checkpoint write failed");std::ofstream stats(std::string(argv[2])+"_stats.json");stats<<"{\\"max_parameter_degree\\":"<<maxdeg<<",\\"max_integer_coefficient_bits\\":"<<maxbits<<",\\"remaining_entries\\":"<<finalentries<<",\\"recorded_nonconstant_factors\\":"<<nonconstantfactors.size()<<",\\"prescribed_replay\\":"<<(argc>4?"true":"false")<<"}\\n";')
Path('work/3606_exact_univariate_checkpoint_replay.cpp').write_text(s)
