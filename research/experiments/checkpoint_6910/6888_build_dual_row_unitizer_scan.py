from pathlib import Path
s=Path('work/6852_exact_large_sparse_row_reduction.cpp').read_text()
a=s.index('std::ifstream groups(argv[2]);')
s=s[:a]+r'''
 std::string prefix=argv[2];double budget=std::stod(argv[3]);std::vector<uint64_t>words(allrows.begin(),allrows.end());std::map<uint64_t,uint32_t>rowid;for(uint32_t i=0;i<words.size();i++)rowid[words[i]]=i;
 struct Pool{uint32_t j;std::vector<RowEntry>entries;};std::vector<Pool>pools;
 for(uint32_t j=0;j<ns;j++){bool has_unit=false;Pool pool;pool.j=j;for(auto&[word,a]:cols[j]){if(known_unit(a)){has_unit=true;break;}if(fmpz_mpoly_length(a.n.p,CTX)>64)continue;bool duplicate=false;for(auto&b:pool.entries)if(fmpz_mpoly_equal(a.n.p,b.value.n.p,CTX)){duplicate=true;break;}if(duplicate)continue;RowEntry e;e.key=rowid[word];e.value=a;pool.entries.push_back(std::move(e));}
 if(has_unit||pool.entries.size()<2)continue;std::sort(pool.entries.begin(),pool.entries.end(),[](auto&a,auto&b){return std::make_pair(fmpz_mpoly_length(a.value.n.p,CTX),a.key)<std::make_pair(fmpz_mpoly_length(b.value.n.p,CTX),b.key);});if(pool.entries.size()>32)pool.entries.resize(32);if(numerator_monomials(pool.entries).size()<=512)pools.push_back(std::move(pool));}
 std::sort(pools.begin(),pools.end(),[](auto&a,auto&b){auto ma=numerator_monomials(a.entries).size(),mb=numerator_monomials(b.entries).size();return std::make_tuple(int64_t(ma)-int64_t(a.entries.size()),ma,a.j)<std::make_tuple(int64_t(mb)-int64_t(b.entries.size()),mb,b.j);});
 std::cout<<"DUAL_POOLS_READY "<<pools.size()<<" seconds "<<elapsed()<<std::endl;size_t tried=0,found=0;
 for(auto&pool:pools){if(elapsed()>budget)break;auto w=exact_row_monomial_span(pool.entries);tried++;if(!w.found)continue;std::string name=prefix+"_candidate_"+std::to_string(found);std::ofstream weights(name+"_weights.txt");weights<<keys[pool.j]<<" "<<w.monomial<<" "<<w.nonzero_weights<<"\n";
 uint64_t dest=0,mass=0;for(size_t i=0;i<pool.entries.size();i++)if(nonzero(w.source_weights[i])){uint64_t word=words[pool.entries[i].key];weights<<word<<" "<<unit_qq_string(w.source_weights[i]);for(auto e:w.source_weights[i].e)weights<<" "<<e;weights<<"\n";if(rowmass[word]>=mass){mass=rowmass[word];dest=word;}}weights.close();
 std::ofstream report(name+".json");report<<"{\"status\":\"EXACT_DUAL_ROW_UNITIZER_CANDIDATE_NOT_APPLIED\",\"source_key\":"<<keys[pool.j]<<",\"suggested_destination_row\":"<<dest<<",\"weights\":\""<<name<<"_weights.txt\",\"witness_internal_row_ids\":"<<row_witness_json(keys[pool.j],pool.entries,w)<<",\"scope\":\"QQ numerator identity and known unit weights only. Full augmented GL row transform, target checks and fill preview still required.\"}\n";
 std::cout<<"DUAL_ROW_UNITIZER_FOUND source "<<keys[pool.j]<<" weights "<<w.nonzero_weights<<" destination "<<dest<<" seconds "<<elapsed()<<std::endl;if(++found>=4)break;}
 std::ofstream summary(prefix+"_summary.json");summary<<"{\"status\":\"DUAL_ROW_UNITIZER_BOUNDED_SEARCH_ONLY\",\"input\":\""<<argv[1]<<"\",\"pools\":"<<pools.size()<<",\"tried\":"<<tried<<",\"candidates\":"<<found<<",\"seconds\":"<<elapsed()<<",\"no_matrix_changed\":true}\n";return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
'''
Path('work/6888_exact_dual_row_unitizer_scan.cpp').write_text(s)
