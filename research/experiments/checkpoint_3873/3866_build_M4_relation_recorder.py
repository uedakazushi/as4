from pathlib import Path
s=Path('code/exact_univariate_polynomial_module_elimination.cpp').read_text()
s=s.replace('std::tuple<uint64_t,long,size_t,uint32_t,uint32_t>best','std::tuple<int,uint64_t,long,size_t,uint32_t,uint32_t>best').replace('std::make_tuple(cost,d,n,j,r)','std::make_tuple(((vkeys[r]>>44)&15)?1:0,cost,d,n,j,r)')
needle='uint64_t divisions=0,updates=0;';assert needle in s
setup=r'''std::ofstream rel(std::string(argv[2])+"_pivot_relations.bin",std::ios::binary);auto rw32=[&](uint32_t v){rel.write((char*)&v,4);};auto rw64=[&](uint64_t v){rel.write((char*)&v,8);};rw32(0x4D345251);
''';s=s.replace(needle,setup+needle)
needle='Col&pivot=*cols[pc];Z p=pivot.at(pr);';assert needle in s
record=r'''Col&pivot=*cols[pc];rw64(vkeys[pr]);rw32(pivot.size());for(auto&item:pivot){rw64(vkeys[item.first]);char*cs=fmpz_poly_get_str(item.second.p);std::string co(cs);flint_free(cs);rw32(co.size());rel.write(co.data(),co.size());}Z p=pivot.at(pr);''';s=s.replace(needle,record).replace('if(all)break;','/* Source-span recorder continues even if the dummy target is zero. */')
needle='auto counts=targetcounts();';assert needle in s
rank=r'''rel.close();size_t activeleft=0,entriesleft=0;for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty()){activeleft++;entriesleft+=cols[j]->size();}std::ofstream rankprofile(std::string(argv[2])+"_rank_profile.json");rankprofile<<"{\"pivots\":"<<pivots<<",\"remaining_nonzero_source_columns\":"<<activeleft<<",\"remaining_source_entries\":"<<entriesleft<<",\"partial_pivot\":"<<(partial?"true":"false")<<",\"seconds\":"<<seconds()<<"}\n";
''';s=s.replace(needle,rank+needle);Path('work/3866_M4_relation_recorder.cpp').write_text(s)
