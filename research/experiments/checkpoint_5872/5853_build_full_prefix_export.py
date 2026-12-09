from pathlib import Path
s=Path('code/global_first_I_fresh_monomial_prefix.cpp').read_text();needle=' std::ifstream selection(argv[5]);';assert needle in s
insert=r'''
 if(argc>7){
 std::ofstream full(argv[7],std::ios::binary);if(!full)throw std::runtime_error("cannot write full residual");
 auto w32=[&](uint32_t v){full.write((char*)&v,4);};auto w64=[&](uint64_t v){full.write((char*)&v,8);};w32(0x4153344B);w32(0);w32(active);w32(nt);size_t terms=0;
 for(uint32_t j=0;j<cols.size();j++)if(cols[j]){
 w32(keys[j]);Col&col=*cols[j];std::vector<std::pair<uint64_t,uint32_t>>order;for(auto&[row,p]:col)order.emplace_back(vkeys[row],row);std::sort(order.begin(),order.end());w32(order.size());
 for(auto[rowkey,row]:order){Pol&poly=col.at(row);w64(rowkey);slong len=fmpz_mpoly_length(poly.p,CTX);w32(len);terms+=len;
 for(slong k=0;k<len;k++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,poly.p,k,CTX);if(ex[0]>255||ex[1]>255||ex[2]>255)throw std::runtime_error("full exponent overflow");w32(ex[0]|(ex[1]<<8)|(ex[2]<<16));fmpz_mpoly_get_term_coeff_fmpz(tmp,poly.p,k,CTX);char*text=fmpz_get_str(nullptr,10,tmp);std::string co(text);flint_free(text);w32(co.size());full.write(co.data(),co.size());}}
 }full.close();if(!full)throw std::runtime_error("full export failed");std::cout<<"ALL837_ORIGINAL_RESIDUAL_SOURCES_EXPORTED terms "<<terms<<" seconds "<<seconds()<<std::endl;
 }
'''
s=s.replace(needle,insert+needle);Path('work/5853_double_surface_full_prefix.cpp').write_text(s)
