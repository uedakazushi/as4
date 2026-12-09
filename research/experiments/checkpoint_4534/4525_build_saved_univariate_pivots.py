from pathlib import Path
s=Path('code/native_univariate_QQ_sparse.cpp').read_text()
s=s.replace('magic!=0x4153344B','magic!=0x4153344B&&magic!=0x4153344C')
s=s.replace('if(m>>8)throw std::runtime_error("expected univariate exponent");','if(magic!=0x4153344C&&(m>>8))throw std::runtime_error("expected univariate exponent");')
s=s.replace('ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};','ulong exp[3]={magic==0x4153344C?m:(m&255),0,0};')
s=s.replace('std::vector<std::pair<uint32_t,uint64_t>>pivots;','std::vector<std::pair<uint32_t,uint64_t>>pivots;std::vector<Col> saved;')
s=s.replace('Col&pivot=*cols[pc];Pol p=pivot.at(pr);','Col&pivot=*cols[pc];Pol p=pivot.at(pr);saved.push_back(pivot);')
s=s.replace('if(all){reason=','if(all && nt>0){reason=')
extra='''std::ofstream pv(std::string(argv[2])+"_pivot_rows.bin",std::ios::binary);auto p32=[&](uint32_t v){pv.write((char*)&v,4);};auto p64=[&](uint64_t v){pv.write((char*)&v,8);};p32(0x41535056);p32(pivots.size());
 for(size_t ii=0;ii<pivots.size();ii++){p64(pivots[ii].second);p32(saved[ii].size());for(auto&[r,a]:saved[ii]){p64(vkeys[r]);slong n=fmpz_mpoly_length(a.p,CTX);p32(n);for(slong k=0;k<n;k++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,a.p,k,CTX);if(e[1]||e[2])throw std::runtime_error("not univariate saved pivot");p32(e[0]);fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);char*cs=fmpz_get_str(nullptr,10,tmp);std::string coeff(cs);flint_free(cs);p32(coeff.size());pv.write(coeff.data(),coeff.size());}}}pv.close();
'''
s=s.replace(' std::ofstream seq(', ' '+extra+' std::ofstream seq(')
s=s.replace('w32(0x4153344B);','w32(0x4153344C);')
s=s.replace('if(e[0]>=256||e[1]>=256||e[2]>=256)throw std::runtime_error("exponent overflow");w32(e[0]|(e[1]<<8)|(e[2]<<16));','if(e[1]||e[2])throw std::runtime_error("not univariate state");w32(e[0]);')
Path('work/4525_native_saved_pivots.cpp').write_text(s)
print('SAVED_PIVOT_NATIVE_SOURCE_READY')
