from pathlib import Path
s=Path('work/3901_multivariate_fractionfree_discovery.cpp').read_text().replace('nmod_mpoly','fmpz_mpoly').replace('GF_FRACTIONFREE','EXACT_QQ_FRACTIONFREE');s=s.replace('fmpz_mpoly_is_ui(a.p,CTX)&&fmpz_mpoly_get_ui(a.p,CTX)==1','fmpz_mpoly_is_one(a.p,CTX)')
s=s.replace('if(argc<4)return 2','if(argc<5)return 2')
old='if(r32(f)!=0x4153344D)throw std::runtime_error("bad magic");uint32_t prime=r32(f),ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX,prime);'
new='uint32_t magic=r32(f);if(magic!=0x4153344A&&magic!=0x4153344B)throw std::runtime_error("bad ZZ magic");r32(f);uint32_t ns=r32(f),nt=r32(f);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);fmpz_t tmp;fmpz_init(tmp);'
assert old in s;s=s.replace(old,new)
old='uint32_t m=r32(f),co=r32(f);ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};fmpz_mpoly_set_coeff_ui_ui(a.p,co,exp,CTX);'
new='uint32_t m=r32(f);if(magic==0x4153344A){int64_t co=(int64_t)r64(f);fmpz_set_si(tmp,co);}else{uint32_t len=r32(f);std::string ss(len,0);f.read(ss.data(),len);if(!f||fmpz_set_str(tmp,ss.c_str(),10))throw std::runtime_error("bad integer coefficient");}ulong exp[3]={m&255,(m>>8)&255,(m>>16)&255};fmpz_mpoly_set_coeff_fmpz_ui(a.p,tmp,exp,CTX);'
assert old in s;s=s.replace(old,new)
old='std::string reason="NO_SOURCE_PIVOTS";'
new='std::string reason="REPLAY_PREFIX_COMPLETE_NOT_NECESSITY";std::ifstream prescribed(argv[4]);uint32_t discoveryprime,totalsteps;prescribed>>discoveryprime>>totalsteps;std::unordered_map<uint32_t,uint32_t>sourcepos;for(uint32_t j=0;j<ns;j++)sourcepos[keys[j]]=j;'
assert old in s;s=s.replace(old,new)
a=s.index('while(seconds()<budget){bool found=');b=s.index('Col&pivot=*cols[pc];',a)
s=s[:a]+'''while(seconds()<budget){if(pivots.size()>=totalsteps)break;uint32_t sk;uint64_t rk;if(!(prescribed>>sk>>rk))throw std::runtime_error("short pivot sequence");uint32_t pc=sourcepos.at(sk),pr=ids.at(rk);if(!cols[pc]||!cols[pc]->count(pr)||!nz(cols[pc]->at(pr)))throw std::runtime_error("prescribed QQ pivot vanished");'''+s[b:]
s=s.replace('ALL_TARGETS_ZERO_GF_ONLY','ALL_TARGETS_ZERO_EXACT_QQ_RATIONAL_FUNCTION_MEMBERSHIP')
s=s.replace('seq<<prime<<','seq<<discoveryprime<<').replace('w32(0x4153344D);w32(prime);','w32(0x4153344B);w32(0);')
old='w32(fmpz_mpoly_get_term_coeff_ui(a.p,k,CTX));'
new='fmpz_mpoly_get_term_coeff_fmpz(tmp,a.p,k,CTX);char*cs=fmpz_get_str(nullptr,10,tmp);std::string coeff(cs);flint_free(cs);w32(coeff.size());state.write(coeff.data(),coeff.size());'
assert old in s;s=s.replace(old,new)
old='return 0;\n }catch'
new='std::ofstream report(std::string(argv[2])+"_report.json");report<<"{\\"status\\":\\""<<reason<<"\\",\\"exact_QQ_pivots\\":"<<pivots.size()<<",\\"seconds\\":"<<seconds()<<",\\"target_rows\\":[";for(uint32_t j=ns;j<cols.size();j++)report<<(j==ns?"":",")<<cols[j]->size();report<<"]}\\n";return 0;\n }catch'
assert old in s;s=s.replace(old,new)
Path('work/3906_global_QQ_fractionfree_replay.cpp').write_text('#include <flint/fmpz.h>\n'+s)
print('PREPARED_EXACT_QQ_REPLAY')
