from pathlib import Path
s=Path('work/7045_fixed_kappa3_six_unit_prefix.cpp').read_text()
s=s.replace('void primitive(Col&c,Unit*u){','void primitive(Col&c,Unit*u,Unit*local=nullptr){').replace('if(u)u->apply(h,true);','if(u)u->apply(h,true);if(local)local->apply(h,true);').replace('if(u)u->apply(common,true);','if(u)u->apply(common,true);if(local)local->apply(common,true);')
helpers=r'''
void tw32(std::ostream&f,uint32_t x){f.write((char*)&x,4);}
void tw64(std::ostream&f,uint64_t x){f.write((char*)&x,8);}
void tstr(std::ostream&f,const std::string&s){tw32(f,s.size());f.write(s.data(),s.size());}
void tunit(std::ostream&f,const Unit&u){char*t=fmpq_get_str(nullptr,10,u.c);tstr(f,t);flint_free(t);for(auto e:u.powers)f.write((char*)&e,8);}
void tpoly(std::ostream&f,const Pol&p){slong n=fmpz_mpoly_length(p.p,CTX);tw32(f,n);fmpz_t z;fmpz_init(z);for(slong i=0;i<n;i++){ulong ex[3];fmpz_mpoly_get_term_exp_ui(ex,p.p,i,CTX);if(ex[0]>255||ex[1]||ex[2])throw std::runtime_error("trace must be truly univariate");tw32(f,ex[0]);fmpz_mpoly_get_term_coeff_fmpz(z,p.p,i,CTX);char*t=fmpz_get_str(nullptr,10,z);tstr(f,t);flint_free(t);}fmpz_clear(z);}
struct TraceUpdate{uint32_t key;Unit norm;Pol p1,a1;};
'''
s=s.replace('int main(int argc,char**argv)',helpers+'\nint main(int argc,char**argv)')
s=s.replace('if(argc<4){','if(argc<5){')
old='for(uint32_t j=0;j<cols.size();j++)primitive(*cols[j],scales[j].get());'
new='As4GzipOutput trace(std::string(argv[2])+"_operator_trace.dat.gz.incomplete");tw32(trace,0x41533441);tw32(trace,1);tw32(trace,ns);tw32(trace,nt);for(uint32_t j=0;j<cols.size();j++){Unit local;primitive(*cols[j],scales[j].get(),&local);tw32(trace,keys[j]);tunit(trace,local);}'
assert old in s;s=s.replace(old,new)
old='std::vector<std::pair<uint32_t,uint64_t>>pivots;';assert old in s;s=s.replace(old,'if(!prescribed)throw std::runtime_error("operator trace requires prescribed prefix");tw32(trace,expected);'+old)
s=s.replace('std::exception_ptr update_error;std::mutex update_error_mutex;','std::vector<std::unique_ptr<TraceUpdate>>updates(affected.size());std::exception_ptr update_error;std::mutex update_error_mutex;')
old='primitive(c,scales[j].get());}catch';new='auto record=std::make_unique<TraceUpdate>();record->key=keys[j];record->p1=p1;record->a1=a1;primitive(c,scales[j].get(),&record->norm);updates[ai]=std::move(record);}catch';assert old in s;s=s.replace(old,new)
old='if(update_error)std::rethrow_exception(update_error);';new='if(update_error)std::rethrow_exception(update_error);tw32(trace,keys[pc]);tw64(trace,wordkeys[pr]);uint32_t count=0;for(auto&u:updates)if(u)count++;tw32(trace,count);for(auto&u:updates)if(u){tw32(trace,u->key);tunit(trace,u->norm);tpoly(trace,u->p1);tpoly(trace,u->a1);}'
s=s.replace(old,new)
old='std::ofstream report(prefix+"_report.json");';new='trace.close();if(!trace)throw std::runtime_error("operator trace gzip failure");if(std::rename((prefix+"_operator_trace.dat.gz.incomplete").c_str(),(prefix+"_operator_trace.dat.gz").c_str()))throw std::runtime_error("operator trace rename failure");'+old
assert old in s;s=s.replace(old,new)
Path('work/7087_six_unit_prefix_with_operator_trace.cpp').write_text('// Every actual column update recorded for reverse witness lifting; no prefix assumption in final original-row checker.\n'+s)
