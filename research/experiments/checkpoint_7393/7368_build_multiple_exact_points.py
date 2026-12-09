from pathlib import Path
s=Path('work/7347_exact_rational_closed_point_matrix.cpp').read_text()
s=s.replace('if(argc!=4)return 2;', 'if(argc!=4)return 2;')
start=s.index('std::string prefix=')
end=s.index('std::set<uint64_t>words;',start)
s=s[:start]+'''std::string prefix=argv[2];
struct PointState {
 int64_t K,T; std::string final,temporary; std::unique_ptr<StreamWriter> out;
 std::array<int64_t,15> factor; std::map<Powers,std::unique_ptr<ExactQQ>>units;
 fmpz_t n,power,base,k,t,z; uint64_t nonzero=0,zero=0;
 PointState(int64_t a,int64_t b,const std::string&p,uint32_t ns,uint32_t nt):K(a),T(b){
 final=p+"_k"+std::to_string(K)+"_t"+std::to_string(T)+".bin.gz";temporary=final+".incomplete";
 if(std::filesystem::exists(final))throw std::runtime_error("freshprefixrequired");
 factor={{K,T,T-2,T-4,K*K-K*T+2*K+1,K-1,K+1,(K+5)*T-6*K+6,(5*K+1)*T+6*K-6,K-2,2*K-1,K-8,8*K-1,K-3,3*K-1}};
 for(auto f:factor)if(!f)throw std::runtime_error("inadmissiblepoint");
 fmpz_init(n);fmpz_init(power);fmpz_init(base);fmpz_init_set_si(k,K);fmpz_init_set_si(t,T);fmpz_init(z);
 out=std::make_unique<StreamWriter>(temporary);out->u32(0x41533458);out->u32(1);out->u32(K);out->u32(T);out->u32(ns);out->u32(nt);
 }
 ~PointState(){fmpz_clear(n);fmpz_clear(power);fmpz_clear(base);fmpz_clear(k);fmpz_clear(t);fmpz_clear(z);}
};
std::vector<std::unique_ptr<PointState>>points;
for(auto [K,T]:std::vector<std::pair<int64_t,int64_t>>{{5,11},{7,16},{11,19},{13,5},{17,23}})points.push_back(std::make_unique<PointState>(K,T,prefix,ns,nt));
''' + s[end:]
start=s.index('for(size_t j=0;');end=s.index('if(in.peek()',start)
s=s[:start]+'''for(size_t j=0;j<ns+nt;j++){
 uint32_t key=r32(in),count=r32(in);std::vector<std::vector<std::pair<uint64_t,std::string>>>results(points.size());
 for(size_t i=0;i<count;i++){
  auto a=readitem(in);entries++;words.insert(a.word);
  for(size_t pi=0;pi<points.size();pi++){
   auto&p=*points[pi];fmpz*values[3]={p.k,p.t,p.z};
   if(!fmpz_mpoly_evaluate_all_fmpz(p.n,a.value.n.p,values,CTX))throw std::runtime_error("exactevaluation");
   if(fmpz_is_zero(p.n)){p.zero++;continue;}
   auto at=p.units.find(a.value.e);
   if(at==p.units.end()){
    auto u=std::make_unique<ExactQQ>();
    for(size_t f=0;f<15;f++)if(a.value.e[f]){
     if(a.value.e[f]<-1000000||a.value.e[f]>1000000)throw std::runtime_error("powerbound");
     fmpz_set_si(p.base,p.factor[f]);fmpz_pow_ui(p.power,p.base,std::abs(a.value.e[f]));
     if(a.value.e[f]<0)fmpq_div_fmpz(u->q,u->q,p.power);else fmpq_mul_fmpz(u->q,u->q,p.power);
    }
    at=p.units.emplace(a.value.e,std::move(u)).first;
   }
   ExactQQ q;fmpq_mul(q.q,a.value.q,at->second->q);fmpq_mul_fmpz(q.q,q.q,p.n);char*v=fmpq_get_str(nullptr,10,q.q);results[pi].emplace_back(a.word,v);flint_free(v);p.nonzero++;
  }
 }
 for(size_t pi=0;pi<points.size();pi++){
  auto&out=*points[pi]->out;out.u32(key);out.u32(results[pi].size());
  for(auto&[word,q]:results[pi]){out.u64(word);out.str(q);}
 }
 if((j+1)%100==0)std::cout<<"EXACT_MULTIPOINT_COLUMNS "<<j+1<<std::endl;
}
''' + s[end:]
start=s.index('out.u32(words.size());',s.index('if(in.peek()'))
s=s[:start]+'''std::ofstream r(prefix+".json");
r<<"{\\"status\\":\\"PASS_EXACT_MULTIPOINT_QQ_ALL_COLUMNS_STRICT_PARENT_SHA\\",\\"sources\\":"<<ns<<",\\"targets\\":"<<nt<<",\\"rows\\":"<<words.size()<<",\\"input_entries\\":"<<entries<<",\\"input_raw_sha256\\":\\""<<inputsha<<"\\",\\"input_raw_bytes\\":"<<in.bytes()<<",\\"points\\":[";
bool first=true;
for(auto&pp:points){auto&p=*pp;auto&out=*p.out;out.u32(words.size());for(auto w:words)out.u64(w);auto sha=out.close();std::filesystem::rename(p.temporary,p.final);
 if(!first)r<<",";first=false;
 r<<"{\\"kappa\\":"<<p.K<<",\\"tau\\":"<<p.T<<",\\"cache\\":\\""<<p.final<<"\\",\\"output_raw_sha256\\":\\""<<sha<<"\\",\\"output_raw_bytes\\":"<<out.bytes<<",\\"nonzero_entries\\":"<<p.nonzero<<",\\"zero_entries\\":"<<p.zero<<"}";
}
r<<"],\\"seconds\\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count()<<",\\"scope\\":\\"Exact rational point evaluations only; not polynomial identities, module membership or classification.\\"}\\n";
std::cout<<"EXACT_MULTIPOINT_COMPLETE\\n";return 0;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
'''
Path('work/7368_multiple_exact_QQ_points.cpp').write_text(s)
