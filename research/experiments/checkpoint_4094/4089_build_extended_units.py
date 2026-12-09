from pathlib import Path
s=Path('work/4088_univariate_module_elimination.cpp').read_text();a=s.index('int main(')
fun=r'''
bool synthesize(std::vector<std::unique_ptr<Col>>&cols,U ns,U nr,std::vector<std::unordered_set<U>>&graph,std::ofstream&journal,const std::vector<U>&keys,const std::vector<uint64_t>&rowkeys){
 std::vector<U>rows;for(U r=0;r<nr;r++){bool has=false;for(U j:graph[r])if(j<ns){has=true;break;}if(has)rows.push_back(r);}
 std::sort(rows.begin(),rows.end(),[&](U a,U b){return std::make_pair(graph[a].size(),a)<std::make_pair(graph[b].size(),b);});
 for(U r:rows){std::vector<U>ids;for(U j:graph[r])if(j<ns&&cols[j]&&cols[j]->count(r))ids.push_back(j);if(ids.empty())continue;
 std::sort(ids.begin(),ids.end(),[&](U a,U b){return std::make_tuple(fmpq_poly_degree(cols[a]->at(r).p),cols[a]->size(),a)<std::make_tuple(fmpq_poly_degree(cols[b]->at(r).p),cols[b]->size(),b);});U pc=ids[0];P g=cols[pc]->at(r);std::vector<U>steps;
 for(U j:ids){if(j==pc)continue;P d;fmpq_poly_gcd(d.p,g.p,cols[j]->at(r).p);if(fmpq_poly_degree(d.p)<fmpq_poly_degree(g.p)){steps.push_back(j);g=std::move(d);if(fmpq_poly_degree(g.p)==0)break;}}
 if(fmpq_poly_degree(g.p)!=0)continue;
 for(U j:steps){Col&A=*cols[pc];Col&B=*cols[j];P av=A.at(r),bv=B.at(r),d,ss,tt;fmpq_poly_xgcd(d.p,ss.p,tt.p,av.p,bv.p);P test=mul(ss,av),more=mul(tt,bv);fmpq_poly_add(test.p,test.p,more.p);if(!fmpq_poly_equal(test.p,d.p))throw std::runtime_error("unit synthesis Bezout");P bd=exactdiv(bv,d),ad=neg(exactdiv(av,d));Col newA=combine(ss,A,tt,B),newB=combine(bd,A,ad,B);if(newB.count(r)||!fmpq_poly_equal(newA.at(r).p,d.p))throw std::runtime_error("unit synthesis unimodularity");for(auto&[rr,c]:A)graph[rr].erase(pc);for(auto&[rr,c]:B)graph[rr].erase(j);A=std::move(newA);B=std::move(newB);for(auto&[rr,c]:A)graph[rr].insert(pc);for(auto&[rr,c]:B)graph[rr].insert(j);journal<<"GCD "<<keys[pc]<<" "<<keys[j]<<" "<<rowkeys[r]<<"\n";}
 if(fmpq_poly_degree(cols[pc]->at(r).p)!=0)throw std::runtime_error("failed unit synthesis");std::cout<<"EXACT_BEZOUT_UNIT_SYNTHESIZED steps="<<steps.size()<<" source="<<keys[pc]<<" row="<<rowkeys[r]<<std::endl;return true;
 }
 return false;
}
'''
s=s[:a]+fun+s[a:];s=s.replace('if(!found)break;Col&Piv=', 'if(!found){if(synthesize(cols,ns,nr,graph,journal,keys,rowkeys))continue;break;}Col&Piv=')
a=s.index('std::vector<U>order(nr)');s=s[:a]+r'''
U remaining=0;for(U j=ns;j<ns+nt;j++)if(!cols[j]->empty())remaining++;
std::ofstream result(prefix+"_annihilators.txt");if(!remaining){for(U j=ns;j<ns+nt;j++)result<<keys[j]<<" 1  1\n";std::cout<<"PASS_EXACT_GLOBAL_QQ_T_ALL_TARGETS_MEMBER_WITH_NO_PARAMETER_INVERSION seconds="<<sec()<<std::endl;}else std::cout<<"EXACT_EXTENDED_UNIT_PREFIX_ONLY remaining_targets="<<remaining<<" seconds="<<sec()<<std::endl;return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
'''
Path('work/4089_extended_unit_elimination.cpp').write_text(s)
import struct
for suffix,cols in [('positive',[{0:[0,1]},{0:[1,0,1]},{0:[1]}]),('negative',[{0:[0,0,1]},{0:[0,0,0,1]},{0:[1]}])]:
 with Path('work/4089_'+suffix+'_control.bin').open('wb')as f:
  f.write(struct.pack('<IIII',0x41533548,2,1,1));f.write(struct.pack('<III',0,1,0));f.write(struct.pack('<Q',0))
  for col in cols:
   f.write(struct.pack('<I',len(col)))
   for r,cs in col.items():f.write(struct.pack('<II',r,len(cs)));f.write(struct.pack('<'+'q'*len(cs),*cs))
