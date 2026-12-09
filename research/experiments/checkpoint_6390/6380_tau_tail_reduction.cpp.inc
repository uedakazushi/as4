// Reduce non-leading components as well, keeping the distinct leading positions.
// This removes the large unreduced triangular tails of a weak Popov basis.
void reduce_component(Col&cur,const Col&base,const Lead&lc,const Lead&lb){
 Lead original=leading(cur);Pol g=gcdp(lc.coefficient,lb.coefficient),a=divexact(lc.coefficient,g),b=divexact(lb.coefficient,g);
 if(!one(b))for(auto&[r,p]:cur)p=mul(p,b);
 Pol shift;ulong e[3]={0,(ulong)(lc.degree-lb.degree),0};fmpz_t c;fmpz_init_set_ui(c,1);fmpz_mpoly_set_coeff_fmpz_ui(shift.p,c,e,CTX);fmpz_clear(c);Pol multiplier=mul(a,shift);
 for(const auto&[r,p]:base){Pol v=mul(multiplier,p);auto it=cur.find(r);if(it==cur.end()){fmpz_mpoly_neg(v.p,v.p,CTX);if(nz(v))cur.emplace(r,std::move(v));}else{fmpz_mpoly_sub(it->second.p,it->second.p,v.p,CTX);if(!nz(it->second))cur.erase(it);}}
 primitive(cur,nullptr);
 if(cur.empty())throw std::runtime_error("independent basis column vanished in tail reduction");
 auto it=cur.find(lc.row);if(it!=cur.end()&&fmpz_mpoly_degree_si(it->second.p,1,CTX)>=lc.degree)throw std::runtime_error("tail component degree did not decrease");
 Lead next=leading(cur);if(std::make_pair(next.degree,next.row)>std::make_pair(original.degree,original.row))throw std::runtime_error("tail reduction increased module leading term");
}
bool interreduce(std::map<uint64_t,std::unique_ptr<Entry>>&basis,const std::function<bool()>&out_of_time,uint64_t&steps){
 bool changed=true;
 while(changed){changed=false;std::map<uint64_t,Lead>cached;for(const auto&[r,p]:basis)cached.emplace(r,leading(p->col));
  std::vector<std::pair<std::pair<slong,uint64_t>,uint64_t>>order;
  for(const auto&[r,p]:basis){Lead l=leading(p->col);order.push_back({{l.degree,l.row},r});}std::sort(order.begin(),order.end());
  for(const auto&item:order){uint64_t own=item.second;Col&cur=basis.at(own)->col;
   while(true){
    if(out_of_time())return false;
    slong degree=-1;uint64_t row=0;const Entry*base=nullptr;const Lead*lb=nullptr;
    for(const auto&[r,p]:cur){if(r==own)continue;auto it=basis.find(r);if(it==basis.end())continue;slong d=fmpz_mpoly_degree_si(p.p,1,CTX);const Lead&l=cached.at(r);if(d<l.degree)continue;if(d>degree||(d==degree&&r>row)){degree=d;row=r;base=it->second.get();lb=&l;}}
    if(!base)break;Col component;component.emplace(row,cur.at(row));Lead lc=leading(component);reduce_component(cur,base->col,lc,*lb);cached.at(own)=leading(cur);steps++;changed=true;
    if(leading(cur).row!=own)throw std::runtime_error("tail reduction changed basis leading position");
   }
  }
 }
 return true;
}
