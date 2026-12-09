#include <fstream>
#include <vector>
#include <unordered_map>
#include <cstdint>
#include <string>
#include <iostream>
#include <stdexcept>
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short input");return v;}
uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short input");return v;}
int main(int argc,char**argv){try{if(argc<4)return 2;unsigned d=std::stoul(argv[3]);if(d>1)throw std::runtime_error("degree must be0or1");uint32_t prime=998244353;std::ifstream f(argv[1],std::ios::binary);auto magic=r32(f);r32(f);auto ns=r32(f),nt=r32(f);if(magic!=0x4153344B)throw std::runtime_error("bad state magic");std::vector<uint32_t>shifts{0};if(d)shifts={0,1,1u<<8,1u<<16};std::ofstream o(argv[2],std::ios::binary),meta(std::string(argv[2])+".rows.txt");auto w32=[&](uint32_t v){o.write((char*)&v,4);};auto w64=[&](uint64_t v){o.write((char*)&v,8);};w32(0x4153344D);w32(prime);w32(ns*shifts.size());w32(nt*shifts.size());std::unordered_map<uint64_t,uint32_t>ids;uint64_t terms=0;
for(unsigned j=0;j<ns+nt;j++){auto key=r32(f),n=r32(f);std::vector<std::pair<uint64_t,uint32_t>>flat;for(unsigned k=0;k<n;k++){auto row=r64(f);if(!ids.count(row)){auto id=ids.size();if(id>=1024)throw std::runtime_error("row id overflow");ids[row]=id;meta<<id<<" "<<row<<"\n";}auto id=ids.at(row);auto nn=r32(f);for(unsigned a=0;a<nn;a++){auto ex=r32(f),len=r32(f);if(ex>>24)throw std::runtime_error("bad exponent");std::string ss(len,0);f.read(ss.data(),len);if(!f)throw std::runtime_error("short coefficient");int64_t co=std::stoll(ss);int64_t cc=co%prime;if(cc<0)cc+=prime;if(cc)flat.emplace_back((uint64_t(ex)<<10)|id,cc);}}
for(unsigned si=0;si<shifts.size();si++){w32(d?key*4+si:key);w32(flat.size());for(auto[row,co]:flat){uint32_t old=row>>10;for(unsigned k=0;k<3;k++)if(((old>>(8*k))&255)+((shifts[si]>>(8*k))&255)>=256)throw std::runtime_error("shift exponent overflow");uint64_t rr=(uint64_t(old+shifts[si])<<10)|(row&1023);w64(rr);w32(1);w32(0);w32(co);}terms+=flat.size();}}
if(f.peek()!=EOF)throw std::runtime_error("trailing input");o.close();if(!o)throw std::runtime_error("write failed");std::cout<<"EXPORTED_INVARIANT_FLAT_CONSTANT_COEFFICIENT_ANSATZ degree "<<d<<" sources "<<ns*shifts.size()<<" targets "<<nt*shifts.size()<<" Vrows "<<ids.size()<<" nonzero_coefficients "<<terms<<" prime "<<prime<<std::endl;return 0;}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
