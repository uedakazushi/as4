from pathlib import Path
import hashlib
p=Path('work/7839_stream_S21_source_AXPY_unit_Gauss.cpp');s=p.read_text();assert hashlib.sha256(p.read_bytes()).hexdigest()=='e099dcf64c06a77a5fc11aa5a3d9d6c6760c154f79248ec426e76a741ee24106'
s=s.replace('if(argc!=9)','if(argc!=6)');a=s.index('uint32_t ka=');b=s.index('ActualInput first(argv[1]);',a)
s=s[:a]+r'''uint32_t ka=std::stoul(argv[3]);uint64_t pr=std::stoull(argv[4]);std::string prefix=argv[2],final=prefix+"_matrix.bin.gz",tmp=final+".incomplete",lsha="";if(std::filesystem::exists(final)||std::filesystem::exists(tmp))throw std::runtime_error("fresh matrix output required");
'''+s[b:]
s=s.replace('if(key==ka||key==kb){if(j>=ns)throw std::runtime_error("target used as source");if(key==ka){A=std::move(c);hasA=true;}else{B=std::move(c);hasB=true;}}','if(key==ka){if(j>=ns)throw std::runtime_error("target used as source");A=std::move(c);hasA=true;}')
s=s.replace('isha!=argv[4]','isha!=argv[5]');a=s.index('if(!hasA||!hasB');b=s.index('StreamWriter trace(',a)
s=s[:a]+r'''if(!hasA||!A.count(pr))throw std::runtime_error("actual source or row absent");Column pivot=A;if(!known_unit(pivot.at(pr)))throw std::runtime_error("actual source coefficient is not known unit");auto p=pivot.at(pr);uint64_t axpychecks=0;
'''+s[b:]
s=s.replace('trace.u32(22)','trace.u32(23)').replace('trace.u32(2);trace.u32(ka);trace.u32(kb);trace.u64(pr);trace.item(0,lambda);','trace.u32(1);trace.u32(ka);trace.u64(pr);').replace('one_source_axpy_plus_one_known_unit_Gauss','one_plain_known_unit_Gauss').replace('CANDIDATE_STREAMED_S21_SOURCE_AXPY_PLUS_UNIT_GAUSS_FULL_LITERAL_REPLAY_PENDING','CANDIDATE_STREAMED_S21_PLAIN_KNOWN_UNIT_GAUSS_FULL_LITERAL_REPLAY_PENDING').replace('<<kb<<','<<"null"<<').replace('\\"source_axpy_operations\\":1','\\"source_axpy_operations\\":0').replace('Candidate source elementary replacement followed by a known-unit Gauss pivot.','Candidate actual source known-unit Gauss pivot with column streaming.')
assert 'lambda'not in s or 'literal_lambda_raw_sha256'in s
assert 'key==kb'not in s and 'trace.u32(kb)'not in s
Path('work/7846_stream_S21_plain_unit_Gauss.cpp').write_text(s);print('STREAMED_PLAIN_SOURCE_CREATED',hashlib.sha256(s.encode()).hexdigest())
