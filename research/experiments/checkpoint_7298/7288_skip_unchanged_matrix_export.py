from pathlib import Path
s=Path('work/7278_polynomial_source_shift_R15_batch_prefix.cpp').read_text()
needle='double arithmetic_seconds=elapsed()-load_seconds;std::vector<uint32_t>active;'
replacement=r'''if(pivots.empty()){if(completion_count)throw std::runtime_error("zero pivots with completion");std::ofstream none(std::string(argv[2])+"_no_transformation_report.json");none<<"{\"status\":\"NO_TRANSFORMATION_BOUNDED_SEARCH_ONLY_NO_MATRIX_EXPORT\",\"unit_pivots\":0,\"completion_events\":0,\"input_full_CRC_read\":true,\"matrix_export_written\":false,\"stop\":\""<<stop<<"\",\"no_membership_or_exhaustion_claim\":true,\"seconds\":"<<elapsed()<<"}\n";std::cout<<"NO_TRANSFORMATION_MATRIX_EXPORT_SKIPPED "<<stop<<" seconds "<<elapsed()<<std::endl;return 0;}double arithmetic_seconds=elapsed()-load_seconds;std::vector<uint32_t>active;'''
assert needle in s;s=s.replace(needle,replacement);Path('work/7288_polynomial_source_shift_noop_guard_R15_batch_prefix.cpp').write_text(s)
