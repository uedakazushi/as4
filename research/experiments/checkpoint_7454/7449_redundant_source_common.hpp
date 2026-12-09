#pragma once
#include "7421_R15_literal_domain_row_IO.hpp"
#include "7346_strict_hashed_gzip_input.hpp"
#include <iostream>
struct RedundantSource{R15RowColumn column;RatUnit pivot;std::string raw_sha;uint64_t raw_bytes=0;};
inline RedundantSource read_redundant_source(const char*path,uint64_t row,const std::string&expected){As4StrictGzipInput gz(path);DigestInput in(gz);uint32_t ns,nt,key;read_row_header(in,ns,nt);if(ns!=1||nt)throw std::runtime_error("virtual source roles");uint64_t entries=0;auto col=read_row_column(in,key,entries);if(key!=4000000000u||!col.count(row)||!known_unit(col.at(row)))throw std::runtime_error("virtual source key / known-unit pivot");if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("virtual source EOF CRC");auto sha=in.finish();if(sha!=expected)throw std::runtime_error("VIRTUAL_SOURCE_RAW_SHA_MISMATCH");RedundantSource result;result.pivot=col.at(row);result.column=std::move(col);result.raw_sha=sha;result.raw_bytes=in.bytes();return result;}
struct PendingRedundantColumn{uint32_t key=0;size_t position=0;R15RowColumn value;RatUnit lambda;uint64_t checks=0,negatives=0;std::string error;};
