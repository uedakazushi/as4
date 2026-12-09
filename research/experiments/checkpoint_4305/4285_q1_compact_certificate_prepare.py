from pathlib import Path
s=Path('work/4280_closed_q1_v11_one.sing').read_text();a=s.index('ideal I=');b=s.index(';',a);items=s[a+8:b].split(',');qs=[v for v in items if v.startswith('q')or v.startswith('u8')or v.startswith('z*')];assert len(qs)==17;s=s[:a]+'ideal I='+','.join(qs)+s[b:];Path('work/4285_q1_quadrics_only.sing').write_text(s)
s=Path('work/4283_q1_liftstd_one.sing').read_text();a=s.index('print("CERT_T_BEGIN");');b=s.index('print("CERT_T_END");',a)+len('print("CERT_T_END");');s=s[:a]+'''matrix CH=matrix(I)*T-matrix(G);
for(int cc=1;cc<=ncols(CH);cc++){if(CH[1,cc]!=0){print("CERT_TRANSFORM_FAILURE");quit;}}
print("CERT_ALL_EXACT_QQ_ORIGINAL_IDEAL_TRANSFORM_IDENTITIES_ZERO");
''' +s[b:];Path('work/4285_q1_transform_checked_not_printed.sing').write_text(s)
