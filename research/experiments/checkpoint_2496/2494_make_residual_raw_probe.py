from pathlib import Path
source=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.py').read_text();defs=source[source.index('def add(a,b):'):source.index('values={j:{tuple(int(k==loc[j])')];tail=source[source.index('zz=(0,0);values='):source.index("print('ORIGINAL_TWO_VARIABLE_RESIDUAL_EXACT_UPPER_BOUND")]
header='''"""Exact maximal-minor norm gcd for the original generic residual rank9 matrix."""
import sys,json,gzip,runpy,itertools,time,random
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_poly,nmod_mat
start_raw=time.monotonic();family=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
for name in ['t','B','H','F','mu','muH','r','lambdaF','N','PAIRS','function','old','new','f','M','g','S']:globals()[name]=family[name]
data=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz').read_bytes()));Fs={j:function('v'+str(j),old['v'+str(j)])for j in [0,4,7]};Gs={j:function('v'+str(j)+'Z',new['v'+str(j)+'Z'])for j in [3,5,6,10]}
'''
probe=Path('work/2491_binary_raw_minor_probe.py').read_text();functions=probe[probe.index('TT=t*t;low_expr='):probe.index('# Degree one')];functions=functions.replace('range(4):co=co.norm()','range(2):co=co.norm()').replace('det=Q.one','det=F.one').replace('return Q.zero','return F.zero').replace('left[row][col]=Q.zero','left[row][col]=F.zero')
body=r'''
Pphi=sum((c*f**((a-b)//3)for(a,b),c in P2.items()),F.zero);assert Pphi*f==family['P'].co[0]
raw_rows=[[q.get(m,F.zero)for m in mon2]for q in two];mod_rows=[[sampleF(co)for co in row]for row in raw_rows];ncols=10;expected_rank=9
print('RAW_RESIDUAL_MATRIX_READY',len(raw_rows),ncols,'SECONDS',time.monotonic()-start_raw,flush=True)
records=[];running=None;seen=set();rng=random.Random(24940000)
for trial in range(8):
 row_order=list(range(len(raw_rows)));col_order=list(range(ncols))
 if trial:rng.shuffle(row_order);rng.shuffle(col_order)
 sample_matrix=nmod_mat([[mod_rows[i][j]for j in col_order]for i in row_order],prime);rr,rank0=sample_matrix.rref();cc=[next(j for j in range(rr.ncols())if rr[k,j])for k in range(rank0)];rt,rank1=sample_matrix.transpose().rref();rri=[next(j for j in range(rt.ncols())if rt[k,j])for k in range(rank1)];assert rank0==rank1==expected_rank;selected_rows=[row_order[j]for j in rri];selected_cols=[col_order[j]for j in cc];key=(tuple(sorted(selected_rows)),tuple(sorted(selected_cols)))
 if key in seen:continue
 seen.add(key);minor=[[raw_rows[i][j]for j in selected_cols]for i in selected_rows];print('RAW_RESIDUAL_DETERMINANT_START',trial,selected_rows,selected_cols,'SECONDS',time.monotonic()-start_raw,flush=True);det=determinant(minor)
 if not det:continue
 print('RAW_RESIDUAL_NORM_START',trial,'SECONDS',time.monotonic()-start_raw,flush=True);num,den=norm_polynomial(det);extra=strip_low(num);running=extra if running is None else monic(running.gcd(extra));records.append({'trial':trial,'rows':selected_rows,'columns':selected_cols,'norm_numerator':enc(num),'norm_denominator':enc(den),'extra_norm':enc(extra),'running_extra_gcd':enc(running)})
 report={'scope':'Exact originalresidual genericrank9 lowercertificate offLOW; fullclosedclassificationnotyetintegrated','status':'PASS_LOWER_RANK_OFF_LOW'if running.degree()==0 else'PARTIAL','source_rows':len(raw_rows),'monomials':mon2,'trials':records,'Pphi_times_f_equals_original_scaled_P':True,'seconds':time.monotonic()-start_raw};dest=Path('work/2494_binary_residual_raw_norm_gcd.json.gz');tmp=dest.with_suffix('.tmp');tmp.write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));tmp.replace(dest);print('RAW_RESIDUAL_NORM_GCD',trial,'NUMDEG',num.degree(),'EXTRADEG',extra.degree(),'GCDDEG',running.degree(),'SECONDS',time.monotonic()-start_raw,flush=True)
 if running.degree()==0:break
print('RAW_RESIDUAL_PROBE_FINISHED','GCDDEG',None if running is None else running.degree(),'SECONDS',time.monotonic()-start_raw,flush=True)
'''
Path('work/2494_binary_residual_raw_probe.py').write_text(header+defs+tail+functions+body)
