from pathlib import Path
import json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_all_closed_axis_Punit_classification';parent='scalar_quarter_two_point_balanced_nondeg_form_I_generic_axis_unconditional_exhaustion';inp=json.loads(Path('research_inputs/'+parent+'.json').read_text());inp['scope']='ALL closed first-I axis coefficients y=t=0: original Punit AS candidates exhausted by the projective construction; full iso/Aut inherited. No Pzero or off-axis assertion.'
for key,value in {'generic_exhaustion_proof':'research/proofs/'+parent.upper()+'.tex','generic_exhaustion_certificate':'certificates/'+parent+'_certificate.json','reverse_coordinate_table':'research_inputs/'+slug+'_reverse_coordinates.json.gz','closed_rank_minors':'research_inputs/'+slug+'_closed_rank_minors.json.gz','rank_backend':'code/exact_univariate_polynomial_module_rank.cpp','origin_candidates_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_BINARY_ZERO_CANDIDATES.tex','critical_nonAS_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_COMPLETE_CLOSED_AXIS_AS_SUBSET.tex','boundary_AS_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_PROJECTIVE_BOUNDARY_DEGREE2_OPEN.tex'}.items():inp[key]=value
shutil.copyfile('work/3881_reversed_M4_coordinates.json.gz',inp['reverse_coordinate_table']);shutil.copyfile('work/3879_M4_closed_rank_records.json.gz',inp['closed_rank_minors']);shutil.copyfile('work/3887_exact_univariate_polynomial_rank.cpp',inp['rank_backend'])
for key in ['generic_exhaustion_proof','generic_exhaustion_certificate','reverse_coordinate_table','closed_rank_minors','rank_backend','origin_candidates_proof','critical_nonAS_proof','boundary_AS_proof']:inp[key+'_sha256']=hashlib.sha256(Path(inp[key]).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
old=Path('code/verify_'+parent+'.py').read_text();base=old[:old.index('table=json')].replace("SLUG='"+parent+"'","SLUG='"+slug+"'")
base+='''
from flint import fmpq_poly,fmpz_poly
import math,struct
for key in ['generic_exhaustion_proof','generic_exhaustion_certificate','reverse_coordinate_table','closed_rank_minors','rank_backend','origin_candidates_proof','critical_nonAS_proof','boundary_AS_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
'''
body=old[old.index('table=json'):old.index('report=')];body=body.replace("inp['coordinate_table']","inp[table_key]")
tail='''
denominators={str(c.den)for dd in coords.values()for c in dd.values()};pole_factors=set()
for ss in denominators:
 dd=fmpq_mpoly(ss,fc).to_dict();deg=max((m[0]for m in dd),default=0);a=fmpq_poly([dd.get((j,),0)for j in range(deg+1)]);unit,factors=a.factor();assert a==unit*functools.reduce(lambda a,ff:a*ff[0]**ff[1],factors,fmpq_poly([1]))
 for f,m in factors:
  f=f/f[f.degree()];pole_factors.add(tuple(str(f[j])for j in range(f.degree()+1)))
return pole_factors
'''
base+='def verify_coordinate_table(table_key):\n'+''.join(' '+line+'\n'for line in(body+tail).splitlines())
base+='''
poles1=verify_coordinate_table('coordinate_table');poles2=verify_coordinate_table('reverse_coordinate_table');common=poles1&poles2;assert common=={('0','1'),('27/4','1'),('704969/576','1561/4','151/4','1')}
print('PASS_TWO_COORDINATE_CHARTS_COMMON_POLES',sorted(common,key=str),time.monotonic()-st,flush=True)
work=ROOT/'work';stem=work/SLUG;binary=work/(SLUG+'_rank');bp=work/(SLUG+'_M4.bin')
# Clear constant rational denominators per source; this is valid at every char0 parameter.
dummy=zero
for key in keys:
 ee=tuple((key>>(4*j))&15 for j in range(12));dummy+=nc.from_dict({ee+(0,):1})
with bp.open('wb')as out:
 out.write(struct.pack('<IIII',0x4153345A,0,len(source),1))
 for key,poly in enumerate(source+[dummy]):
  dd=poly.to_dict();den=1
  for c in dd.values():den=math.lcm(den,int(c.denominator))
  groups={}
  for m,c in dd.items():
   vk=sum(int(m[j])<<(4*j)for j in range(12));e=int(m[12]);co=int(c.numerator)*(den//int(c.denominator));assert abs(co)<2**63;groups.setdefault(vk,{})[e]=co
  out.write(struct.pack('<II',key,len(groups)))
  for vk,dd in groups.items():
   n=max(dd)+1;out.write(struct.pack('<QI',vk,n));out.write(struct.pack('<'+'q'*n,*[dd.get(e,0)for e in range(n)]))
lib='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';compile_run=subprocess.run(['g++','-std=c++17','-O2','-fopenmp','-I'+str(work/'native_deps/usr/include'),str(ROOT/inp['rank_backend']),lib+'/libflint.so.19.0.0','-lgmp','-Wl,-rpath,'+lib,'-o',str(binary)],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=45);assert compile_run.returncode==0,compile_run.stdout
env=os.environ.copy();env['LD_LIBRARY_PATH']=lib;run=subprocess.run([str(binary),str(bp),str(stem),'90'],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=100);assert run.returncode==0,run.stdout
profile=json.loads(Path(str(stem)+'_rank_profile.json').read_text());trace=json.loads(Path(str(stem)+'.json').read_text());assert profile['pivots']==471 and profile['remaining_nonzero_source_columns']==0 and not profile['partial_pivot'];assert trace['primitive_divisions']+trace['pivots']<100000
chart_factors=set()
for ss in set(Path(str(stem)+'_generic_factors.txt').read_text().splitlines()):
 a=list(map(int,ss.split()));assert len(a)==a[0]+1;poly=fmpz_poly(a[1:]);unit,ff=poly.factor();assert poly==unit*functools.reduce(lambda a,z:a*z[0]**z[1],ff,fmpz_poly([1]))
 for f,m in ff:
  cc=tuple(int(f[j])for j in range(f.degree()+1));assert cc[-1]>0;chart_factors.add(cc)
rank_records=json.loads(gzip.decompress((ROOT/inp['closed_rank_minors']).read_bytes()))['records'];by_factor={tuple(r['factor']):r for r in rank_records};assert len(by_factor)==len(rank_records)and set(by_factor)==chart_factors
for n,(factor,record)in enumerate(by_factor.items()):
 if factor in [(0,1),(27,4)]:continue
 assert record['status']=='PROVED_CHAR0_RANK_AT_LEAST471_ON_ALL_CONJUGATE_ROOTS';prime=record['prime'];sample=record['root'];assert sum(c*pow(sample,j,prime)for j,c in enumerate(factor))%prime==0 and factor[-1]%prime
 rr=record['source_indices'];cc=record['monomial_indices'];assert len(rr)==len(cc)==471 and len(set(rr))==len(set(cc))==471;column_position={keys[c]:j for j,c in enumerate(cc)};rows=[]
 for i in rr:
  row=[0]*471
  for m,c in source[i].to_dict().items():
   key=sum(int(m[j])<<(4*j)for j in range(12))
   if key in column_position:
    j=column_position[key];row[j]=(row[j]+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(sample,int(m[12]),prime))%prime
  rows.append(row)
 det=int(nmod_mat(rows,prime).det());assert det==record['determinant_mod_prime']and det
 if n%20==0:print('PASS_CLOSED_CONJUGATE_RANK_MINOR',n,time.monotonic()-st,flush=True)
assert len(chart_factors)==98
print('PASS_ALL_CLOSED_SOURCE_RANK471_OUTSIDE_ZERO_AND_MINUS27_OVER4',time.monotonic()-st,flush=True)
'''
fiber=Path('work/3884_probe_closed_axis_fibers_fixed.py').read_text();fiber=fiber[fiber.index("for label,value in"):];fiber=fiber.replace("if(dim(G)==0){LIB", "if(dim(G)==0&&"+'"+str(0 if value is None else 1)+"'+"){LIB");fiber=fiber.replace("stem='work/3884_'", "stem=str(work/(SLUG+'_fiber_'))");fiber=fiber.replace("Path('work/3884_closed_axis_fiber_probes.json').write_text(json.dumps(records,indent=2)+'\\n');",'')
fiber=fiber.replace("timeout=50",'timeout=45');fiber=fiber.replace("records.append(record);", "assert status=='STRICT_PASS',record;records.append(record);")
base+="env['SINGULAR_PROCS_DIR']=lib+'/singular/MOD';records=[]\n"+fiber
base+='''
expected=[('minus343_over8','v11_one',12,10),('minus125_over6','v11_one',12,10),('minus125_over16','v11_one',10,10),('minus27_over4','v11_one',4,4),('minus27_over4','v11_zero_v4_one',0,None),('Phi3','v11_one',10,None),('Phi3','v11_zero_v4_one',2,None)]
assert len(records)==len(expected)
for r,(label,chart,length,points)in zip(records,expected):
 assert r['label']==label and r['chart']==chart and 'EXACT_FIBER_LENGTH='+str(length)+'\\n'in r['output']
 if points is not None:assert 'EXACT_FIBER_GEOMETRIC_POINTS='+str(points)+'\\n'in r['output']
report={'status':'PASS_ALL_CLOSED_FIRST_I_AXIS_ORIGINAL_PUNIT_AS_CLASSIFICATION','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'two_QQ_coordinate_kernel_identity_counts':[1170,1170],'two_basis_counts':[24,24],'two_exact_P_matrix_ranks':[12,12],'common_coordinate_poles':[list(f)for f in sorted(common,key=str)],'full_exact_source_rank_trace':profile,'division_factor_count':len(chart_factors),'nonzero_closed_conjugate_rank_minor_count':len(chart_factors)-2,'closed_fiber_computations':records,'AS_class_counts':{'q_zero':1,'q_minus27_over4':0,'q_minus125_over6':5,'q_minus125_over16':5,'other_nonzero_q':6},'AS_automorphism_groups':'Gm except the two q=-343/8 f=0 classes with Gm x mu2','all_closed_original_Punit_AS_candidates_in_projective_construction':True,'origin_case_uses_existing_complete_classification':True,'Pzero_candidate_exhaustion_claim':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Original Punit chart only; Pzero and offaxis candidates not exhausted.','Independent audit, novelty and full AS4 classification remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
base=base.replace('if(dim(G)==0&&"+str(0 if value is None else 1)+"){LIB','if(dim(G)==0){LIB').replace(";stem=str(work/(SLUG+'_fiber_'))",";lines=[l for l in lines if value is not None or 'radical(G)'not in l];stem=str(work/(SLUG+'_fiber_'))")
Path('code/verify_'+slug+'.py').write_text(base);print('PREPARED',slug)
