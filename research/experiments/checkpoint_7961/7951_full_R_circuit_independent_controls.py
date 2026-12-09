from pathlib import Path
import struct,gzip,hashlib,json,subprocess,copy,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='/tmp/as4-research/7951_R_circuit'
exe='work/7947_verify_full_target_R_linear_circuit'
def scalar(F):
 F=S.cancel(F);n,d=S.fraction(F);e=[0]*21
 for j,f in enumerate(SF):
  while S.rem(d,f,k,t)==0:d=S.cancel(d/f);e[j]-=1
 assert not d.free_symbols,(F,d)
 P=S.Poly(n,k,t,domain='QQ');L=S.ilcm(*[x.q for x in P.coeffs()],1)
 return item(0,S.expand(n*L),S.Rational(1,L*d),e)
def circuit(cols,ns,ops,sha):
 b=struct.pack('<IIIII',0x41533457,31,21,ns,len(cols)-ns)+txt(sha)
 b+=struct.pack('<'+'I'*len(cols),*cols)+struct.pack('<I',len(ops))
 for typ,key,weights in ops:
  b+=struct.pack('<III',typ,key,len(weights))
  for other,v in weights.items():b+=struct.pack('<I',other)+scalar(v)
 return b+struct.pack('<I',2**32-1)+txt('all_full_actual_targets_must_be_zero')
records=[];checks=0
def run(label,cols,ns,ops,code=0,edit=None,wronghash=False,truncated=False):
 raw=matrix(cols,ns);p=base+'_'+label+'_input.gz';ih=save(p,raw)
 c=circuit(cols,ns,ops,ih)
 if edit:c=edit(c)
 q=base+'_'+label+'_circuit.gz';ch=save(q,c)
 if truncated:Path(q).write_bytes(Path(q).read_bytes()[:-8])
 r=subprocess.run([exe,p,q,base+'_'+label,ih,'0'*64 if wronghash else ch],capture_output=True,text=True)
 assert r.returncode==code,(label,r.returncode,r.stdout,r.stderr)
 records.append(dict(label=label,returncode=r.returncode,input_sha=ih,circuit_sha=ch))
 return r
words=[16,256,4096]
cols={10:dict(zip(words,[k+7,t+1,k*t+1])),20:dict(zip(words,[t-7,k-3,t*t+1])),30:dict(zip(words,[k*k+t,k+1,k-1]))}
lam=k+7;nu=t-2;a=1/(k+2);b=(t-2)/k;c=k+7
D={w:S.cancel(cols[10][w]-lam*cols[20][w]-nu*cols[30][w])for w in words}
E={w:S.cancel(cols[20][w]-a*D[w])for w in words}
F={w:S.cancel(cols[30][w]-b*D[w]-c*E[w])for w in words}
# Use polynomial matrix data: choose weights that clear all denominators.
u=t+3;v=(k+2)*(k-1);wgt=2*k*(k+2)
u2=k*t+5;v2=(k+2)*(t+7);wgt2=k*(k+2)
for key,U,V,W in [(6000,u,v,wgt),(6001,u2,v2,wgt2)]:
 cols[key]={w:S.cancel(U*D[w]+V*E[w]+W*F[w])for w in words}
 # The b and a denominators cancel only after adjusting U below.
 for w in words:assert S.fraction(cols[key][w])[1]==1,(key,w,cols[key][w])
ops=[(1,10,{20:lam,30:nu}),(2,10,{20:a,30:b,6000:u,6001:u2}),(2,20,{30:c,6000:v,6001:v2}),(2,30,{6000:wgt,6001:wgt2})]
state=copy.deepcopy(cols)
for typ,key,weights in ops:
 if typ==1:
  for w in words:
   old=state[key][w];state[key][w]=S.cancel(old-sum(x*state[j][w]for j,x in weights.items()));checks+=1
 else:
  pivot=state[key].copy()
  for j,x in weights.items():
   for w in words:state[j][w]=S.cancel(state[j][w]-x*pivot[w]);checks+=1
  del state[key]
assert all(S.cancel(f)==0 for col in state.values()for f in col.values())
run('three_source_nonunit_pivots_known_R_denominators',cols,3,ops)
for label,key,row in [('actual_target_omitted_coordinate_plusone',6000,4096),('actual_used_source_omitted_coordinate_plusone',10,4096)]:
 bad=copy.deepcopy(cols);bad[key][row]+=1;run(label,bad,3,ops,1)
for label,idx,key in [('target_multiplier_plusone',1,6000),('source_multiplier_plusone',1,20),('source_donor_plusone',0,20)]:
 bad=copy.deepcopy(ops);bad[idx][2][key]+=1;run(label,cols,3,bad,1)
run('target_must_not_be_source_pivot',cols,3,[(2,6000,{6001:1})],2)
run('target_must_not_be_source_donor',cols,3,[(1,10,{6000:1})],2)
run('removed_source_must_not_be_reused',cols,3,[(2,10,{}),(1,20,{10:1})],2)
run('circuit_wrong_context',cols,3,ops,2,lambda x:x[:8]+struct.pack('<I',20)+x[12:])
run('circuit_trailing_bytes',cols,3,ops,2,lambda x:x+b'x')
run('circuit_wrong_RAW_sha',cols,3,ops,2,wronghash=True)
run('circuit_missing_gzip_trailer',cols,3,ops,2,truncated=True)
run('projection_false_positive_full_detected',{10:{16:1},6000:{16:1,256:1}},1,[(2,10,{6000:1})],1)
simple={10:{16:1,256:2},6000:{16:1,256:2}}
run('full_coordinates_positive',simple,1,[(2,10,{6000:1})])
for key in [10,6000]:
 bad=copy.deepcopy(simple);bad[key][256]+=1;run('fresh_hash_omitted_coordinate_'+str(key),bad,1,[(2,10,{6000:1})],1)
run('target_AXPY_nonunit_source',{10:{16:t*(k+7),256:t*(k*k+1)},6000:{16:k+7,256:k*k+1}},1,[(3,6000,{10:1/t})])
out=dict(status='PASS_INDEPENDENT_SYMPY_FULL_R_SOURCE_CIRCUIT_CONTROLS',independent_sympy_scalar_updates=checks,cases=records,positive=sum(x['returncode']==0 for x in records),negative=sum(x['returncode']!=0 for x in records),actual_research_membership_proved=False)
Path('work/7951_full_R_circuit_independent_controls.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['status'],checks,out['positive'],out['negative'])
