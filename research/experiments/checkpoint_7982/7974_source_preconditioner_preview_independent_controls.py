from pathlib import Path
import struct,gzip,hashlib,json,subprocess,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='/tmp/as4-research/7974_preconditioner';exe='work/7972_preview_protected_source_preconditioner'
words=[16,256,4096];D={w:k*k+t*t+(j+2)*k*t+j+1 for j,w in enumerate(words)}
cols={10:{w:S.expand((k+7)*D[w]+k+11)for w in words},20:D,30:{w:S.expand(2*D[w]+1)for w in words},6000:{w:k*t+w for w in words}}
inp=base+'_input.gz';sha=save(inp,matrix(cols,3));checks=0
for a,weight,expected in [(10,k+7,k+11),(30,2,1)]:
 for w in words:assert S.cancel(cols[a][w]-weight*D[w]-expected)==0;checks+=1
def ops(data):
 b=struct.pack('<III',0x41533445,28,21)+txt(sha)+struct.pack('<I',len(data))
 for key,weights in data:
  b+=struct.pack('<II',key,len(weights))
  for donor,weight in weights.items():b+=struct.pack('<I',donor)+item(0,weight)
 return b+struct.pack('<I',2**32-1)+txt('protected_source_donors_only')
cases=[]
def run(label,data,ok=True,mut=None):
 raw=ops(data)
 if mut:raw=mut(raw)
 p=base+'_'+label+'.gz';h=save(p,raw);prefix=base+'_'+label
 q=subprocess.run([exe,inp,p,prefix,sha,h],capture_output=True,text=True);assert(q.returncode==0)==ok,(label,q.stdout,q.stderr)
 cases.append(label);return json.load(open(prefix+'_report.json'))if ok else None
r=run('good',[(10,{20:k+7}),(30,{20:2})]);assert r['accepted_sources']==2
oldsum=sum(len(S.Poly(f,k,t).terms())for c in cols.values()for f in c.values())
expected=oldsum-sum(len(S.Poly(f,k,t).terms())for key in [10,30]for f in cols[key].values())+9
assert r['input_NN']==oldsum and r['predicted_output_NN']==expected
run('target_destination',[(6000,{20:2})],False)
run('target_donor',[(10,{6000:2})],False)
run('protected_donor_also_destination',[(10,{20:2}),(20,{30:3})],False)
run('self_donor',[(10,{10:2})],False)
run('trailing',[(10,{20:2})],False,lambda x:x+b'x')
run('wrong_ring_context',[(10,{20:2})],False,lambda x:x[:8]+struct.pack('<I',20)+x[12:])
Path('work/7974_source_preconditioner_preview_controls.json').write_text(json.dumps(dict(status='PASS_SOURCE_PRECONDITIONER_PREVIEW_INDEPENDENT_SYMPY_AND_ROLE_CONTROLS',sympy_identities=checks,input_NN=oldsum,predicted_output_NN=expected,cases=cases,actual_matrix_operation_applied=False),indent=2)+'\n')
print('PRECONDITIONER_PREVIEW_CONTROLS_PASS',checks,cases)
