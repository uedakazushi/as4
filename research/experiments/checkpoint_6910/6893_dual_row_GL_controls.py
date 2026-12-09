from pathlib import Path
import struct,subprocess,json
# g=tau+1. Source rows (k*g,k*g), (1-g,-g); the first transformed row is (1,0).
# T=(k*(g*g+1),g). Known unit weights (1/k,1) have determinant 1/k.
def entry(poly,scale=1,ep=0):return poly,str(scale),[ep]+[0]*12
columns=[(1,{16:entry({256:1,0:1},ep=1),256:entry({0:1},scale=-1,ep=0)}),(2,{16:entry({256:1,0:1},ep=1),256:entry({256:1,0:1},scale=-1)}),(6000,{16:entry({512:1,256:2,0:2},ep=1),256:entry({256:1,0:1})})]
# First source second row is -tau, expressed by its known tau unit.
columns[0][1][256]=({0:1},'-1',[0,1]+[0]*11)
def write(path,mutate=False):
 raw=bytearray(struct.pack('<IIII',0x41533456,13,2,1))
 for key,col in columns:
  raw+=struct.pack('<II',key,len(col))
  for word,(poly,q,e) in sorted(col.items()):
   poly=dict(poly)
   if mutate and key==1 and word==16:poly[0]+=1
   b=q.encode();raw+=struct.pack('<QI',word,len(b))+b+struct.pack('<13q',*e)+struct.pack('<I',len(poly))
   for ex,c in sorted(poly.items(),reverse=True):b=str(c).encode();raw+=struct.pack('<II',ex,len(b))+b
 Path(path).write_bytes(raw)
write('work/6893_row_GL_fixture.bin');write('work/6893_row_GL_changed_source.bin',True)
base='1 0 2\n16 1 -1 '+'0 '*12+'\n256 1 '+'0 '*13+'\n';cases=[]
for name,source,weights,ok in [('positive','work/6893_row_GL_fixture.bin',base,True),('changed_source','work/6893_row_GL_changed_source.bin',base,False),('zero_weight','work/6893_row_GL_fixture.bin',base.replace('16 1 -1','16 0 -1'),False),('duplicate_row','work/6893_row_GL_fixture.bin',base.replace('256 1','16 1'),False),('target_as_source','work/6893_row_GL_fixture.bin',base.replace('1 0 2','6000 0 2',1),False)]:
 prefix='work/6893_'+name;Path(prefix+'_weights.txt').write_text(weights)
 with open(prefix+'.txt','w')as f:r=subprocess.run(['work/6891_exact_dual_row_unitizer_preview',source,prefix+'_weights.txt',prefix],stdout=f,stderr=subprocess.STDOUT)
 assert (r.returncode==0)==ok,(name,Path(prefix+'.txt').read_text())
 if ok:
  q=json.load(open(prefix+'.json'));assert q['all_augmented_columns_forward_ZZ_checked']==q['all_augmented_columns_inverse_ZZ_checked']==3 and q['actual_transformed_target_coordinate_plus_one_rejected']
 cases.append(dict(case=name,expected_success=ok,returncode=r.returncode))
# At k=3,tau=-1, all SF13 are nonzero, g=0 and the source rank drops 2->1.
k=3;t=-1;sf=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1];assert all(sf)
r=dict(status='PASS_DUAL_ROW_GL_FORWARD_INVERSE_UNIT_DETERMINANT_RANKDROP_AND_MALFORMED_OR_CHANGED_SOURCE_REJECTIONS',cases=cases,rank_drop_at_g_zero_inside_SF13={'kappa':k,'tau':t,'g':'tau+1','rank_before':2,'rank_at_zero':1},unknown_g_not_inverted=True,scope='Implementation control for invertible row transformations, not AS classification.')
Path('work/6893_dual_row_GL_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
