from pathlib import Path
import json,struct,time,hashlib
from flint import nmod_mat
start=time.monotonic();controls=[(1000000007,8),(1000000007,27),(1013,144)];meta=json.load(open('work/6096_kplusone_basis293_univariate.json'));M=meta['common_k_clearer'];negative_at=None

def evaluate(path,raw):
 global negative_at
 data=Path(path).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert(magic,n,nr,nt)==(0x41533447,293,494,2);keys=list(struct.unpack_from('<'+'I'*(n+nt),data,16));minor=list(struct.unpack_from('<'+'Q'*n,data,16+4*(n+nt)));ms=set(minor);pos=16+4*(n+nt)+8*n;powers={};columns=[];allrows=set()
 for j in range(n+nt):
  count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
  for _ in range(count):
   row,nn=struct.unpack_from('<QI',data,pos);pos+=12;allrows.add(row);vals=[0]*len(controls)
   for _ in range(nn):
    e,ln=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+ln]);
    if not raw and j>=n and row not in ms and negative_at is None:negative_at={'byte_offset':pos+ln-1,'column_index':j,'column_key':keys[j],'monomial_row':row,'k_exponent':e,'old_coefficient':str(c)}
    pos+=ln
    if e not in powers:
     vv=[]
     for p,k in controls:
      if raw:
       ki=pow(k,-1,p);s=(k+2)*(2*k+1)*ki%p;q=pow(k+2,3,p)*ki%p;u=pow(k+1,2,p)*ki%p;v=pow(s,e&255,p)*pow(q,(e>>8)&255,p)*pow(u,(e>>16)&255,p)%p
      else:assert e<=255;v=pow(k,e,p)
      vv.append(v)
     powers[e]=vv
    for h,v in enumerate(powers[e]):vals[h]+=c*v
   col[row]=[v%p for v,(p,k)in zip(vals,controls)]
  columns.append(col)
 assert pos==len(data)and len(allrows)==494
 return data,keys,minor,columns,sorted(allrows)
raw,rkeys,rminor,A,rows=evaluate('work/6096_kplusone_basis293_raw.bin',True);data,keys,minor,B,rows2=evaluate('work/6096_kplusone_basis293_univariate.bin',False);assert keys==rkeys and minor==rminor and rows==rows2;checked=0
for j,(aa,bb,unit)in enumerate(zip(A,B,meta['columns'])):
 assert unit['key']==keys[j];content=int(unit['integer_content']);assert content
 for h,(p,k)in enumerate(controls):
  assert content%p;scale=pow(k,M-unit['removed_k_power'],p)*pow(content%p,-1,p)%p
  for r in rows:assert bb.get(r,[0]*3)[h]==aa.get(r,[0]*3)[h]*scale%p,('CURVE_SUBSTITUTION_CONTROL_FAILURE',j,r,p,k);checked+=1
positive=nmod_mat([[B[j].get(r,[0]*3)[2]for r in minor]for j in range(293)],1013).det();assert positive
assert negative_at;bad=bytearray(data);at=negative_at['byte_offset'];digit=bad[at]-48;assert 0<=digit<=9;newdigit=digit+1 if digit<9 else 8;bad[at]=48+newdigit;path=Path('work/6097_kplusone_univariate_corrupted_unselected_target.bin');path.write_bytes(bad);negative_at.update(old_digit=digit,new_digit=newdigit,negative_path=str(path),negative_sha256=hashlib.sha256(bad).hexdigest())
report={'status':'PASS_ALL494_ROWS_UNIVARIATE_CURVE_INPUT_POINT_CONTROLS_AND_NEGATIVE_INPUT_PREPARED','controls':controls,'all_parameter_row_point_equalities':checked,'positive_selected293_minor_mod1013':int(positive),'raw_sha256':hashlib.sha256(raw).hexdigest(),'univariate_sha256':hashlib.sha256(data).hexdigest(),'negative_control':negative_at,'negative_allrow_verifier_result':'PENDING_RECONSTRUCTION_AND_NATIVE_ALLROW_TEST','scope':'Finitepointinputcontrolonly; nativeproducerformulaexact. NegativechangedONLYunselectedtargetrow, leavesselectedsquareunchanged. Mustpositiveall494nativecheckandrejectbadinputusingSAMEcoefficients. Nochar0membershipyet.','seconds':time.monotonic()-start};Path('work/6097_curve_univariate_input_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'equalities',checked,'det',int(positive),'seconds',report['seconds'],flush=True)
