from pathlib import Path
import json
from flint import fmpq,fmpq_poly
D=json.load(open('work/4495_discriminant_restricted_necessity.json'));vals=[]
for r in D['records']:
 v=fmpq_poly(list(map(fmpq,r['denominator_numerator_coefficients'])))(2);assert v;vals.append({'target_key':r['target_key'],'nonzero_denominator_at_r2':str(v)})
Path('work/4520_closed_r2_necessity.json').write_text(json.dumps(vals,indent=2)+'\n');s=Path('work/4497_discriminant_r2_QQ.sing').read_text();i=s.index('print("DISCRIMINANT_QQ_R_ORIGINAL_SPLIT_READY");');s=s[:i]+'''LIB "matrix.lib";
ideal T=u0-8*u4,2*u1*128+2*u1*16-7*u3*64+u3-u8*64,2*u2*32+2*u2*4-5*u3*64-6*u3*8+5*u3+u8*64,-u3*64-4*u3*8+3*u3+4*u5*32+4*u5*4+u8*64,u3*64+4*u3*8-3*u3+4*u6*128+4*u6*16-u8*64,-u4*16+u7;
print("CLOSED_R2_LIFT_READY");
matrix W=lift(I,T);
print("CLOSED_R2_LIFT_BEGIN");
for(int kk=1;kk<=nrows(W);kk++){for(int jj=1;jj<=ncols(W);jj++){print(string(W[kk,jj]));}}
print("CLOSED_R2_LIFT_END");
ideal Z=I*W-T;
if(size(Z)!=0){print("ERROR_LITERAL_LIFT");}
print("CLOSED_R2_LIFT_DONE");
quit;
''';Path('work/4520_closed_r2_necessity_lift.sing').write_text(s);print('DENOMINATORS_NONZERO_LIFT_INPUT_READY')
