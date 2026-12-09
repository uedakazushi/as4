from pathlib import Path
from fractions import Fraction
from math import gcd,lcm
import json,time,hashlib
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();paths=['work/7330_actual_eight_full_source_frame.bin.gz','work/7336_actual_two_counterexample_full_source_frame.bin.gz','work/7339_actual_counterexample1267_full_source_frame.bin.gz'];frames={}
for p in paths:frames.update(decode(p))
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);K,T,ns,nt,point,rows=decodepoint('work/7348_actual_exact_QQ_closed_matrix.bin.gz');D=json.load(open('work/7344_degree2_raw.json'));words=sorted(map(int,D['known_unit_row_weights']));assert rows==words;monos=D['monomials'];B={w:[]for w in words}
for col in point.values():
 for w,q in col.items():B[w].append(q)
def content(qs):
 qs=[abs(q)for q in qs if q]
 if not qs:return Fraction(0)
 den=lcm(*(q.denominator for q in qs));g=gcd(*(q.numerator*(den//q.denominator)for q in qs));return Fraction(g,den)
scales=[];details=[]
for w in words:
 aq=[]
 for col in frames.values():
  if w in col:
   q,e,N=col[w];g=0
   for co in N.to_dict().values():
    g=gcd(g,int(co))
    if g==1:break
   aq.append(q*abs(g))
 A=content(aq);b=content(B[w]);assert A
 for a,c in monos:
  mv=K**a*T**c;C=content([A,b*mv]);d=1/C;u=A/C;v=b*mv/C;assert u.denominator==v.denominator==1 and gcd(u.numerator,v.numerator)==1;scales.append(str(d));details.append(dict(word=w,monomial=[a,c],anchor_rational_content=str(A),closed_point_rational_content=str(b),full_column_rational_content=str(C),scale=str(d)))
assert len(scales)==D['variables'];report=dict(status='PASS_EXACT_PRIMITIVE_INTEGER_COLUMN_SCALARS_FOR_RAW_POLYNOMIAL_ANCHOR_AND_CLOSED_POINT_CONSTRAINT_MATRIX',variables=D['variables'],degree=2,source_anchors=sorted(frames),monomials=monos,column_scales=scales,details=details,proof='For each source anchor, cleared known-factor polynomial products have integer content equal to q times the original numerator content, since declared SF factors are primitive. The rational column content is the gcd of anchor contents and all exact closed-point values multiplied by its parameter monomial. Dividing by it gives primitive integer columns. Nonzero rational diagonal scaling preserves the entire raw QQ coefficient space.',input_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in paths+['work/7348_actual_exact_QQ_closed_matrix.bin.gz']},seconds=time.monotonic()-start,scope='Rational preconditioning only. No reconstructed row identity, module membership or classification claim.');Path('work/7361_primitive_integer_column_scalars.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
