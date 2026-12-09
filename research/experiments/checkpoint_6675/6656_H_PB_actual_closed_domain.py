"""Compute actual all-target denominators and their exact QQ gcd on H."""
from pathlib import Path
import gzip,hashlib,json,sys,time
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));x=fmpq_poly([0,1]);known=[x,x-1,x+1,x+5,x-4,x-13,x**3+x*x+17*x+5]
def readD(path):
 with gzip.open(path,'rt')as f:
  text=''
  while True:
   block=f.read(65536);assert block;text+=block;at=text.find('"common_denominator":')
   if at<0:continue
   try:s,_=json.JSONDecoder().raw_decode(text[at+len('"common_denominator":'):].lstrip())
   except json.JSONDecodeError:continue
   p=fmpq_mpoly(s,ctx);out=fmpq_poly([])
   for e,c in p.to_dict().items():assert not e[1]and not e[2];out+=c*x**int(e[0])
   assert out;return out
prefixes=sys.argv[1:]or['work/6623_H_original_PB_integer_rows','work/6629_alternative_H_original_PB_integer_rows','work/6655_H_bad_factor_PB_integer_rows'];records=[];g=None
for prefix in prefixes:
 report=json.load(open(prefix+'.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
 Ds=[readD(r['literal_path'])for r in report['records']];joint=fmpq_poly([1])
 for d in Ds:joint=joint//joint.gcd(d)*d
 joint/=joint.leading_coefficient();g=joint if g is None else g.gcd(joint)
 records.append({'prefix':prefix,'target_D_degrees':[p.degree()for p in Ds],'joint_D_degree':joint.degree(),'actual_integer_literal_sha256':[hashlib.sha256(Path(r['literal_path']).read_bytes()).hexdigest()for r in report['records']]})
bad=g;removed=[]
for p in known:
 count=0
 while bad.degree()>0 and not bad%p:bad//=p;count+=1
 removed.append(count)
report={'status':'EXACT_H_PB_ACTUAL_ALL_TARGET_DENOMINATOR_GCD_NOT_ORIGINAL_UNCONDITIONAL_H_CLASSIFICATION','records':records,'actual_gcd_degree':g.degree(),'actual_gcd_coefficients':list(map(str,g.coeffs())),'known_H_units':[str(p)for p in known],'removed_known_unit_powers':removed,'remaining_bad_degree':bad.degree(),'remaining_bad_coefficients':list(map(str,bad.coeffs())),'remaining_factor_degrees':[(p.degree(),e)for p,e in bad.factor()[1]],'seconds':time.monotonic()-started}
Path('work/6656_H_PB_actual_closed_domain.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'gcd',g.degree(),'remaining',bad.degree(),'factors',report['remaining_factor_degrees'],report['seconds'],flush=True)
