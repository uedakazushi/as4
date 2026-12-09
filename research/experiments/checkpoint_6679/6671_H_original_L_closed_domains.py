"""Actual integer denominator cover, using old generic L and new H frames."""
from pathlib import Path
import gzip,hashlib,json,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));x=fmpq_poly([0,1])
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
new=json.load(open('work/6669_original_H_PL_integer_rows.json'));assert new['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
Ds=[readD(r['literal_path'])for r in new['records']];joint=fmpq_poly([1])
for D in Ds:joint=joint//joint.gcd(D)*D
old=json.load(open('work/6628_old_original_L_domains_on_H.json'));oldbad=fmpq_poly(list(map(fmpq,old['joint_remaining_coefficients'])))
gcd=joint.gcd(oldbad);assert gcd.degree()==0,('UNKNOWN_CLOSED_H_L_EXCEPTIONS_REMAIN',gcd.degree())
points=[]
for label in ['minus_two','minus_half']:
 report=json.load(open('work/6660_H_PL_'+label+'_integer_rows.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
 values=[readD(r['literal_path'])for r in report['records']];assert all(D.degree()==0 and D for D in values)
 points.append({'label':label,'actual_integer_D_constants':list(map(str,values)),'actual_source_count':report['source_functions_per_target'],'all_rows_checked':report['all_rows_checked']})
mapping=[1,2,0];per_target=[]
for i,record in enumerate(old['records']):
 oldD=fmpq_poly(list(map(fmpq,record['remaining_coefficients'])));j=mapping[i];g=oldD.gcd(Ds[j]);assert g.degree()==0
 per_target.append({'old_label':record['label'],'new_target_key':new['records'][j]['target_key'],'old_remaining_degree':oldD.degree(),'new_actual_D_degree':Ds[j].degree(),'gcd_degree':g.degree()})
r={'status':'PASS_EXACT_ORIGINAL_H_THREE_L_ALL_CLOSED_DOMAIN_COVER_COMPONENTS','new_target_D_degrees':[D.degree()for D in Ds],'new_joint_actual_D_degree':joint.degree(),'new_joint_actual_D_coefficients':list(map(str,joint.coeffs())),'old_remaining_joint_degree':oldbad.degree(),'actual_new_old_unknown_gcd_degree':gcd.degree(),'actual_new_old_unknown_gcd_coefficients':list(map(str,gcd.coeffs())),'per_target_old_new_cover':per_target,'old_chart_two_points':points,'scope':'Denominator cover components only. Original N/C/L source binding, exact unit-prefix replay, parent767 open-domain theorem, known original AS-excluded tau2/tau4/delta loci and integer row proof/negative audits must be assembled before full H AS theorem. No finite rank upper bound used.','seconds':time.monotonic()-started}
Path('work/6671_H_original_L_closed_domains.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],'new_actualD_degrees',r['new_target_D_degrees'],'gcd',gcd.degree(),r['seconds'],flush=True)
