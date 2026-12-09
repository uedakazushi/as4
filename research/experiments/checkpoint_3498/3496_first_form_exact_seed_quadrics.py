from pathlib import Path
import json,gzip,itertools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mat
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3491_global_QQ_low_quadrics_d2.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(('om','af','kk'),ordering='lex');om,af,kk=ctx.gens();mods=[om**3-1,af**2-ctx.constant(fmpq(7,178**2))*(-71+24*kk),kk**2+5]
def red(q):
 for m in mods:q=q%m
 return q
bf=3*(-17+7*kk)/178;V=[-6*af,om*(29+9*kk)/89,-12*om*af,om**2*(91-27*kk)/89,(-20+3*kk)/89,-2*om**2*af,-om**2*bf,af,om*bf,-2*om*af,-6*om**2*af,ctx.constant(1)];pm0=D['parameter_monomials'].index([0,0,0]);n=len(D['parameter_monomials']);zero=ctx.constant(0)
for row in D['rows']:
 q=sum((fmpq(row[j*n+pm0])*V[a]*V[b]for j,(a,b)in enumerate(D['coordinate_monomials'])),zero);assert not red(q)
basis=list(itertools.product(range(3),range(2),range(2)));where={m:i for i,m in enumerate(basis)};M=fmpq_mat(12,12);power=ctx.constant(1)
for j in range(12):
 for m,c in power.to_dict().items():M[where[m],j]=c
 power=red(power*V[10])
assert M.det();report={'status':'PASS_ALL183_QQ_SPECIAL_QUADRICS_IN_FULL12_KNOWN_AS_SEED_ALGEBRA','quadrics':183,'seed_algebra_dimension':12,'primitive_power_basis_determinant_nonzero':True,'generic_flatness_or_AS_not_yet_proved':True,'seconds':time.monotonic()-st};Path('work/3496_exact_seed_quad_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
s=Path('work/3491_QQ_low_quad_probe_d2.sing').read_text().replace('ring r=(0,x,y,t),','ring r=0,').replace('option(redSB);','poly x=0;poly y=0;poly t=0;\noption(redSB);').replace('3491_QQ_GB_d2.txt','3496_QQ_GB_zero_d2.txt');Path('work/3496_QQ_seed_quad_GB.sing').write_text(s)
