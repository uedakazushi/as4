from pathlib import Path
import json,gzip,hashlib,struct,subprocess,runpy,sympy as S
from fractions import Fraction
convert=runpy.run_path('work/7714_convert_QQ_scaled_witness_to_physical_R5.py')['convert'];readW=runpy.run_path('work/7714_convert_QQ_scaled_witness_to_physical_R5.py')['read_QQ_witness'];h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')]);SF=[t,t-2,t-4,k*k-k*t+2*k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6];U=[[1,-1,0,1,0,-1],[0,1,-1,0,1,0],[-1,0,1,-1,0,1],[0,2,0,0,-1,0],[-1,0,0,1,0,-1],[1,0,1,0,0,0]];keys=[1,2,3,6000,6001,6002];Pcols=[[[1],[]],[[0,1],[-1,1]],[[],[0,-1,1]],[[1],[]],[[],[-1,1]],[[],[-1,1]]];base=[]
for key,C,e in zip(keys,Pcols,U):
 unit=S.prod(F**v for F,v in zip(SF,e));base.append((key,{w:S.cancel(sum(S.Integer(n)*t**i for i,n in enumerate(N))/unit)for w,N in zip([16,256],C)if N}))
parent=encode(base,3);parentSHA=hashlib.sha256(parent).hexdigest();prefix='/tmp/as4-research/7716_physical_R5_control';physical=prefix+'_R15.bin.gz';Path(physical).write_bytes(gzip.compress(parent,mtime=0));p=1009;raw=bytearray(struct.pack('<IIQqIII',0x41533455,2,p,5,2,3,3));raw+=struct.pack('<QQ',16,256)
for F in SF:
 poly=S.Poly(F.subs(k,5),t);raw+=struct.pack('<QQ',int(poly.nth(0))%p,int(poly.nth(1))%p)
for key,C,e in zip(keys,Pcols,U):
 raw+=struct.pack('<I6q',key,*e)
 for N in C:
  raw+=struct.pack('<I',len(N))
  for n in N:raw+=struct.pack('<Q',n%p)
metadata=prefix+'_GF_metadata.bin.gz';Path(metadata).write_bytes(gzip.compress(raw,mtime=0));witnessH='/tmp/as4-research/7712_QQ_short_solve_control_dixon_witness.bin.gz';physicalW=prefix+'_physical_witness.bin.gz';R,weights=convert(witnessH,metadata,[16,256],parentSHA,physicalW);W=readW(witnessH);fixed=[F.subs(k,5)for F in SF];monic=[S.Poly(F,t).monic().as_expr()for F in fixed];checks=0
for target,T in enumerate(W['weights']):
 gs=[]
 for j,h in enumerate(T['weights']):
  hp=sum(S.Rational(n,h['den'])*t**i for i,n in enumerate(h['N']))*S.prod(F**v for F,v in zip(monic,h['e']));g=weights[target][j];gp=sum(S.Rational(n,g['den'])*t**i for i,n in enumerate(g['N']))*S.prod(F**v for F,v in zip(monic,g['e']));expected=hp*S.prod(F**(a-b)for F,a,b in zip(fixed,U[j],U[3+target]));assert S.cancel(gp-expected)==0;checks+=1;gs.append(gp)
 for row,w in enumerate([16,256]):
  residual=sum(gs[j]*S.sympify(base[j][1].get(w,0)).subs(k,5)for j in range(3))-S.sympify(base[3+target][1].get(w,0)).subs(k,5)
  assert S.cancel(residual)==0,(target,w,residual)

exe='work/7715_verify_full_physical_R15_fixed_R5_source_witness';args=[exe,physical,physicalW,prefix,R['physical_witness_raw_sha256']];q=subprocess.run(args,capture_output=True,text=True);Path('work/7716_control_native.txt').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr;V=json.load(open(prefix+'_report.json'));assert V['exact_QQ_univariate_identities']==6 and V['actual_target_coordinate_plusone_rejections']==3;negative=[]
a=args.copy();a[4]='0'*64;a[3]=prefix+'_wrongWsha';q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('wrong_witness_raw_sha')
for kind,index,path in [('parent',1,physical),('witness',2,physicalW)]:
 for n in[1,8]:
  bad=prefix+'_'+kind+'_minus'+str(n)+'.gz';Path(bad).write_bytes(Path(path).read_bytes()[:-n]);a=args.copy();a[index]=bad;a[3]=prefix+'_reject_'+kind+str(n);q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append(kind+'_trailer_minus'+str(n))
# Change a real nonzero coefficient in the converted witness, then supply its correct new hash.
changed=bytearray(gzip.open(physicalW,'rb').read());at=28;n=struct.unpack('<I',changed[at:at+4])[0];at+=4+n+2*8+6*4+6*16;mutated=False
for target in range(3):
 at+=4
 for j in range(3):
  at+=48;n=struct.unpack('<I',changed[at:at+4])[0];at+=4+n;length=struct.unpack('<I',changed[at:at+4])[0];at+=4
  for i in range(length):
   n=struct.unpack('<I',changed[at:at+4])[0];at+=4
   if not mutated and int(changed[at:at+n])!=0:
    changed[at+n-1:at+n]=b'1'if changed[at+n-1:at+n]!=b'1'else b'2';mutated=True
   at+=n
assert mutated;bad=prefix+'_changed_coefficient.gz';Path(bad).write_bytes(gzip.compress(changed,mtime=0));a=args.copy();a[2]=bad;a[3]=prefix+'_changed_coefficient';a[4]=hashlib.sha256(changed).hexdigest();q=subprocess.run(a,capture_output=True,text=True);assert q.returncode and 'RESIDUAL' in q.stderr;negative.append('actual_nonzero_weight_coefficient_modified_with_correct_new_hash')
V.update(status='PASS_FULL_PHYSICAL_R15_FIXED_R5_WITNESS_INDEPENDENT_SYMPY_UNIT_TRANSPORT_AND_NEGATIVES',independent_Sympy_weight_conversions=checks,negative_controls=negative,column_SF_scales_nontrivial=True,scope='Independent small exact source/target identities and native full-reader controls only. Actual physical261 data still require a full run.');Path('work/7716_full_physical_R5_witness_control_certificate.json').write_text(json.dumps(V,indent=2)+'\n');print(V['status'],flush=True)
