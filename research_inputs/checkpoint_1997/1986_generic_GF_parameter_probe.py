import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
src=Path('work/1984_primitive_open_old.sing').read_text().split('ideal G=slimgb(I);')[0];src=src.replace('ring scalarQuarterRing=0,','ring genericParameterRing=(1009,t),',1).replace(',t,h),dp;',',h),dp;',1)
script=src+'ideal G=slimgb(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original GF(t)equation");}}if(reduce(poly(1),G)==0){print("GENERIC_GF_IS_UNIT");}else{print("GENERIC_GF_GB_BEGIN");print(G);print("GENERIC_GF_GB_END");}print("GENERIC_GF_PARAMETER_DISCOVERY_PASS");quit;\n'
Path('work/1986_generic_GF_parameter_source.sing').write_text(script)
try:r=replay(script,'traceful_chi1_generic_GFparameter','scalar_quarter_Kronecker_samples_discovery','GENERIC_GF_PARAMETER_DISCOVERY_PASS',timeout=90,return_stdout=True);out=r.pop('stdout');r['generic_GF_unit']='GENERIC_GF_IS_UNIT' in out;r['stdout']=out;print(out,flush=True)
except Exception as e:r={'unresolved':type(e).__name__+':'+str(e)[-500:]};print('GF_PARAMETER_UNRESOLVED',r,flush=True)
r['scope']='GF1009(t)genericpointdiscoveryONLY,NOTaQQ(t)proofandNOTallparameterfibers.';Path('work/1986_generic_GF_parameter_probe.json').write_text(json.dumps(r,indent=2)+'\n')
