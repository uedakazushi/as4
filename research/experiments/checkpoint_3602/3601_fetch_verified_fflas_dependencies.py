from pathlib import Path
import urllib.request,hashlib,subprocess,json,time
root=Path('work/fflas_deps');dest=root/'root';dest.mkdir(exist_ok=True);base='https://deb.debian.org/debian/pool/main/';items=[('f/fflas-ffpack/','fflas-ffpack_2.5.0-3_amd64.deb'),('f/fflas-ffpack/','fflas-ffpack-common_2.5.0-3_all.deb'),('g/givaro/','libgivaro-dev_4.2.1-1_amd64.deb'),('g/givaro/','libgivaro9_4.2.1-1_amd64.deb'),('o/openblas/','libopenblas0-pthread_0.3.21+ds-4_amd64.deb'),('o/openblas/','libopenblas-pthread-dev_0.3.21+ds-4_amd64.deb')];out=[]
for directory,name in items:
 url=base+directory+name;p=root/name
 if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=30).read())
 subprocess.run(['dpkg-deb','-x',str(p),str(dest)],check=True);out.append({'url':url,'file':name,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()});print('LOCAL_DEPENDENCY_EXTRACTED',name,p.stat().st_size,flush=True)
(root/'dependency_manifest.json').write_text(json.dumps({'purpose':'Workspace-local FFLAS-FFPACK/Givaro/OpenBLAS finite-field rank computation; no global install/configuration/auth changes','packages':out},indent=2)+'\n')
