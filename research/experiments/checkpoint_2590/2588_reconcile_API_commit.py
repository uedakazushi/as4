"""Reconstruct an already verified API commit exactly, preserving unpublished local equivalent."""
import sys,json,datetime,hashlib,itertools,subprocess,os
from pathlib import Path
j=json.loads(Path(sys.argv[1]).read_text());expected=sys.argv[2];env=dict(os.environ,GIT_CONFIG_GLOBAL='/dev/null')
def git(*args,data=None):return subprocess.check_output(['git',*args],input=data,env=env).decode().strip()
assert git('rev-parse','HEAD')==expected and git('symbolic-ref','--short','HEAD')=='main';assert not git('diff','--cached','--name-only','--no-renames');assert git('rev-parse','HEAD^{tree}')==j['tree']['sha'];assert j['parents'][0]['sha']==git('rev-parse','HEAD^')
def person(who,tz):
 r=j[who];stamp=int(datetime.datetime.fromisoformat(r['date'].replace('Z','+00:00')).timestamp());return r['name']+' <'+r['email']+'> '+str(stamp)+' '+tz
prefix='tree '+j['tree']['sha']+'\n'+''.join('parent '+p['sha']+'\n'for p in j['parents']);zones=['+0900','+0000','-0000']+[(('+'if m>=0 else '-')+str(abs(m)//60).zfill(2)+str(abs(m)%60).zfill(2))for m in range(-720,841,15)];found=None
for za,zc,end in itertools.product(zones,zones,['','\n','\n\n']):
 raw=(prefix+'author '+person('author',za)+'\ncommitter '+person('committer',zc)+'\n\n'+j['message']+end).encode();sha=hashlib.sha1(('commit '+str(len(raw))+'\0').encode()+raw).hexdigest()
 if sha==j['sha']:found=raw;break
assert found is not None,'Exact API hash reconstruction failed; no refs changed'
assert git('hash-object','-w','-t','commit','--stdin',data=found)==j['sha'];git('update-ref','refs/as4-recovery/local-'+expected,expected);git('update-ref','refs/heads/main',j['sha'],expected);git('update-ref','refs/remotes/origin/main',j['sha']);print('EXACT_API_RECONCILED',j['sha'])
