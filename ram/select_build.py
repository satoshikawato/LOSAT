"""Use one complete binary set, built from the same pinned LOSAT tree with a single profile."""
import json,os,urllib.request,time
candidates=[(51898638647,32,'8ee199d937cf23f4e91e517008db40ce541b60ec'),(51898892403,256,'79cb035b21baa12209e7cd15309748dc874177b7')]
def get(path):
    req=urllib.request.Request('https://api.github.com/repos/satoshikawato/LOSAT/actions/runs/'+path,headers={'Authorization':'Bearer '+os.environ['GH_TOKEN'],'Accept':'application/vnd.github+json'})
    with urllib.request.urlopen(req,timeout=20) as f:return json.load(f)
for i in range(4):
    for rid,cgu,sha in candidates:
        try:
            d=get(f'{rid}/artifacts')
            names={a['name'] for a in d['artifacts'] if not a['expired']}
            print(rid,sorted(names),flush=True)
            if names.issuperset({'devbin','newbin','diagbin'}) and get(str(rid))['head_sha']==sha:
                with open(os.environ['GITHUB_OUTPUT'],'a') as f:print('run='+str(rid),file=f)
                with open(os.environ['GITHUB_ENV'],'a') as f:print('CARGO_PROFILE_RELEASE_CODEGEN_UNITS='+str(cgu),file=f)
                raise SystemExit(0)
        except (OSError,KeyError) as e:print(str(e))
    if i<3:time.sleep(30)
raise SystemExit('No complete release set available yet')
