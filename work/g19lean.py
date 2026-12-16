import pathlib,os,subprocess,hashlib,sys
W=pathlib.Path(__file__).resolve().parent
O=W.parent/'outputs/network-dynamics'
root=W/'lean-fpt'
b=root/'lean-4.24.0-windows/bin'
m=root/'mathlib4-4.24.0'
env=dict(os.environ);env['PATH']=str(b)+os.pathsep+env['PATH']
env.update(GIT_CONFIG_COUNT='1',GIT_CONFIG_KEY_0='safe.directory',GIT_CONFIG_VALUE_0=m.as_posix())
src=O/'Allocation.lean'
env['LEAN_PATH']=os.pathsep.join(str(d/'.lake/build/lib/lean') for d in [m,*list((m/'.lake/packages').glob('*'))])
p=subprocess.run([str(b/'lean.exe'),str(src)],cwd=m,env=env,capture_output=True,encoding='utf8',errors='replace')
s='Lean and mathlib v4.24.0\nSHA256 '+hashlib.sha256(src.read_bytes()).hexdigest()+'\nExit '+str(p.returncode)+'\n'+p.stdout+p.stderr
(O/'lean-check.txt').write_text(s,encoding='utf8');print(s[:5500]);sys.exit(p.returncode)










