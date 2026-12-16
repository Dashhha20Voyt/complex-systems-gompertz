from pathlib import Path
srcfile=Path(__file__).with_name('g9lean.py')
exec(srcfile.read_text(encoding='utf-8-sig').split('p=subprocess.run')[0])
rel='Mathlib/Analysis/Complex/ExponentialBounds'
out=m/'.lake/build/lib/lean'/(rel+'.olean')
if not out.exists():subprocess.run([str(b/'lean.exe'),'-o',str(out),rel+'.lean'],cwd=m,env=env,check=True)

