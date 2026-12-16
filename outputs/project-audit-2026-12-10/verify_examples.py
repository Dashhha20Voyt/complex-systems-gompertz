"""Replay both sets of model examples in fresh working folders and compare generated CSVs."""
from pathlib import Path
import tempfile,subprocess,sys,shutil
import pandas as pd
here=Path(__file__).resolve().parent
src=here.parent/sys.argv[1]
steps={'classification-theorem':['experiment','verify'],'renewable-reserve':['dynamics','topology','basins','finite','bridge']}[src.name]
work=Path(tempfile.mkdtemp(prefix='audit-',dir=here.parents[1]/'work'))
for f in src.glob('*.py'):
    shutil.copyfile(f,work/f.name)
with (here/(src.name+'.txt')).open('w',encoding='utf8') as log:
    for s in steps:
        result=subprocess.run([sys.executable,'-X','utf8',s+'.py'],cwd=work,capture_output=True,encoding='utf8')
        log.write(result.stdout+result.stderr)
        log.flush()
        if result.returncode:raise RuntimeError(result.stderr[-600:])
    for f in sorted(work.glob('*.csv')):
        pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(src/f.name),rtol=1e-7,atol=1e-10)
        print(f.name,'OK',file=log)
        print(f.name,'OK')

