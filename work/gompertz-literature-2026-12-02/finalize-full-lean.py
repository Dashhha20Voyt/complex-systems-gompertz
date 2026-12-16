import hashlib,json,pathlib,shutil,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-full-lean-2026-12-02';P=OUT/'project'
result=json.loads((P/'verification/final-verification.json').read_text(encoding='utf-8'))
assert result['build_passed'] and result['all_axioms_standard']
manifest=json.loads((P/'manifest.json').read_text(encoding='utf-8'))
assert result['theorem_count']==manifest['theorem_count']==193
for name,digest in manifest['modules'].items():
    assert hashlib.sha256((P/'Mathlib'/name).read_bytes()).hexdigest()==digest,name
for p in OUT.glob('*-verified.json'):
    shutil.copy2(p,P/'verification'/p.name)
for p in OUT.glob('*-compile.log'):
    shutil.copy2(p,P/'verification'/p.name)
z=OUT/'gompertz-lean-193-theorems.zip'
with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED) as f:
    for p in sorted(P.rglob('*')):
        if p.is_file():f.write(p,pathlib.Path('gompertz-lean')/p.relative_to(P))
print(json.dumps({'zip':str(z),'bytes':z.stat().st_size,
    'sha256':hashlib.sha256(z.read_bytes()).hexdigest(),**result},ensure_ascii=False))
