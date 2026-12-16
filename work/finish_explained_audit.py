import hashlib,json,pathlib,re,sys,zipfile
sys.stdout.reconfigure(encoding='utf-8')
R=pathlib.Path(__file__).resolve().parents[1]
O=R/'outputs/gompertz-explained';p=O/'gompertz-explained.ru.docx'
old='По правилу производной обратной функции:';new='Дифференцируем обратную величину:'
with zipfile.ZipFile(p) as z: entries=[(i,z.read(i.filename)) for i in z.infolist()]
matches=sum(data.count(old.encode()) for i,data in entries if i.filename=='word/document.xml')
if matches:
    assert matches==1
    temp=p.with_suffix('.polished.docx')
    with zipfile.ZipFile(temp,'w') as z:
        for i,data in entries:
            if i.filename=='word/document.xml':data=data.replace(old.encode(),new.encode())
            z.writestr(i,data)
    temp.replace(p)
    c=O/'explained-content.json';c.write_text(c.read_text(encoding='utf-8').replace(old,new),encoding='utf-8')
    print('Polished reciprocal derivative wording')
else:print('Wording already polished')
source=R/'outputs/gompertz-checked-report'
formal=json.loads((source/'formal/source-manifest.json').read_text(encoding='utf-8'))
for item in formal:assert hashlib.sha256((source/'formal'/item['file']).read_bytes()).hexdigest()==item['sha256']
assert hashlib.sha256((source/'gompertz-checked-report.ru.docx').read_bytes()).hexdigest()=='e68cd69daad9119bd92fa2f956352a6a57dae789583e264b8a5536e3e2899e8f'
print('Original DOCX and all three Lean source hashes preserved')
