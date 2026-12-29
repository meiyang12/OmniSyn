"""Create release assets only in a new destination. Run from the unpacked source root."""
from pathlib import Path
from importlib import metadata
import sys,os,json,zipfile,tarfile,re,shutil,subprocess,hashlib,base64
import markdown
assert __debug__, "Run without -O"


V='1.0.9'
root=Path(__file__).resolve().parents[1]
build=Path(sys.argv[1]).resolve()
dest=Path(sys.argv[2]).resolve()
app=build/'frozen'/'OmniSyn_Studio'
src=build/'upstream'
stage=build/'layout'
stage.mkdir(exist_ok=False)
dest.mkdir(exist_ok=False)
def digest(f):
    with f.open('rb') as s:
        return hashlib.file_digest(s,'sha256').hexdigest()
def data(p,b):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_bytes(b if isinstance(b,bytes) else b.encode('utf-8'))
def copy(f,p):
    p.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(f,p)
def pack(base,out,paths,prefix='',level=6):
    with zipfile.ZipFile(out,'x',zipfile.ZIP_DEFLATED,compresslevel=level) as z:
        for f in sorted(paths):
            if f.is_file():
                assert not f.is_symlink()
                z.write(f,prefix+f.relative_to(base).as_posix())
    with zipfile.ZipFile(out) as z:
        assert len(set(z.namelist()))==len(z.namelist()) and z.testzip() is None

urlmap={
    "qtbase-everywhere-src-6.9.2.tar.xz": "https://download.qt.io/archive/qt/6.9/6.9.2/submodules/qtbase-everywhere-src-6.9.2.tar.xz",
    "qtsvg-everywhere-src-6.9.2.tar.xz": "https://download.qt.io/archive/qt/6.9/6.9.2/submodules/qtsvg-everywhere-src-6.9.2.tar.xz",
    "qtimageformats-everywhere-src-6.9.2.tar.xz": "https://download.qt.io/archive/qt/6.9/6.9.2/submodules/qtimageformats-everywhere-src-6.9.2.tar.xz",
    "qttranslations-everywhere-src-6.9.2.tar.xz": "https://download.qt.io/archive/qt/6.9/6.9.2/submodules/qttranslations-everywhere-src-6.9.2.tar.xz",
    "pyside-setup-everywhere-src-6.9.2.tar.xz": "https://download.qt.io/official_releases/QtForPython/pyside6/PySide6-6.9.2-src/pyside-setup-everywhere-src-6.9.2.tar.xz",
    "diamond-2.2.9.tar.gz": "https://codeload.github.com/bbuchfink/diamond/tar.gz/refs/tags/v2.2.9"
}
notices=stage/'Notices'
dia=app/'_internal/bin/diamond.exe'
assert digest(dia)=='c092a2308de156cc154d4220069d6ba55654b53272e9b9dd80c1514b506486d4'
with zipfile.ZipFile(src/'diamond-windows.zip') as z:
    assert z.read('diamond.exe')==dia.read_bytes()
notices.mkdir(exist_ok=True)
rows=['SHA256\tFile\tURL']
for k,url in urlmap.items():
    f=src/k
    value=digest(f)
    if k.endswith('.xz'):
        assert (src/(k+'.sha256')).read_text().split()[0].lower()==value,k
    rows.append(f'{value}\t{k}\t{url}')
    with tarfile.open(f,'r|*') as archive:
        for entry in archive:
            path=Path(entry.name)
            if not entry.isfile() or '..' in path.parts or path.is_absolute(): continue
            if not re.match(r'(?i)^(?:licen[cs]e|copying|notice|qt_attribution\.json|copyright|authors|patents)',path.name) and 'LICENSES' not in path.parts: continue
            if any(d in path.parts for d in ['tests','examples','.git']): continue
            if path.suffix in ['.py','.cpp','.h','.cmake','.sh']: continue
            blob=archive.extractfile(entry).read()
            if len(str(path))>95:
                alias='long/'+hashlib.sha256(str(path).encode()).hexdigest()[:16]+'-'+path.name[:35]
                with (notices/'paths.tsv').open('a',encoding='utf8') as lines:
                    lines.write(alias+'\t'+path.as_posix()+'\n')
                path=Path(alias)
            data(notices/'Upstream'/path,blob)
data(notices/'SOURCES.tsv','\n'.join(rows)+'\n')
copy(Path(sys.executable).parent/'LICENSE.txt',notices/'Python'/'LICENSE.txt')
pack(src,dest/f'OmniSyn-{V}-third-party-sources.zip',[src/k for k in urlmap],'sources/',1)

req=[]
inventory=['Distribution\tVersion\tWheel-SHA256\tUpstream']
for item in json.loads((build/'deps.json').read_text())['install']:
    name=item['metadata']['name']
    d=metadata.distribution(name)
    assert d.version==item['metadata']['version']
    info=item['download_info']
    assert info['url'].startswith('https://files.pythonhosted.org/')
    sha=info['archive_info']['hashes']['sha256']
    req.append(f'{name}=={d.version} --hash=sha256:{sha}')
    inventory.append(f'{name}\t{d.version}\t{sha}\thttps://pypi.org/project/{name}/{d.version}/')
    n=0
    for file in d.files or []:
        if '.dist-info/' not in str(file): continue
        part=str(file).split('.dist-info/',1)[1]
        if (part.lower().startswith(('licen','copying','notice','author','patent')) or part.lower()=='metadata') and '..' not in part:
            if part.lower()=='metadata': continue
            copy(file.locate(),notices/'Wheels'/name/part)
            n+=1
    assert n,name
data(stage/'windows-build.lock','\n'.join(sorted(req))+'\n')
data(notices/'BUILD-INVENTORY.tsv','\n'.join(inventory)+'\n')
for g in ['LICENSE','THIRD_PARTY.md','CITATION.cff','CHANGELOG.md','README.md','docs/*.md','examples/tutorial/*.tsv','examples/tutorial/*.fa','examples/tutorial/*.gff3']:
    for f in root.glob(g): copy(f,stage/f.relative_to(root))
for p in (build/'screens').glob('*.png'):
    copy(p,stage/'docs/images'/p.name)
for lang in ('en','zh'):
    guide=(stage/f'docs/manual-{lang}.md').read_text(encoding='utf8')
    assert guide.count('](images/')==5
    html=markdown.markdown(guide,extensions=['tables','toc','fenced_code','footnotes'])
    for p in (stage/'docs/images').glob('*.png'):
        html=html.replace('src="images/'+p.name+'"','src="data:image/png;base64,'+base64.b64encode(p.read_bytes()).decode()+'"')
    assert html.count('data:image/png;base64,')==5
    title='OmniSyn Studio 1.0.9 · '+('使用手册' if lang=='zh' else 'User guide')
    style="""*{box-sizing:border-box}body{margin:0 auto;padding:30px max(4vw,18px) 80px;max-width:1090px;background:#fafcfd;color:#243952;font:16px/1.78 'Segoe UI','Microsoft YaHei',sans-serif}h1,h2,h3{line-height:1.4;color:#142d50}h2{margin:2em 0 .65em;border-bottom:2px solid #bee0df;padding-bottom:8px}h3,a,strong{color:#006965}table{width:100%;border-collapse:collapse;font-size:.94em}th,td{padding:8px 12px;text-align:left;border-bottom:1px solid #d8e3eb}th,code,pre{background:#e8f2f6}code{padding:1px 4px;overflow-wrap:anywhere}pre{padding:14px;overflow:auto}img{display:block;width:100%;border:1px solid #ccdbe8;border-radius:9px;margin-top:20px}blockquote{margin:16px 0;padding:1px 14px;border-left:4px solid #16887d;background:#e4f5f2}li{margin:.35em 0}nav{float:right}hr{border:1px solid #cfdee5}small{letter-spacing:.15em;color:#08786a;font-weight:600}@media print{body{font-size:10pt;background:white;padding:0}img,tr,pre{break-inside:avoid}h2,h3{break-after:avoid}nav{display:none}}"""

    html=f'<!doctype html><html lang="{lang}"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title><style>{style}</style><body><small>OMNISYN STUDIO　/　1.0.9　/　WINDOWS x64</small>'+html+'</body></html>'
    data(stage/f'Guide-{lang}.html',html)
    copy(stage/f'Guide-{lang}.html',dest/f'OmniSyn-{V}-Guide-{lang}.html')
pack(stage,dest/f'OmniSyn-{V}-tutorial.zip',(stage/'examples/tutorial').glob('*'))
for g in ['omnisyn/**/*.py','examples/replay.py','examples/tutorial_data.py','tests/test_*.py','pyproject.toml',
          'packaging/StartStudio.cs','packaging/entry_studio.py','packaging/OmniSyn_Studio.spec',
          'packaging/omnisyn.ico','packaging/public_release.py','packaging/VerifyWindows.cs']:
    for p in root.glob(g):
        assert p.is_file()
        copy(p,stage/p.relative_to(root))
pack(stage,dest/f'OmniSyn-{V}-source.zip',stage.rglob('*'),'OmniSyn/')
for p in stage.rglob('*'):
    if p.is_file() and p.relative_to(stage).parts[0] not in ['tests','packaging','omnisyn','pyproject.toml'] and p.suffix!='.py':
        copy(p,app/p.relative_to(stage))
data(app/'START-HERE.txt','\ufeffOmniSyn Studio 1.0.9 / Windows x64\nOpen OmniSyn_Studio.exe. Keep the whole folder intact. See Guide-en.html and THIRD_PARTY.md.\n双击 OmniSyn_Studio.exe。请保持目录完整。中文手册 Guide-zh.html，第三方许可 THIRD_PARTY.md。\nDIAMOND (GPLv3); Qt / PySide6 / Shiboken (LGPLv3); see Notices and corresponding source archives.\n')
data(app/'Notices/FILES.tsv','SHA256\tFile\n'+''.join(digest(p)+'\t'+p.relative_to(app).as_posix()+'\n' for p in sorted((app/'_internal').rglob('*')) if p.is_file()))
win=dest/f'OmniSyn-{V}-Windows.zip'
approved=[app/'OmniSyn_Studio.exe',app/'START-HERE.txt']
for folder in ['Notices','_internal','docs','examples']:
    approved.extend((app/folder).rglob('*'))
approved.extend(app/n for n in ['LICENSE','THIRD_PARTY.md','CITATION.cff','CHANGELOG.md','README.md','Guide-zh.html','Guide-en.html','windows-build.lock'])
for path in approved:
    if path.suffix.lower() in {'.nbc','.nbi','.pyc','.log','.ini'} or '__pycache__' in path.parts:
        raise ValueError('Refusing runtime residue '+path.name)
pack(app,win,approved,'OmniSyn_Studio/',1)
compiler=Path(os.environ['SYSTEMROOT'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
launcher=dest/f'OmniSyn-Studio-{V}.exe'
subprocess.run([compiler,'/nologo','/target:winexe','/platform:x64','/codepage:65001','/win32icon:'+str(root/'packaging/omnisyn.ico'),
                '/reference:System.IO.Compression.dll','/resource:'+str(win)+',payload.zip',
                '/out:'+str(launcher),root/'packaging/StartStudio.cs'],check=True)
for name in ['THIRD_PARTY.md','CITATION.cff','CHANGELOG.md','LICENSE']:
    copy(stage/name,dest/name)
copy(notices/'SOURCES.tsv',dest/'SOURCES.tsv')
copy(notices/'BUILD-INVENTORY.tsv',dest/'BUILD-INVENTORY.tsv')
subprocess.run([compiler,'/nologo','/target:winexe','/platform:x64','/codepage:65001',
                '/out:'+str(dest/'Verify-Windows.exe'),root/'packaging/VerifyWindows.cs'],check=True)
data(dest/'SHA256SUMS.txt',''.join(digest(p)+'  '+p.name+'\n' for p in sorted(dest.iterdir()) if p.is_file()))
print('Release assets assembled',flush=True)

