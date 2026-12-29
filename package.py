"""Build a release archive from public inputs and validate the PDF and digest table."""
import hashlib
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile, ZIP_DEFLATED

root = Path(__file__).resolve().parent
archive = root/'half-integral-tsp-v2.0.0.zip'

def files(folder):
    for p in sorted(folder.rglob('*')):
        if p.is_symlink():
            raise ValueError(f'Symlink in distribution: {p.name}')
        if p.is_file() and not any(s.startswith('.') or s == '__pycache__' for s in p.relative_to(folder).parts):
            yield p

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def manifest(folder, paths):
    target = folder/'SHA256SUMS'
    entries = sorted((p.relative_to(folder).as_posix(),digest(p)) for p in paths if p != target)
    target.write_text(''.join(f'{h}  {name}\n' for name,h in entries))
    return entries

def main():
    paper = root/'paper'
    verifiers = root/'verifiers'
    info = subprocess.check_output(['pdfinfo',paper/'main.pdf'],text=True)
    pages = int(re.search(r'^Pages:\s+(\d+)',info,re.M)[1])
    if not 1 <= pages <= 75:
        raise ValueError('Length outside publication range')
    text = subprocess.check_output(['pdftotext',paper/'main.pdf','-'],text=True)
    if '??' in text or 'Version 2' not in text.split('\f')[0] or any(v not in text for v in ('1.457122','1.440180')):
        raise ValueError('Check PDF references and version')
    inventory = {digest(p)[:12] for p in files(verifiers)}
    for h in re.findall(r'\b[0-9a-f]{12}\b',(paper/'sections/sec5_limits.tex').read_text()):
        if h not in inventory:
            raise ValueError('Unmatched digest prefix '+h)
    z = verifiers/'census17'
    manifest(z,files(z))
    public = [root/name for name in ['README.md','METADATA.md','CITATION.cff','LICENSE',
                                      'requirements.txt','verify_all.sh','package.py','.gitignore']]
    public.extend(paper/name for name in ['main.tex','main.pdf','monograph.bst','references.bib','build.sh'])
    public.extend((paper/'sections').glob('*.tex'))
    public.extend(files(verifiers))
    entries = manifest(root,public)
    with ZipFile(archive,'w',compression=ZIP_DEFLATED,compresslevel=9) as out:
        for name in sorted(['SHA256SUMS']+[name for name,_ in entries]):
            out.write(root/name,'half-integral-tsp-v2.0.0/'+name)
    with ZipFile(archive) as zf:
        if zf.testzip():
            raise IOError('ZIP integrity failure')
    print(pages,'pages,',len(entries),'manifest entries')
    print(digest(archive),archive.name)

if __name__=='__main__':
    main()
