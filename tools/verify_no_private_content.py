"""Scan code and explicitly hash-authorized non-CoM resources; never infer data rights."""
import argparse,hashlib,json,re,sys,zipfile,tarfile,io,stat,csv,gzip
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]));from runtime.core import dump,Blocked,validate_zip,safe_archive_members
PATTERNS={
 'machine_path':re.compile(rb'/(?:mnt/[cdg]|public/home)/|[CDG]:\\'),
 'private_artifact':re.compile(rb'(?:private_resources|PARADE_COM_QC|PENTA_FIXED_SPLITS|lockbox[_-](?:labels|identities|members)|[35]UTR_CoM)/',re.I),
 'secret':re.compile(rb'gh(?:p|o|u|s|r)_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|sk-proj-[A-Za-z0-9_-]{20,}|-----BEGIN (?:RSA |OPENSSH )?PRIVATE KEY-----')}
METADATA_SCHEMAS=json.loads((Path(__file__).resolve().parents[1]/'metadata/allowed_metadata_schemas.json').read_text())
def metadata_csv_allowed(name,data):
 if name not in METADATA_SCHEMAS:return False
 try:
  rows=list(csv.reader(io.StringIO(data.decode('utf-8'))));return bool(rows) and rows[0]==METADATA_SCHEMAS[name] and all(len(r)==len(rows[0]) for r in rows[1:])
 except (UnicodeError,csv.Error):return False

RESOURCE_FILE=Path(__file__).resolve().parents[1]/'metadata/authorized_resources_20261018.json'
RESOURCE_AUTH=json.loads(RESOURCE_FILE.read_text()) if RESOURCE_FILE.exists() else {}
ALLOWED_EXT={'.json','.py','.sh','.md','.yaml','.yml','.lock','.cff','.txt'}
def scan(root,exclude_git=False):
 root=Path(root);findings=[];files=[];git_present=False
 def check(name,data):
  normalized=name.split('UTR-data-pipelines/',1)[-1]
  if normalized in RESOURCE_AUTH:
   rule=RESOURCE_AUTH[normalized]
   if hashlib.sha256(data).hexdigest()!=rule['sha256'] or len(data)!=rule['bytes']:
    findings.append({'path':name,'finding':'AUTHORIZED_RESOURCE_HASH_MISMATCH'});return
   try:
    fmt=rule.get('format','delimited');decoded=gzip.decompress(data) if normalized.endswith('.gz') else data
    if fmt=='xlsx':
     with zipfile.ZipFile(io.BytesIO(data)) as workbook:
      safe_archive_members(workbook.namelist())
      if workbook.testzip() is not None:raise ValueError('workbook CRC')
      if any(stat.S_ISLNK(i.external_attr>>16) or i.filename.endswith(('vbaProject.bin','.exe','.py','.sh')) for i in workbook.infolist()):raise ValueError('executable workbook content')
      for member in workbook.infolist():
       if not member.is_dir():
        payload=workbook.read(member)
        if PATTERNS['secret'].search(payload):findings.append({'path':name,'finding':'secret'})
    else:
     if fmt=='delimited':
      rr=csv.reader(io.StringIO(decoded.decode('utf-8')),delimiter=rule.get('delimiter',','));header=next(rr)
      if header!=rule['header'] or any(len(r)!=len(header) for r in rr):raise ValueError('schema')
     for tag,pattern in PATTERNS.items():
      if pattern.search(normalized.encode()+b'\n'+decoded):findings.append({'path':name,'finding':tag})
    files.append({'path':name,'sha256':rule['sha256'],'bytes':len(data),'authorized_resource_kind':rule['kind']})
   except Exception:findings.append({'path':name,'finding':'INVALID_AUTHORIZED_RESOURCE'})
   return
  if '.git' in Path(name).parts:findings.append({'path':name,'finding':'GIT_HISTORY_REQUIRES_EXPLICIT_REVIEW'})
  if Path(name).suffix not in ALLOWED_EXT and Path(name).name not in ['LICENSE','.gitignore','.python-version'] and not metadata_csv_allowed(name,data):findings.append({'path':name,'finding':'NON_CODE_ASSET'})
  for tag,pattern in PATTERNS.items():
   if pattern.search(name.encode()+b'\n'+data):findings.append({'path':name,'finding':tag})
  files.append({'path':name,'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data)})
  if zipfile.is_zipfile(io.BytesIO(data)):
   if name.count('!')>=5 or len(data)>50000000:
    findings.append({'path':name,'finding':'ARCHIVE_BUDGET_EXCEEDED'});return
   with zipfile.ZipFile(io.BytesIO(data)) as nested:
    budget=0
    for member in nested.infolist():
     budget+=member.file_size
     if budget>100000000:
      findings.append({'path':name,'finding':'ARCHIVE_BUDGET_EXCEEDED'});break
     try:safe_archive_members([member.filename])
     except Blocked:findings.append({'path':name+'!'+member.filename,'finding':'UNSAFE_ARCHIVE_MEMBER'});continue
     if stat.S_ISLNK(member.external_attr>>16):findings.append({'path':name+'!'+member.filename,'finding':'SYMLINK'});continue
     if not member.is_dir():check(name+'!'+member.filename,nested.read(member))

  elif name.endswith(('.tar','.tar.gz','.tgz','.tar.bz2','.tar.xz')):
   if name.count('!')>=5 or len(data)>50000000:
    findings.append({'path':name,'finding':'ARCHIVE_BUDGET_EXCEEDED'});return
   try:
    with tarfile.open(fileobj=io.BytesIO(data),mode='r:*') as nested:
     budget=0
     for member in nested:
      budget+=member.size
      if budget>100000000:
       findings.append({'path':name,'finding':'ARCHIVE_BUDGET_EXCEEDED'});break
      try:safe_archive_members([member.name])
      except Blocked:findings.append({'path':name+'!'+member.name,'finding':'UNSAFE_ARCHIVE_MEMBER'});continue
      if member.issym() or member.islnk():findings.append({'path':name+'!'+member.name,'finding':'SYMLINK'});continue
      if member.isfile():check(name+'!'+member.name,nested.extractfile(member).read())
   except tarfile.TarError:findings.append({'path':name,'finding':'INVALID_ARCHIVE'})

 if root.is_file() and root.suffix=='.zip':
  try:validate_zip(root)
  except Blocked:findings.append({'path':root.name,'finding':'UNSAFE_ARCHIVE_MEMBER'})
  with zipfile.ZipFile(root) as z:
   for n in z.namelist():
    if not n.endswith('/'):check(n,z.read(n))
 elif root.is_file() and tarfile.is_tarfile(root):
  with tarfile.open(root) as tar:
   for m in tar.getmembers():
    try:safe_archive_members([m.name])
    except Blocked:findings.append({'path':m.name,'finding':'UNSAFE_ARCHIVE_MEMBER'})
    if m.issym() or m.islnk():findings.append({'path':m.name,'finding':'SYMLINK'})
    elif m.isfile():check(m.name,tar.extractfile(m).read())
 else:
  for p in sorted(root.rglob('*')):
   if exclude_git and '.git' in p.relative_to(root).parts:continue
   if p.is_symlink():findings.append({'path':str(p.relative_to(root)),'finding':'SYMLINK'});continue
   if '.git' in p.relative_to(root).parts:git_present=True
   if p.is_file():
    name=p.relative_to(root).as_posix()
    check(name,p.read_bytes())
  if git_present:findings.append({'path':'.git','finding':'GIT_HISTORY_REQUIRES_EXPLICIT_REVIEW'})
 return {'status':'PUBLIC_SAFE_ALLOWLIST_STRUCTURE_CHECKED' if not findings else 'BLOCKED_PRIVATE_CONTENT','findings':findings,'files':files,'sample_data_packaged':any('SOURCE_DATA' in r.get('authorized_resource_kind','') for r in files),'git_history':'NOT_PRESENT' if not git_present else 'REVIEW_REQUIRED','publish':'PENDING_INVESTIGATOR_REVIEW','rights_clearance':'NOT_ESTABLISHED_BY_PRIVACY_SCAN'}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--root',required=True);ap.add_argument('--out',required=True);ap.add_argument('--exclude-git',action='store_true',help='Working-tree scan only; staging and full Git history must be audited separately');a=ap.parse_args();r=scan(a.root,a.exclude_git);dump(a.out,r);print(json.dumps({'status':r['status'],'findings':len(r['findings']),'files':len(r['files'])}));raise SystemExit(3 if r['findings'] else 0)
