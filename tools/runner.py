import argparse,json,os,sys
from pathlib import Path
sys.dont_write_bytecode=True
REPO=Path(__file__).resolve().parents[1];sys.path.insert(0,str(REPO))
from runtime.core import *
def main():
 ap=argparse.ArgumentParser(description='Independent public-source engineering stages. No training or publication.')
 ap.add_argument('--experiment-dir',type=Path,required=True);ap.add_argument('--stage',choices=['download','qc','split','verify','all'],default='all');ap.add_argument('--data-root',type=Path,default=REPO/'work');ap.add_argument('--offline',action='store_true');ap.add_argument('--resume',action='store_true');ap.add_argument('--force-download',action='store_true');ap.add_argument('--verify-download',action='store_true');ap.add_argument('--dataset-version');a=ap.parse_args()
 exp=a.experiment_dir.name;root=a.data_root.resolve();stage=a.stage
 try:
  if sys.version_info[:3]!=(3,12,3):fail('BLOCKED_RUNTIME_VERSION','CPython 3.12.3 required; set PYTHON_BIN')
  if exp not in ALLOW or a.experiment_dir.resolve()!=(REPO/'experiments'/exp).resolve():fail('BLOCKED_EXPERIMENT','not allowlisted')
  if a.data_root.is_symlink() or 'private_resources' in str(root).lower():fail('BLOCKED_PRIVATE_PATH','data root not permitted')
  root.mkdir(parents=True,exist_ok=True);marker=root/'.noncom_workspace.json'
  if not marker.exists():
   if any(root.iterdir()):fail('BLOCKED_LEGACY_WORKSPACE','new empty workspace required')
   dump(marker,{'kind':'INDEPENDENT_PUBLIC_DOWNLOAD_WORKSPACE','version':1})
  elif js(marker).get('kind')!='INDEPENDENT_PUBLIC_DOWNLOAD_WORKSPACE':fail('BLOCKED_LEGACY_WORKSPACE','invalid marker')
  for entry in root.rglob('*'):
   if entry.is_symlink():fail('BLOCKED_PRIVATE_PATH','workspace symlink')
  # Deny scientific file access outside the new code/workspace; allow Python/system TLS files only.
  def audit(event,args):
   if event=='open' and isinstance(args[0],(str,bytes)):
    p=Path(os.fsdecode(args[0])).resolve()
    if p.is_relative_to(REPO) or p.is_relative_to(root):return
    if p.is_relative_to(Path(sys.prefix)) or p.is_relative_to('/usr') or p.is_relative_to('/etc') or p.is_relative_to('/dev'):return
    raise Blocked('BLOCKED_EXTERNAL_FILE_ACCESS','outside isolated code/workspace')
   if event.startswith('socket.') and (a.offline or a.verify_download) and event in ['socket.connect','socket.getaddrinfo']:raise Blocked('BLOCKED_OFFLINE_NETWORK','network forbidden')
  sys.addaudithook(audit)
  cfg=js(a.experiment_dir/'experiment.yaml');sources=js(a.experiment_dir/'sources.yaml');validate_config(cfg)
  if a.dataset_version and a.dataset_version!=cfg.get('dataset_version'):fail('BLOCKED_VERSION','dataset version is not authorized for this runner')
  if cfg['public_release_authorization'] not in ['NOT_AUTHORIZED',False] or cfg['scientific_admission_status']!='CANDIDATE_ONLY':fail('BLOCKED_ROLE_CONFLICT','unapproved role/publication mutation')
  if cfg['implementation'] not in ['PILOT','C1_DAVID','C2_RABANI']:fail('NOT_IMPLEMENTED','outside B1; empty interface has no dataset handler')
  if cfg['role'] not in ['GROWTH_PROXY','ENDOGENOUS_TRANSCRIPT_CONTEXT_PROXY','RETENTION_RATIO_REPORTER','A_MINUS_FIXED_REPORTER_HALF_LIFE']:fail('BLOCKED_ROLE_CONFLICT','wrong study phenotype role')
  stages=['download','qc','split','verify'] if stage=='all' else [stage]
  for stage in stages:
   if stage=='download':
    receipts=[download_asset(root,exp,s,a.offline or a.verify_download,a.resume,a.force_download) for s in sources['assets']]
    dump(root/'receipts'/exp/'download_receipt.json',{'status':'PARTIAL_SOURCE' if sources['required_unresolved'] else 'NETWORK_VERIFIED_ALL_DECLARED_REQUIRED','assets':receipts,'required_unresolved':sources['required_unresolved'],'offline':a.offline,'cold_start_claim':False})
    if sources['required_unresolved']:fail('BLOCKED_REQUIRED_ASSET',sources['required_unresolved'])
    result={'assets':len(receipts),'methods':[r['method'] for r in receipts]}
   else:
    receipt=root/'receipts'/exp/'download_receipt.json'
    if not receipt.exists():fail('BLOCKED_REQUIRED_ASSET','download receipt missing')
    for s in sources['assets']:verify_asset(asset_path(root,exp,s),s)
    if exp in ['david','rabani']:
     import importlib.util
     def load(name):
      spec=importlib.util.spec_from_file_location(exp+'_'+name,REPO/'experiments'/exp/(name+'.py'));mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);return mod
     result=load('qc').main(root,cfg,sources) if stage=='qc' else load('split').generate(root,cfg) if stage=='split' else load('qc').verify(root,cfg,sources)
    else:
     result=(growth_qc(root,exp,cfg,sources) if exp=='yeast_random' else geisberg_inspect(root,exp,cfg,sources)) if stage=='qc' else split_stage(root,exp,cfg) if stage=='split' else verify_stage(root,exp,cfg,sources)
   dump(root/'receipts'/exp/(stage+'_stage.json'),{'stage':stage,'dataset_version':cfg.get('dataset_version','UNVERSIONED_ENGINEERING'), 'result':result,'UTC':utc()});print(json.dumps({'experiment':exp,'stage':stage,'status':'ENGINEERING_STAGE_COMPLETED','publish':'NOT_AUTHORIZED'}))
  return 0
 except Blocked as e:
  # Blockers are explicit nonzero results; no fake successful output.
  dump((root if (root/'.noncom_workspace.json').exists() else REPO/'work'/'invalid_invocations')/'receipts'/exp/(stage+'_BLOCKER.json'),{'status':e.code,'detail':e.detail,'stage':stage,'publish':'NOT_AUTHORIZED','UTC':utc()});print(json.dumps({'experiment':exp,'stage':stage,'status':e.code,'detail':e.detail}),file=sys.stderr);return 3
if __name__=='__main__':raise SystemExit(main())
