"""HCC manuscript reproduction. Only local credentialed database files are used by default."""
from __future__ import annotations
import argparse
from pathlib import Path
import hashlib
import os
import sys
import shutil
import subprocess
import time
import csv
import platform

ROOT = Path(__file__).resolve().parent
STAGES = {
    'extract': ('extract',),
    'eicu': ('eicu',),
    'clinical': ('clinical',),
    'models': ('models',),
    'secondary': ('secondary',),
    'imputation': ('imputation/run_imputation.R','full/mi_coefficients.R'),
    'prediction': ('prediction/run_prediction.R',),
    'pool': ('full/pool_shrink.R',),
    'baseline': ('full/baseline.R',),
    'transfer': ('full/eicu_transfer.R',),
    'survival': ('survival/run_survival.R',),
    'trajectories': ('full/class_descriptions.R','full/flow.R','full/rmst.R','full/posterior.R'),
    'interventions': ('full/interventions.R','full/posterior_treatment.R'),
    'graphics': ('full/Fig2.R','full/S2.R','full/flow_plots.R','full/clinical_plots.R'),
    'tables': ('full/tables.py',),
    'validate': ('full/validate.py',),
}
def verify_code(strict=False):
    """Check original bytes. Strict mode also refuses any unlisted working file."""
    manifest=ROOT/'SHA256SUMS.txt'
    if not manifest.is_file() or manifest.is_symlink():
        raise SystemExit("Missing regular source release manifest.")
    listed=set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, sep, name=line.partition("  ")
        path=ROOT/name
        if (not sep or not name or name in listed or Path(name).is_absolute()
            or ".." in Path(name).parts or Path(name).as_posix()!=name
            or path.is_symlink() or not path.resolve().is_relative_to(ROOT)
            or not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest()!=digest):
            raise SystemExit("Source manifest verification failed. Re-extract a trusted copy.")
        listed.add(name)
    if not {"README.md","reproduce.py","check_synthetic.py","multistart/protocol.sha256"}<=listed:
        raise SystemExit("Incomplete release manifest.")
    print("Source manifest verified for",len(listed),"files.")
    if strict:
        allowed=listed|{manifest.name}
        found=set()
        for base,folders,files in os.walk(ROOT,followlinks=False,onerror=raise_io):
            root=Path(base)
            if root==ROOT and ".git" in folders:
                folders.remove(".git")
            for item in folders+files:
                p=root/item
                if p.is_symlink() or getattr(p,"is_junction",lambda:False)():
                    raise SystemExit("Links are not permitted in the publication tree.")
            for item in files:
                p=root/item
                rel=p.relative_to(ROOT).as_posix()
                if (rel not in allowed or
                    (p.suffix not in {".py",".R",".md"} and rel not in
                     {".gitignore",".gitattributes","multistart/protocol.sha256",manifest.name})):
                    raise SystemExit("Unlisted or disallowed file. Do not publish this folder.")
                found.add(rel)
        if found!=allowed:raise SystemExit("Release file list discrepancy.")
        print("Release tree verified. Git history must be reviewed separately.")

def raise_io(exc):
    raise SystemExit("Unable to inspect every release directory.") from exc

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work',type=Path,help='New restricted workspace outside the code and data folders')
    ap.add_argument('--mimic',type=Path,help='MIMIC-IV v2.2 ZIP')
    ap.add_argument('--eicu',type=Path,help='eICU-CRD 2.0 directory with gzipped tables and release manifest')
    ap.add_argument('--jobs',type=int,default=3,help='LCMM workers')
    ap.add_argument('--rscript',help='Path to the Rscript executable')
    ap.add_argument('--r-library',type=Path,help='Optional additional R library (applies to all modules)')
    ap.add_argument('--archive',type=Path,help='Optional trusted study archive for a separate verification run only')
    ap.add_argument('--only',nargs='+',choices=list(STAGES),help='Run named stages in workflow order. Reuse prerequisite files.')
    ap.add_argument('--check-code',action='store_true',help='Verify the release manifest, then exit')
    ap.add_argument('--check-release',action='store_true',help='Check hashes and reject any unlisted file outside .git')
    a=ap.parse_args()
    if a.check_code or a.check_release:return verify_code(a.check_release)
    if not __debug__ or sys.version_info<(3,10):ap.error("Use Python 3.10+ without -O.")
    if not a.work or a.jobs<1:ap.error('Set --work and a positive worker count')
    work=a.work.expanduser().resolve()
    if work.is_relative_to(ROOT) or ROOT.is_relative_to(work):ap.error('Use a separate work directory')
    stages=[x for x in STAGES if not a.only or x in a.only]
    if a.mimic:a.mimic=a.mimic.expanduser().resolve()
    if a.eicu:a.eicu=a.eicu.expanduser().resolve()
    if set(stages)&{'extract','clinical'} and (not a.mimic or not a.mimic.is_file()):ap.error('Missing --mimic ZIP')
    if 'eicu' in stages and (not a.eicu or not a.eicu.is_dir() or work.is_relative_to(a.eicu) or a.eicu.is_relative_to(work)):
        ap.error('Specify --eicu and a separate protected working directory')
    if a.archive:
        a.archive=a.archive.expanduser().resolve()
        if not a.archive.is_file():ap.error('Trusted verification archive not found')
    if not a.only and work.exists() and any(work.iterdir()):
        ap.error("Choose a fresh --work for the full run. Use --only to rerun specific stages.")
    r=a.rscript or os.getenv('RSCRIPT') or shutil.which('Rscript')
    if not r:ap.error('Set --rscript or put Rscript on PATH')
    r=shutil.which(r)
    if not r:ap.error('Rscript unavailable')
    work.mkdir(mode=0o700,parents=True,exist_ok=True)
    tmp=work/'tmp'
    tmp.mkdir(mode=0o700,exist_ok=True)
    env=os.environ.copy()
    env.update(HCC_REBUILD_WORK=str(work),HCC_AUDIT=str(int(bool(a.archive))),
               HCC_ZIP=str(a.archive or work/'unused_no_archive'),RSCRIPT=r,
               MIMIC_ZIP=str(a.mimic or work/'not_used'),LC_COLLATE='C',
               TMP=str(tmp),TEMP=str(tmp),TMPDIR=str(tmp),PYTHONDONTWRITEBYTECODE='1')
    # Keep Unicode folder names usable in R. Use a UTF-8-capable locale on Windows.
    env.pop("LC_ALL",None)
    if os.name=="nt":
        # R for Windows UCRT does not accept the Unix spelling C.UTF-8.
        env.update(LC_ALL="English_United States.utf8", LC_CTYPE="English_United States.utf8", LANG="English_United States.utf8")
    env["LANGUAGE"]="en"
    if a.r_library:
        lib=a.r_library.expanduser().resolve()
        if not lib.is_dir():ap.error('R library directory not found')
        env.update(HCC_R_LIB=str(lib),LCMM_R_LIB=str(lib))
        env['R_LIBS_USER']=os.pathsep.join(filter(None,[str(lib),env.get('R_LIBS_USER')]))
    py=[sys.executable,'-X','utf8','-B']
    def call(argv):
        subprocess.run([str(v) for v in argv],env=env,cwd=work,check=True)
    def step(x):
        if x.endswith('.R'):call([r,'--vanilla',ROOT/x])
        elif x.endswith('.py'):call(py+[ROOT/x])
        elif x=='eicu':
            flags=['--archive',a.archive,'--mimic-table',work/'lab/analytic_strict_hcc_dynamic_features.csv.gz'] if a.archive else []
            call(py+[ROOT/'full_source.py','--source',a.eicu,'--work',work,'--manifest','--extra',*flags])
        else:
            flags=['--refresh'] if x=='extract' else []
            if a.archive:flags+=['--verify','--archive',a.archive]
            call(py+[ROOT/'run.py','--stage',x,'--jobs',a.jobs,'--work',work,*flags])
    if not a.only:
        call([r,'--vanilla',ROOT/'full/preflight.R'])
    log=work/'stage_status.csv'
    with log.open('a',newline='',encoding='utf-8') as f:
        writer=csv.writer(f)
        if log.stat().st_size==0:writer.writerow(['stage','status','seconds','python','archive_check'])
        for stage in stages:
            start=time.monotonic()
            print('Starting',stage,flush=True)
            ok=False
            try:
                for x in STAGES[stage]:step(x)
                ok=True
            finally:
                writer.writerow([stage,'completed' if ok else 'failed',round(time.monotonic()-start,2),
                                 platform.python_version(),int(bool(a.archive))])
                f.flush()
    print('Completed:',', '.join(stages))
    print('Keep the entire work area restricted. Review aggregate tables before disclosure.')
if __name__=='__main__':
    try: main()
    except subprocess.CalledProcessError as e:sys.exit(f"Workflow halted with status {e.returncode}. Check stage_status.csv.")

