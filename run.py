"""Run reconstructed extraction and trajectory fits in a protected working directory."""
import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path
from datetime import datetime

ROOT=Path(__file__).resolve().parent
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work",type=Path,help="Private work area outside this code tree")
    ap.add_argument("--mimic",type=Path,help="Path to credentialed MIMIC-IV 2.2 ZIP")
    ap.add_argument("--archive",type=Path,help="Trusted original results archive, for checks only")
    ap.add_argument("--stage",choices=["extract","models","associations","secondary","clinical","all","core","eicu-check"],default="core")
    ap.add_argument("--verify",action="store_true",help="Audit against the trusted private archive and run the separate final-step replay")
    ap.add_argument("--refresh",action="store_true",help="Force a fresh scan of labevents")
    ap.add_argument("--jobs",type=int,default=2,help="Number of R workers for independent LCMM fits")
    ap.add_argument("--rscript",help="Rscript binary if not on PATH")
    ap.add_argument("--eicu-source",type=Path,help="Optional full eICU v2.0 ZIP or directory for eicu-check, compared to the private archive")
    opt=ap.parse_args()
    if opt.eicu_source and opt.stage not in ("all","eicu-check"):ap.error("Use --stage eicu-check for source verification")
    if opt.eicu_source and opt.stage=="all" and not opt.verify:ap.error("Use --verify with --eicu-source and --stage all")
    if not __debug__ or opt.jobs<1:ap.error("Use normal Python and at least one worker")
    loc=opt.work or os.getenv("HCC_REBUILD_WORK")
    if not loc: ap.error("Specify --work or HCC_REBUILD_WORK for local restricted outputs.")
    private=Path(loc).expanduser().resolve()
    if private.is_relative_to(ROOT): ap.error("Use a protected directory outside the distributed code.")
    env=os.environ.copy()
    stage=opt.stage
    extract=stage in ("all","extract","core")
    fit=stage in ("all","core","models")
    assoc=fit or stage=="associations"
    secondary=stage in ("secondary","all")
    clinical=stage in ("clinical","all")
    check=opt.verify or stage=="eicu-check"
    raw=Path(opt.mimic or env.get("MIMIC_ZIP","mimic-iv-2.2.zip")).resolve()
    study=Path(opt.archive or env.get("HCC_ZIP","trusted_study_archive.zip")).resolve()
    if (extract or clinical) and not raw.is_file():ap.error("MIMIC-IV 2.2 archive not found")
    if check and not study.is_file():ap.error("Verification needs a trusted original archive")
    if fit or assoc or secondary or ((stage=="eicu-check") and (private/"lab/analytic_strict_hcc_dynamic_features.csv.gz").is_file()):
        r=opt.rscript or env.get("RSCRIPT") or shutil.which("Rscript")
        if not r:
            guess=Path(env.get("LOCALAPPDATA","."))/"Programs/R/R-4.6.1/bin/Rscript.exe"
            if guess.is_file():r=str(guess)
        if not r:ap.error("Set RSCRIPT or install R with lcmm")
    private.mkdir(parents=True,exist_ok=True,mode=0o700)
    tmp=private/"tmp"
    tmp.mkdir(exist_ok=True,mode=0o700)
    # Source rows, matrices, labels and fitted objects never enter the code directory.
    env.update(HCC_REBUILD_WORK=str(private),MIMIC_ZIP=str(raw),
               HCC_ZIP=str(study if check else private/"unused_no_archive"),
               HCC_AUDIT=str(int(check)),HCC_COHORT_DIR=str(private/"cohort"),
               HCC_COHORT=str(private/"cohort/cohort_hcc_dynamic.csv.gz"),
               HCC_LAB_SUMMARY=str(private/"audit/lab"),LCMM_DIR=str(ROOT/"lcmm"),
               LCMM_INPUT="rebuilt",LCMM_SAVE_PRIVATE="1",LCMM_CORES=str(opt.jobs),
               LCMM_OUT=str(private/"lcmm/results"),LCMM_MODE="both" if check else "independent",
               LCMM_COMPARE_ARCHIVE=str(int(check)),LCMM_STARTS="10",LCMM_SHORT_ITER="25",
               LCMM_SEED="2604936",HCC_SENS_STARTS="8",HCC_KEEP_PRIVATE="0",
               TEMP=str(tmp),TMP=str(tmp),TMPDIR=str(tmp),PYTHONDONTWRITEBYTECODE="1")
    if not env.get("LCMM_R_LIB") and (private/"lcmm/library").is_dir():
        env["LCMM_R_LIB"]=str(private/"lcmm/library")
    if env.get("LCMM_R_LIB"):env["LCMM_R_LIB"]=str(Path(env["LCMM_R_LIB"]).resolve())
    def call(name,*args):
        p=ROOT/name
        if p.suffix==".py": cmd=[sys.executable,"-X","utf8","-B",str(p)]
        else:cmd=[r,"--vanilla",str(p)]
        print(datetime.now().strftime("%H:%M:%S"),name,flush=True)
        subprocess.run(cmd+list(args),env=env,cwd=private,check=True)
    if extract:
        flags=[] if check else ["--no-verify"]
        call("cohort/restore_cohort.py","--summary-dir",str(private/"audit/cohort"),*flags)
        flags=[] if check else ["--source-only"]
        if opt.refresh:flags.append("--refresh")
        call("lab/rebuild_lab.py",*flags)
    if fit:call("lcmm/run_lcmm.R")
    if assoc:call("lcmm/rebuild_associations.R")
    if secondary:
        from extend import launch
        launch(r,ROOT,private,env,check,opt.jobs)
    if clinical:call("extra/run_extra.py","--no-compare")
    if stage=="eicu-check" or (stage=="all" and check):
        source_mode="archived"
        if opt.eicu_source:
            call("eicu/restore_eicu.py","--raw",str(opt.eicu_source.resolve()),"--verify")
            source_mode="from_source"
        else:
            call("eicu/restore_eicu.py","--archive-check")
        if (private/"lab/analytic_strict_hcc_dynamic_features.csv.gz").is_file():
            call("eicu/endpoints.R",source_mode)
        else:
            print("Cohort and laboratory checks finished. MIMIC model-origin check requires the extract stage.")
    print("Finished. Keep the entire private work area restricted.",flush=True)
if __name__=="__main__":
    try:main()
    except subprocess.CalledProcessError as ex:sys.exit("A stage stopped with status "+str(ex.returncode))

