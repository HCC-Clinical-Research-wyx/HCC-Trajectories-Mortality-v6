"""One local entry point for the eICU-CRD 2.0 source checks.
No network access. Outputs go to a private work area outside the code folder.
"""
import argparse, csv, os, subprocess, shutil, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def require(cond,t):
    if not cond: raise RuntimeError(t)

def load(f):
    with f.open(encoding='utf-8-sig',newline='') as z:
        return list(csv.DictReader(z))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,required=True,help='Directory of authorized eICU-CRD 2.0 compressed tables')
    ap.add_argument('--work',type=Path,required=True,help='Separate restricted local working directory')
    ap.add_argument('--archive',type=Path,help='Optional original study ZIP, used for historical comparisons')
    ap.add_argument('--manifest',action='store_true',help='Check all 32 entries against the complete local SHA256SUMS.txt')
    ap.add_argument('--extra',action='store_true',help='Run independent patient, APACHE and timing checks; requires apachePatientResult.csv.gz')
    ap.add_argument('--mimic-table',type=Path,help='Optional strict rebuilt MIMIC feature file for prediction-origin audit, with --archive')
    ap.add_argument('--rscript',help='Rscript binary if absent from PATH')
    args=ap.parse_args()
    source=args.source.resolve();work=args.work.resolve()
    require(source.is_dir() and not work.is_relative_to(source) and not work.is_relative_to(ROOT),
            "Require a full source directory and a separate work area.")
    require(not args.mimic_table or args.archive,"Prediction-origin check needs --archive.")
    require(not args.archive or args.archive.is_file(),"Missing specified archive.")
    require(not args.mimic_table or args.mimic_table.is_file(),"Missing MIMIC input.")
    r=args.rscript or os.environ.get("RSCRIPT") or shutil.which("Rscript")
    if not r:
        x=Path(os.environ.get("LOCALAPPDATA","."))/"Programs/R/R-4.6.1/bin/Rscript.exe"
        if x.is_file():r=str(x)
    require(r,"Set RSCRIPT to a working Rscript installation.")
    tmp=work/'tmp'
    tmp.mkdir(exist_ok=True,parents=True,mode=0o700)
    root=work/'eicu_v2'/'from_source'
    root.mkdir(exist_ok=True,parents=True)
    status=work/'eicu_workflow_status.csv'
    header="completed,manifest_checked,upstream_verified,cohort_crosscheck,extra_checks,checked_predictions\n"
    status.write_text(header+"0,0,0,0,0,0\n",encoding='utf8')
    env=os.environ.copy()
    env.update(HCC_REBUILD_WORK=str(work),HCC_ZIP=str(args.archive.resolve()) if args.archive else "",
               HCC_AUDIT="1" if args.mimic_table else "0",HCC_MIMIC_TABLE=str(args.mimic_table.resolve()) if args.mimic_table else "",
               TMP=str(tmp),TEMP=str(tmp),TMPDIR=str(tmp),PYTHONDONTWRITEBYTECODE="1")
    def execute(name,*params):
        runner=[r,"--vanilla"] if name.endswith(".R") else [sys.executable,"-X","utf8","-B"]
        print("Running",name,flush=True)
        subprocess.run([*runner,str(ROOT/'eicu'/name),*map(str,params)],env=env,cwd=work,check=True)
    if args.manifest: execute('verify_eicu.py',source,'--output',root/'integrity')
    execute('restore_eicu.py','--raw',source,*(["--verify"] if args.archive else []))
    info=load(root/'run_status.csv')[0]
    require(int(info['upstream_verified'])==int(bool(args.archive)),"Unexpected raw verification status.")
    if args.archive:
        audit=load(root/'table_comparisons.csv')
        expected={t['table']:(int(t['records']),int(t['columns']))
                  for t in load(root/'input_tables.csv') if t['source']=='archived'}
        require(len(audit)==len(expected)==7 and {t['table'] for t in audit}==set(expected) and
                all(int(t['passes_keyed_comparison'])==1 and
                    (int(t['actual_rows']),int(t['fields']))==expected[t['table']] and
                    int(t['compared_cells'])==int(t['actual_rows'])*int(t['fields'])>0
                    for t in audit),"Source comparison differs.")
    av=["--archive",args.archive.resolve()] if args.archive else []
    execute('verify_cohort.py','--raw',source,'--windows',root/'private/eicu_hcc_window_summaries.csv.gz',
            '--out',root/'independent',*av)
    execute('endpoints.R','from_source')
    flow={r['metric']:int(r['value']) for r in load(root/'independent/independent_cohort_flow.csv')}
    require(all(int(info[k])==flow[m] for k,m in [
        ('qualifying_icu_units','distinct_units_with_code'),
        ('selected_hospital_stays','retained_qualifying_hospital_stays'),
        ('unique_patients','unique_people')]),"Independent cohort counts differ.")
    status_rows=load(root/'outcomes/status_counts.csv')
    baseline=next(r for r in status_rows if r['model']=='source')
    require(int(baseline['unknown'])==flow['hospital_status_missing'] and
            int(baseline['observed_deaths'])==flow['hospital_death_observed'] and
            int(baseline['observed_survivors'])==flow['hospital_alive_observed'],
            "Independent discharge counts differ.")
    samples={(r['landmark'],r['model']):r for r in status_rows if r['model'] in ('current','history')}
    eligibility=load(root/'independent/diagnosis_timing_eligibility.csv')
    require({(r['landmark_hours'],r['population']):r['eligible_stays'] for r in eligibility
             if r['population'] in ('current','history')}=={k:r['stays'] for k,r in samples.items()},
            "Independent landmark eligibility differs.")
    if args.extra:
        execute('audit_eicu_outcomes.py','--source',source,'--out',root/'extra',*av)
        t=load(root/'extra/combined_timing.csv')
        u=eligibility
        labs=load(root/'extra/laboratory_audit.csv')[0]
        require(labs['unique_assays']==info['lab_records'] and labs['windows']==info['window_records'],
                "Independent laboratory counts differ.")
        require(len(t)==len(samples) and {(r['landmark_hour'],r['model']) for r in t}==set(samples),
                "Unexpected timing table keys.")
        for row in t:
            s=samples[row['landmark_hour'],row['model']]
            require(row['original_deaths']==s['observed_deaths'] and row['original_known']==s['known'],
                    "Landmark outcome discrepancy.")
            other=[r for r in u if r['landmark_hours']==row['landmark_hour'] and r['population']==row['model']]
            require(len(other)==1 and row['diagnosis_by_landmark']==other[0]['code_by_landmark']
                    and row['original_n']==other[0]['eligible_stays'],"Diagnostic timing discrepancy.")
    status.write_text(header+f"1,{int(args.manifest)},{int(bool(args.archive))},1,{int(args.extra)},{int(bool(args.mimic_table))}\n",encoding='utf8')
    print("Finished. Only examine aggregate outputs for sharing. Keep all private/ data restricted.")
if __name__=="__main__":
    try:main()
    except subprocess.CalledProcessError as ex:sys.exit("Check failed, exit code "+str(ex.returncode))
    except RuntimeError as ex:sys.exit(str(ex))

