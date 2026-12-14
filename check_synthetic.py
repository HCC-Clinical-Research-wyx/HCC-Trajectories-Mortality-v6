"""Offline tests on generated examples only. No clinical data or R installation required."""
from __future__ import annotations
import csv
import os
from pathlib import Path
import subprocess
import sys
from datetime import datetime, timedelta
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parent
def main():
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit("Run with Python 3.10+ without -O.")
    sys.dont_write_bytecode=True
    sys.path[:0]=[str(ROOT/x) for x in ("cohort","lab")]
    # Only pure helpers run in this process. No table is opened by these imports.
    import restore_cohort as cohort
    import rebuild_lab as lab
    passed=[]
    def check(ok, label):
        if not ok:raise RuntimeError("Synthetic check failed: "+label)
        passed.append(label)

    # Generated identifiers and dates are deliberately unrelated to the source files.
    start=datetime(2000,1,1,12)
    def admission(key,h,end=None,calendar_day=None):
        def when(x): return (start+timedelta(hours=x)).isoformat(sep=" ")
        died=int(end is not None or calendar_day is not None)
        return {"subject_id":"toy-person-"+key,"hadm_id":"toy-admission-"+key,
                "strict_hcc":True,"primary_liver_cancer":True,
                "admittime":when(0),"dischtime":when(h),"deathtime":when(end) if end is not None else "",
                "in_hospital_death":int(end is not None),"death_30d":died,"death_90d":died,
                "death_365d":died,"dod":when(end)[:10] if end is not None else (calendar_day or "")}
    rows=[admission("a",24),admission("b",24,24),admission("c",12,calendar_day="2000-01-02"),
          admission("d",96),admission("e",80,80)]
    flags=list(map(cohort.timing,rows))
    check(flags[0]["status24"]=="discharged_alive","discharge exactly at landmark")
    check(flags[1]["status24"]=="inpatient_death","death exactly at landmark")
    check(flags[2]["status24"]=="postdischarge_ambiguous","date overlaps landmark")
    check(flags[2]["status48"]=="postdischarge_known_death","date before landmark")
    check(flags[3]["restricted_days_midnight"]==87.0,"restricted horizon")
    check(abs(flags[4]["restricted_days_midnight"]-8/24)<1e-9,"time since landmark")
    check(all(bool(a[f"risk{h}"])==lab.survival(b,h) for a,b in zip(flags,rows)
              for h in (24,48,72)),"independent eligibility rules")
    parts=cohort.landmark_counts(flags)
    check(all(x["admissions"]==len(rows) for x in parts),"landmark partition")
    check(all(x["inpatient_alive"]==sum(a["risk"+str(x["landmark_h"])] for a in flags)
              for x in parts),"risk-set reconciliation")
    # Exact right boundary at hour 72 is included after the time filter.
    ev=[dict(hadm_id="toy",biomarker="wbc",hours_from_admission=h,valuenum=i)
        for i,h in enumerate((-1,0,23.5,24,47.5,48,72))]
    windows,groups=lab.windows(ev)
    check(len(groups[("toy","wbc")])==len(ev)-1,"exclude negative offsets")
    check({r["window"]:r["median"] for r in windows}==dict(zip(lab.WIN,[1.5,3.5,5.5])),
          "boundary allocation and within-window medians")
    check(lab.scores(None,1,1,130)==(None,None),"missing score component")
    check(lab.scores(1,1,8,120)==lab.scores(1,1,4,125),"score bounds")
    sample=rows[3].copy()
    for m in lab.CORE:
        for j,w in enumerate(lab.WIN):
            sample[m+"_"+w+("" if m=="meld_na" else "_median")]=None if m=="wbc" and j==1 else j+1
    cuts=lab.landmark_rows([sample])
    check([r["common_complete"] for r in cuts]==[1,0,0],"paired window requirement")
    check(cuts[-1]["eligible_wbc"]==1,"trajectory eligibility with a missing middle value")
    check(cuts[-1]["delta_meld_na"]==1,"direction of change")
    print("MIMIC-style synthetic checks passed:",len(passed),flush=True)
    with TemporaryDirectory(prefix="hcc-synthetic-") as tmp:
        env={k:v for k,v in os.environ.items() if not k.startswith(("HCC_","MIMIC_","LCMM_","EICU_"))}
        env.update(HCC_REBUILD_WORK=tmp,HCC_AUDIT="0",PYTHONDONTWRITEBYTECODE="1")
        print("The eICU synthetic test includes a deliberate first/last-value mismatch.",flush=True)
        subprocess.run([sys.executable,"-X","utf8","-B",str(ROOT/"eicu/restore_eicu.py"),"--test"],
                       env=env,cwd=tmp,check=True)
        with (Path(tmp)/"eicu_v2/synthetic_checks.csv").open(encoding="utf-8-sig",newline="") as f:
            e=list(csv.DictReader(f))
        check(len(e)>0 and all(row["passed"]=="1" for row in e),"eICU synthetic report")
        print("Total synthetic cases passed:",len(passed)-1+len(e))
    print("Synthetic checks validate code paths only. Full statistical replication requires controlled data.")
if __name__=='__main__':main()
