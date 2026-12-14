"""Reconstruct MIMIC-IV v2.2 HCC cohorts from the raw hospital module.

All row-level outputs stay in the restricted directory. The archived study
files enter ONLY the optional checks after reconstruction has finished.
"""
from collections import defaultdict
import argparse
import csv
from datetime import date, datetime, timedelta
import gzip
import io
import os
from pathlib import Path
from statistics import mean
import sys
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
RAW = Path(os.environ.get("MIMIC_ZIP", "mimic-iv-2.2.zip"))
REFERENCE = Path(os.environ.get("HCC_ZIP", "trusted_study_archive.zip"))
DEFAULT_OUT = Path(os.environ.get("HCC_COHORT_DIR", str(Path(os.environ.get("HCC_REBUILD_WORK","private_work"))/"cohort")))
EXPECTED = {"patients": 299712, "admissions": 431231, "diagnoses_icd": 4756326,
            "d_icd_diagnoses": 109775}
FIELDS = """hadm_id subject_id has_strict has_broad admittime dischtime deathtime
admission_type admit_provider_id admission_location discharge_location insurance
language marital_status race edregtime edouttime hospital_expire_flag gender
anchor_age anchor_year anchor_year_group dod age strict_hcc primary_liver_cancer
icd_code icd_version long_title cancer_definition in_hospital_death death_30d
death_90d death_365d cirrhosis viral_hepatitis alcohol_liver diabetes chronic_kidney
metastatic_cancer""".split()
FEATURE_FIELDS = """subject_id hadm_id strict_hcc primary_liver_cancer icd_code icd_version
gender age race admittime dischtime deathtime dod in_hospital_death death_30d death_90d
death_365d cirrhosis viral_hepatitis alcohol_liver diabetes chronic_kidney metastatic_cancer""".split()

# These are reconstructed *prefix* definitions. Exact agreement in this cohort
# does not identify the original rule for codes absent from these admissions.
PREFIXES = {
    "cirrhosis": ("5712 5715 5716", "K703 K74"),
    "viral_hepatitis": ("070", "B16 B17 B18 B19"),
    "alcohol_liver": ("5710 5711 5712 5713", "K70"),
    "diabetes": ("250", "E08 E09 E10 E11 E13"),
    "chronic_kidney": ("585", "N18"),
    "metastatic_cancer": ("196 197 198 199", "C77 C78 C79"),
}
PATTERNS = {str(v): {k: tuple(z[v-9].split()) for k,z in PREFIXES.items()} for v in (9,10)}


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def lines(path, member):
    with ZipFile(path) as z, z.open(member) as binary, gzip.GzipFile(fileobj=binary) as gz:
        with io.TextIOWrapper(gz,encoding="utf-8-sig",newline="") as f:
            yield from csv.reader(f,strict=True)


def source(table,header=None):
    rows = lines(RAW, "mimic-iv-2.2/hosp/"+table+".csv.gz")
    cols = next(rows)
    require(len(cols)==len(set(cols)), "Duplicate source headers")
    if header is not None:
        require(cols==header.split(), "Unexpected diagnoses layout")
    n = 0
    for row in rows:
        n += 1
        require(len(row)==len(cols), "Malformed source table")
        yield row if header else dict(zip(cols,row))
    require(n==EXPECTED[table], "Unexpected v2.2 table size: "+table)


def clean(c):
    return c.strip().replace(".","").upper()


def is_strict(v,c):
    return (v,c) in {("9","1550"), ("10","C220")}


def is_broad(v,c):
    return ((v=="9" and c in {"1550","1552"}) or
            (v=="10" and c.startswith("C22") and c!="C221"))


def diagnoses():
    # A second streaming pass after cohort selection avoids assuming that
    # diagnoses from any hospitalization are contiguous in the source file.
    return source("diagnoses_icd","subject_id hadm_id seq_num icd_code icd_version")


def first_admissions():
    hits = defaultdict(list)
    for s,h,j,c,v in diagnoses():
        c = clean(c)
        if is_broad(v,c):
            hits[s,h].append((not is_strict(v,c),int(j),v,c))
    nstrict = sum(any(not z[0] for z in zz) for zz in hits.values())
    require(nstrict==2671 and len(hits)==2840, "Unexpected qualifying counts")
    titles = {(r["icd_version"],clean(r["icd_code"])):r["long_title"]
              for r in source("d_icd_diagnoses") if is_broad(r["icd_version"],clean(r["icd_code"]))}
    broad,strict = {},{}
    selected = {}
    for r in source("admissions"):
        s,h = r["subject_id"],r["hadm_id"]
        if (s,h) not in hits:
            continue
        non_strict,seq,v,c = min(hits[s,h])
        r.update(has_strict=not non_strict,has_broad=True,icd_code=c,icd_version=v,
                 long_title=titles[v,c],cancer_definition="primary_liver_cancer_broad"
                 if non_strict else "strict_hcc")
        require((s,h) not in selected,"Duplicate admission key")
        selected[s,h] = r
        order = (datetime.fromisoformat(r["admittime"]),int(h),h)
        if s not in broad or order<broad[s]:
            broad[s]=order
        if not non_strict and (s not in strict or order<strict[s]):
            strict[s]=order
    require(set(selected)==set(hits), "Unlinked diagnoses")
    require(len(strict)==997 and len(broad)==1050, "Unexpected patient counts")
    first_s = {(s,i[-1]) for s,i in strict.items()}
    first_b = {(s,i[-1]) for s,i in broad.items()}
    pairs = first_s | first_b
    require(len(pairs)==1078 and len({h for s,h in pairs})==1078,"Unexpected union")
    chosen = {p:selected[p] for p in sorted(pairs,key=lambda p:(
        int(p[0]),selected[p]["admittime"],int(p[1])))}
    for p,r in chosen.items():
        r["strict_hcc"] = p in first_s
        r["primary_liver_cancer"] = p in first_b
    return chosen,{"strict":nstrict,"broad":len(hits)}


def augment(chosen):
    ids = {s for s,h in chosen}
    demos = {p["subject_id"]:p for p in source("patients") if p["subject_id"] in ids}
    require(set(demos)==ids, "Unlinked patient")
    for (s,h),r in chosen.items():
        r.update(demos[s])
        admit = datetime.fromisoformat(r["admittime"])
        r["age"] = int(r["anchor_age"])+admit.year-int(r["anchor_year"])
        r["in_hospital_death"] = int(r["hospital_expire_flag"])
        require(r["in_hospital_death"]==int(bool(r["deathtime"])),"Inpatient death mismatch")
        days = (date.fromisoformat(r["dod"])-admit.date()).days if r["dod"] else None
        for k in (30,90,365):
            r[f"death_{k}d"] = int(days is not None and 0<=days<=k)
        r.update(dict.fromkeys(PREFIXES,False))
    for s,h,j,c,v in diagnoses():
        if (s,h) in chosen:
            c = clean(c)
            for field,starts in PATTERNS[v].items():
                if c.startswith(starts):
                    chosen[s,h][field]=True
    require(all(set(r)==set(FIELDS) for r in chosen.values()), "Unexpected rebuilt columns")
    return list(chosen.values())


def private_csv(path,rows,fields):
    # Only the designated private path receives identifiers or dates.
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with os.fdopen(os.open(tmp,os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600),"wb") as f:
        with gzip.GzipFile(fileobj=f,mode="wb",mtime=0,filename="") as z:
            with io.TextIOWrapper(z,encoding="utf-8",newline="") as out:
                w=csv.DictWriter(out,fieldnames=fields,lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
    os.replace(tmp,path)


def elapsed(t,admit):
    return (t-admit).total_seconds()/3600 if t is not None else None


def timing(r):
    """Preserve exact in-hospital times and bounds on date-only deaths."""
    a=datetime.fromisoformat(r["admittime"])
    b=datetime.fromisoformat(r["dischtime"])
    h=datetime.fromisoformat(r["deathtime"]) if r["deathtime"] else None
    d=datetime.fromisoformat(r["dod"]) if r["dod"] else None
    require(a<=b,"Negative admission duration")
    t=h or d
    entry={k:r[k] for k in ("subject_id","hadm_id","strict_hcc","primary_liver_cancer",
                             "in_hospital_death","death_30d","death_90d","death_365d")}
    entry.update(los_hours=elapsed(b,a),inpatient_death_hours=elapsed(h,a),
                 date_only_death=int(h is None and d is not None),
                 death_hours_lower=elapsed(t,a),
                 death_hours_upper=elapsed(h if h else (d+timedelta(days=1) if d else None),a))
    for hours in (24,48,72):
        lm=a+timedelta(hours=hours)
        if h and h<=lm:
            status="inpatient_death"
        elif b>lm:
            status="inpatient_alive"
        elif not h and d and d+timedelta(days=1)<=lm:
            status="postdischarge_known_death"
        elif not h and d and d<=lm:
            status="postdischarge_ambiguous"
        else:
            status="discharged_alive"
        entry[f"status{hours}"]=status
        entry[f"risk{hours}"]=int(status=="inpatient_alive")
    for label,seconds in (("midnight",0),("noon",43200),("end",86399)):
        if not entry["risk72"]:
            days=None
        elif r["death_90d"]==0:
            days=87.0
        else:
            when=h if h else d+timedelta(seconds=seconds)
            days=min(87.,elapsed(when,a)/24-3)
            require(days>=0,"Negative post-landmark duration")
        entry["restricted_days_"+label]=days
    return entry


def landmark_counts(flags):
    groups={"strict":"strict_hcc","broad":"primary_liver_cancer"}
    stages=("inpatient_death","postdischarge_known_death","postdischarge_ambiguous",
            "discharged_alive","inpatient_alive")
    summaries=[]
    for name,tag in groups.items():
        rows=[f for f in flags if f[tag]]
        for h in (24,48,72):
            counts={k:sum(f[f"status{h}"]==k for f in rows) for k in stages}
            require(len(rows)==sum(counts.values()),"Landmark counts do not sum")
            event=sum(f["death_90d"] for f in rows if f[f"risk{h}"])
            summaries.append(dict(cohort=name,landmark_h=h,admissions=len(rows),
                                  **counts,inpatient_events=event))
        # A patient who left this admission cannot re-enter its risk set.
        previous = {r["hadm_id"] for r in rows}
        for h in (24,48,72):
            active = {f["hadm_id"] for f in rows if f[f"risk{h}"]}
            classified = {f["hadm_id"] for f in rows if f[f"status{h}"]=="inpatient_alive"}
            require(active == classified and active <= previous,"Inconsistent landmark risk sets")
            previous = active
    return summaries


def write_summary(path,rows):
    with path.open("w",encoding="utf-8",newline="") as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def archive_rows(name):
    it=lines(REFERENCE,"data/derived/"+name+".csv.gz")
    headers=next(it)
    return [dict(zip(headers,row,strict=True)) for row in it]


def archive_table(name):
    with ZipFile(REFERENCE) as z,z.open("data/tables/"+name+".csv") as raw:
        with io.TextIOWrapper(raw,encoding="utf-8-sig",newline="") as f:
            return list(csv.DictReader(f,strict=True))


def validate_fields(cohort):
    # No imputation or replacement from the archive. An unmatched key is a failure.
    reports=[]
    for name,fields,rows in (
        ("cohort_hcc_dynamic",FIELDS,cohort),
        ("analytic_hcc_dynamic_features",FEATURE_FIELDS,cohort),
        ("analytic_strict_hcc_dynamic_features",FEATURE_FIELDS,
         [r for r in cohort if r["strict_hcc"]])):
        original=archive_rows(name)
        keys=lambda a:[(r["subject_id"],r["hadm_id"]) for r in a]
        keyset=keys(rows)
        refkeys=keys(original)
        require(len(original)==len(set(refkeys)) and set(keyset)==set(refkeys),
                "Mismatch between reconstructed and reference admissions")
        lookup=dict(zip(refkeys,original))
        reports.append(dict(archive=name,field="row_order",rows=len(rows),
                            disagreements=sum(i!=j for i,j in zip(keyset,refkeys))))
        for f in fields:
            mismatch=sum(str(r[f])!=lookup[p][f] for p,r in zip(keyset,rows))
            reports.append(dict(archive=name,field=f,rows=len(rows),disagreements=mismatch))
    return reports


def validate_times(flags):
    # Archived trajectory labels are used only to compare published, unadjusted
    # contrasts. Recomputing class membership belongs to the trajectory module.
    s={f["hadm_id"]:f for f in flags if f["strict_hcc"]}
    groups=defaultdict(list)
    for r in archive_rows("trajectory_class_assignments_accepted"):
        f=s[r["hadm_id"]]
        require(f["risk72"]==1,"Invalid trajectory risk set")
        groups[r["marker"],r["trajectory_class"]].append(f)
    differences=[]
    for row in archive_table("Table_05_trajectory_rmst90"):
        m=row["marker"]
        ref=groups[m,row["reference_class"]]
        alt=groups[m,row["comparison_class"]]
        require(len(ref)+len(alt)==int(row["n"]) and
                sum(r["death_90d"] for r in ref+alt)==int(row["events"]),
                "Incompatible RMST counts")
        diff=mean(r["restricted_days_midnight"] for r in alt)-mean(
            r["restricted_days_midnight"] for r in ref)
        differences.append(abs(diff-float(row["rmst_difference_days"])))
    require(len(differences)==12 and max(differences)<1e-8,"RMST discrepancy")
    original=next(r for r in archive_table("Table_13_early_death_audit")
                  if r["population"]=="strict_hcc_full")
    early=sum(f["death_hours_lower"] is not None and f["death_hours_lower"]<=24 for f in s.values())
    require(early==int(original["deaths_within_24h"]),"Early-death audit discrepancy")
    return [dict(check="Unadjusted RMST contrasts with archived classes",comparisons=12,
                 max_absolute_error=max(differences)),
            dict(check="Archived 24-hour count using date-only lower bound",comparisons=1,
                 max_absolute_error=abs(early-int(original["deaths_within_24h"])))]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--private-dir",type=Path,default=DEFAULT_OUT)
    parser.add_argument("--summary-dir",type=Path,default=DEFAULT_OUT.parent/"audit"/"cohort")
    parser.add_argument("--no-verify",action="store_true",
                        help="Reconstruct from raw MIMIC-IV without opening the study archive")
    args=parser.parse_args()
    if any(p.resolve().is_relative_to(HERE.parent) for p in (args.private_dir,args.summary_dir)):
        parser.error("Choose protected outputs outside the code tree.")
    require(args.private_dir.resolve()!=args.summary_dir.resolve(),
            "Keep private data separate from aggregate outputs")
    cohort,nqual=first_admissions()
    rows=augment(cohort)
    flags=[timing(r) for r in rows]
    flow=landmark_counts(flags)
    cohort_audit=[]
    for name,tag in (("strict","strict_hcc"),("broad","primary_liver_cancer")):
        subset=[r for r in rows if r[tag]]
        counts={k:sum(r[k] for r in subset) for k in
                ("in_hospital_death","death_30d","death_90d","death_365d",*PREFIXES)}
        cohort_audit.append(dict(definition=name,qualifying_admissions=nqual[name],
                                 index_admissions=len(subset),**counts))
    require([x["death_90d"] for x in cohort_audit]==[238,251],"90-day totals differ")
    private_csv(args.private_dir/"cohort_hcc_dynamic.csv.gz",rows,FIELDS)
    private_csv(args.private_dir/"landmark_flags.csv.gz",flags,list(flags[0]))
    args.summary_dir.mkdir(parents=True,exist_ok=True)
    write_summary(args.summary_dir/"cohort_counts.csv",cohort_audit)
    write_summary(args.summary_dir/"landmark_counts.csv",flow)
    print("Rebuilt 1,078 index admissions in the union of both definitions.")
    if not args.no_verify:
        reports=validate_fields(rows)
        write_summary(args.summary_dir/"field_agreement.csv",reports)
        write_summary(args.summary_dir/"time_agreement.csv",validate_times(flags))
        require(not any(r["disagreements"] for r in reports),"Field comparison failed")
        print("Reference checks passed for all non-laboratory fields and 12 RMST contrasts.")


if __name__=="__main__":
    try:
        main()
    except Exception as exc:
        # Avoid echoing identifiers, patient-level input values or timestamps.
        tb=exc.__traceback__
        while tb.tb_next:
            tb=tb.tb_next
        sys.exit(f"Reconstruction failed ({type(exc).__name__}, line {tb.tb_lineno}).")
