"""Rebuild HCC laboratory tables from MIMIC-IV v2.2, compare with existing study outputs if supplied.
All private files stay under HCC_REBUILD_WORK/lab. No user-level results are printed.
"""
from argparse import ArgumentParser
from collections import defaultdict, Counter
from datetime import datetime as DT
from statistics import mean, median, stdev
from math import log, isfinite, isclose, fsum
import csv, gzip, io, os, sys
from pathlib import Path
from zipfile import ZipFile

from scan_labs import (scan, archived, read_private, index_rows, MARKERS, ITEMS,
                       HERE, PRIVATE, COHORT, ARCHIVE, ValidationError, require)

BASE = ("subject_id hadm_id strict_hcc primary_liver_cancer icd_code icd_version gender age race "
        "admittime dischtime deathtime dod in_hospital_death death_30d death_90d death_365d "
        "cirrhosis viral_hepatitis alcohol_liver diabetes chronic_kidney metastatic_cancer").split()
WIN = ("w0_24","w24_48","w48_72")
LAB = "hcc_core_labs_minus6_to_72h"
WS = "hcc_biomarker_window_summaries"
FEAT = "analytic_hcc_dynamic_features"
STRICT = "analytic_strict_hcc_dynamic_features"
BROAD = "analytic_broad_hcc_dynamic_features"
# Reproduce the archived column order, including late pivot columns.
TAIL = ["albumin_w24_48_median","albumin_w48_72_median","lactate_w48_72_median"]
MEDIANS = [f"{m}_{w}_median" for m in sorted(MARKERS) for w in WIN if f"{m}_{w}_median" not in TAIL]+TAIL
DELTAS = (("24_48", 1,0),("48_72",2,1),("0_72",2,0))
CORE = ["meld_na","bilirubin_total","inr","creatinine","sodium","wbc","platelet"]


def write_to(file,rows):
    require(len(rows)>0,"No observations to write")
    compressed = file.name.endswith(".gz")
    temp = file.with_suffix(file.suffix+".part")
    with (gzip.open if compressed else open)(temp,"wt",encoding="utf-8",newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    temp.replace(file)


def events(cache,cohort):
    by_pair = index_rows(cohort)
    raw=[]; counts=defaultdict(Counter); seen=set()
    for r in read_private(cache):
        p=(r["subject_id"],r["hadm_id"])
        a,b=by_pair[p]
        marker=ITEMS[r["itemid"]]
        c=counts[marker]
        c["linked"]+=1
        if not r["charttime"]:
            c["missing_time"]+=1
            continue
        dt=DT.fromisoformat(r["charttime"])
        hours=(dt-a).total_seconds()/3600
        if not -6<=hours<=72:
            c["out_of_interval"]+=1
            continue
        if not r["valuenum"] or not isfinite(float(r["valuenum"])):
            c["missing_numeric"]+=1
            continue
        v=float(r["valuenum"])
        _,_,low,high=MARKERS[marker]
        if not low<=v<=high:
            c["outside_range"]+=1
            continue
        # Distinct item aliases can encode the same measurement. Keep the first
        # record in source order if admission, marker, time and value agree.
        identity=(p,marker,dt,v)
        if identity in seen:
            c["coincident_duplicate"]+=1
            continue
        seen.add(identity)
        c["retained"]+=1
        c["negative_hours" if hours<0 else "nonnegative_hours"]+=1
        if dt>b:
            c["after_discharge"]+=1
        # Original long tables stored hadm_id as a floating-point integer.
        # Preserve that convention only in the long and window-level exports.
        raw.append(dict(subject_id=p[0],hadm_id=p[1]+".0",itemid=r["itemid"],charttime=r["charttime"],
                        valuenum=v,valueuom=r["valueuom"],biomarker=marker,
                        admittime=a.isoformat(sep=" "),hours_from_admission=hours))
    raw.sort(key=lambda r:(r["hadm_id"],r["biomarker"],r["charttime"]))
    audit = [dict(marker=m,**{k:counts[m][k] for k in
        "linked missing_time out_of_interval missing_numeric outside_range coincident_duplicate retained negative_hours nonnegative_hours after_discharge".split()}) for m in MARKERS]
    return raw,audit


def windows(raw):
    bins=defaultdict(list); groups=defaultdict(list)
    for row in raw:
        t=row["hours_from_admission"]
        if t<0:
            continue
        h=row["hadm_id"]; m=row["biomarker"]
        w=WIN[0 if t<24 else 1 if t<48 else 2]
        val=(t,row["valuenum"])
        bins[h,m,w].append(val)
        groups[h,m].append(val)
    out=[]
    for (h,m,w),rows in sorted(bins.items()):
        hours,v=zip(*rows)
        out.append(dict(hadm_id=h,biomarker=m,window=w,first=v[0],last=v[-1],median=median(v),
                        minimum=min(v),maximum=max(v),n=len(v),first_hour=hours[0],last_hour=hours[-1]))
    return out,groups


def describe(pairs):
    if not pairs:
        return {k:None for k in ("mean","sd","min","max","n","slope","cv")}
    times,values=zip(*pairs)
    mu=mean(values); center=mean(times)
    sd=stdev(values) if len(pairs)>1 else None
    denom=fsum((t-center)**2 for t in times)
    slope=fsum((t-center)*(v-mu) for t,v in pairs)/denom if denom else None
    return dict(mean=mu,sd=sd,min=min(values),max=max(values),n=float(len(pairs)),slope=slope,
                cv=sd/mu if sd is not None and mu else None)


def scores(bili,inr,cr,na):
    if None in (bili,inr,cr,na):
        return None,None
    meld=min(40.0,max(6.0,3.78*log(max(1,bili))+11.2*log(max(1,inr))+9.57*log(min(max(cr,1),4))+6.43))
    gap=137-min(max(na,125),137)
    return meld,min(40.0,max(6.0,meld+1.32*gap-0.033*meld*gap))


def feature_rows(cohort,windows,groups):
    med={}; last={}
    for r in windows:
        k=(r["hadm_id"],r["biomarker"],r["window"])
        med[k]=r["median"];last[k]=r["last"]
    rows=[]; last_scores=[]
    for c in cohort:
        h=c["hadm_id"]+".0"
        r={k:c[k] for k in BASE}
        d={f"{m}_{w}_median":med.get((h,m,w)) for m in MARKERS for w in WIN}
        r.update({col:d[col] for col in MEDIANS})
        for m in MARKERS:
            for label,i,j in DELTAS:
                v,u=med.get((h,m,WIN[i])),med.get((h,m,WIN[j]))
                delta=v-u if v is not None and u is not None else None
                col=f"{m}_delta_{label}"
                r[col]=delta
                r[col+"_pct"]=delta/u*100 if delta is not None and u else None
        summary={m:describe(groups.get((h,m),[])) for m in sorted(MARKERS)}
        for metric in summary["albumin"]:
            for m in sorted(MARKERS):
                r[f"{m}_{metric}_0_72"]=summary[m][metric]
        lr={"subject_id":c["subject_id"],"hadm_id":c["hadm_id"]}
        for w in WIN:
            for values,dest in ((med,r),(last,lr)):
                dest["meld_"+w],dest["meld_na_"+w]=scores(*(values.get((h,m,w)) for m in CORE[1:5]))
        for m in ("meld","meld_na"):
            a,b=r[m+"_w0_24"],r[m+"_w48_72"]
            r[m+"_delta_0_72"]=b-a if None not in (a,b) else None
        rows.append(r);last_scores.append(lr)
    return rows,last_scores


def truth(x):
    return str(x).strip().lower() in {"true","1","1.0"}


def survival(r,h):
    adm=DT.fromisoformat(r["admittime"])
    still_here=(DT.fromisoformat(r["dischtime"])-adm).total_seconds()>3600*h
    alive=not r["deathtime"] or (DT.fromisoformat(r["deathtime"])-adm).total_seconds()>3600*h
    return still_here and alive


def landmark_rows(data):
    result=[]
    for r in data:
        for i,w in enumerate(WIN):
            h=24*(i+1)
            rec=dict(subject_id=r["subject_id"],hadm_id=r["hadm_id"],
                     strict_hcc=r["strict_hcc"],primary_liver_cancer=r["primary_liver_cancer"],
                     landmark_h=h,inpatient_alive=int(survival(r,h)),death_90d=r["death_90d"])
            for m in ("meld_na","wbc"):
                def get(k):
                    return r[f"{m}_{WIN[k]}"+("_median" if m=="wbc" else "")] if k>=0 else None
                now,prev=get(i),get(i-1)
                rec["current_"+m]=now
                rec["previous_"+m]=prev
                rec["delta_"+m]=now-prev if None not in (now,prev) else None
            rec["common_complete"]=int(rec["inpatient_alive"] and
                all(rec[t+"_"+m] is not None for t in (["current","previous"] if i else ["current"])
                    for m in ("meld_na","wbc")))
            if i==2:
                for m in CORE:
                    rec["eligible_"+m]=int(rec["inpatient_alive"] and
                        sum(r[f"{m}_{k}"+("" if m=="meld_na" else "_median")] is not None for k in WIN)>=2)
            else:
                for m in CORE:rec["eligible_"+m]=None
            result.append(rec)
    return result


def texttable(name):
    with ZipFile(ARCHIVE) as z:
        data=z.read("data/tables/"+name+".csv").decode("utf-8-sig").replace("\r","")
    return list(csv.DictReader(io.StringIO(data,newline="")))


def compare(name,rebuilt,source):
    require(len(rebuilt)==len(source) and list(rebuilt[0])==list(source[0]),
            "Row count or column order differs: "+name)
    fields=[]
    text=set(BASE)|{"itemid","charttime","valueuom","biomarker","window","analysis_group","feature",
                    "label","fluid","category"}
    for k in source[0]:
        na_diff=0; mismatch=0; maxdiff=0.0; missing=0; exact=0
        for r,a in zip(rebuilt,source):
            x,y=r[k],a[k]
            x="" if x is None else str(x)
            y="" if y is None else str(y)
            exact+=int(x==y)
            missing+=int(not x)
            if not x or not y:
                na_diff+=int(x!=y)
            elif k in text:
                mismatch+=int(x!=y)
            else:
                delta=abs(float(x)-float(y))
                maxdiff=max(maxdiff,delta)
                mismatch+=int(not isfinite(delta) or delta>1e-8)
        fields.append(dict(table=name,field=k,comparison="exact string" if k in text else "absolute tolerance 1e-8",
                           rows=len(source),missing=missing,blank_disagreements=na_diff,
                           observed_disagreements=mismatch,exact_strings=exact,
                           max_absolute_error="" if k in text else f"{maxdiff:.10g}"))
    return fields


def coverage(ev,data):
    manifest=[]; qc=[]; completeness=[]
    for pop in ["strict_hcc","primary_liver_cancer"]:
        subset=[r for r in data if truth(r[pop])]
        keys={r["hadm_id"]+".0" for r in subset}
        for marker in sorted(MARKERS):
            counts=Counter(r["hadm_id"] for r in ev if r["biomarker"]==marker and r["hadm_id"] in keys)
            manifest.append(dict(analysis_group=pop,biomarker=marker,cohort_n=len(subset),
                death_90d_events=sum(int(r["death_90d"]) for r in subset),patients_with_measurement=len(counts),
                measurements=sum(counts.values()),median_measurements_per_measured_patient=float(median(counts.values()))))
        for col in list(MEDIANS)+[k for k in data[0] if k.startswith("meld_")]:
            ok=[r for r in subset if r[col] is not None]
            completeness.append(dict(analysis_group=pop,feature=col,cohort_n=len(subset),
                observed_n=len(ok),observed_pct=100*len(ok)/len(subset),
                death_90d_events_observed=sum(int(r["death_90d"]) for r in ok)))
    return manifest,completeness


def confirm_members(data,lm):
    active={r["hadm_id"]:r for r in lm if r["landmark_h"]==72}
    def subset(field):
        return {r["hadm_id"] for r in data if truth(r[field])}
    sets={"strict_median":subset("strict_hcc"),"broad_median":subset("primary_liver_cancer"),
          "strict_last":subset("strict_hcc"),
          "icd10_c220_median":{r["hadm_id"] for r in data if truth(r["strict_hcc"]) and
                              r["icd_version"]=="10" and r["icd_code"].replace(".","")=="C220"}}
    ref=defaultdict(set)
    for name in ["trajectory_class_assignments_accepted","trajectory_sensitivity_assignments"]:
        rows=archived(name)
        for r in rows:
            ref[r.get("scenario","strict_median"),r["marker"]].add(str(int(float(r["hadm_id"]))))
    result=[]
    for scenario,keys in sets.items():
        for m in (CORE if scenario=="strict_median" else CORE[1:]):
            x={k for k in keys if active[k]["eligible_"+m]}
            y=ref[scenario,m]
            result.append(dict(scenario=scenario,marker=m,rebuilt=len(x),archived=len(y),
                         mismatched_admissions=len(x^y)))
    require(len(result)==25,"Expected 25 trajectory sample comparisons")
    return result


def landmark_checks(lm):
    rows=[]
    for field in ("strict_hcc","primary_liver_cancer"):
        for h in (24,48,72):
            eligible=[r for r in lm if truth(r[field]) and r["landmark_h"]==h and r["inpatient_alive"]]
            complete=[r for r in eligible if r["common_complete"]]
            rows.append(dict(cohort=field,landmark_h=h,inpatient_n=len(eligible),complete_n=len(complete),
                            deaths=sum(int(r["death_90d"]) for r in complete)))
            require(0 < rows[-1]["deaths"] < len(complete) <= len(eligible),
                    "Invalid complete-case event count")
            require(len({r["hadm_id"] for r in eligible})==len(eligible),
                    "Duplicate admissions at a landmark")
    return rows


def run():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--archived-keys",action="store_true",help="Use archived admissions instead of a rebuilt cohort")
    ap.add_argument("--refresh",action="store_true",help="Ignore a prior matching laboratory cache")
    ap.add_argument("--source-only",action="store_true",help="Skip all archived study comparisons")
    args=ap.parse_args()
    require(not(args.archived_keys and args.source_only),"Select only one source mode")
    cohort=archived("cohort_hcc_dynamic") if args.archived_keys else read_private(COHORT)
    cache=scan(cohort,refresh=args.refresh)
    ev,audit=events(cache,cohort)
    ws,groups=windows(ev)
    rows,lr=feature_rows(cohort,ws,groups)
    strict=[r for r in rows if truth(r["strict_hcc"])]
    broad=[r for r in rows if truth(r["primary_liver_cancer"])]
    require(len(rows)==1078 and len(strict)==997 and len(broad)==1050,"Unexpected population sizes")
    lm=landmark_rows(rows)
    lm_summary=landmark_checks(lm)
    index={r["hadm_id"]+".0":r for r in rows}
    bad=[r for r in ev if r["charttime"]>index[r["hadm_id"]]["dischtime"]]
    after=sum(survival(index[r["hadm_id"]],h) and r["hours_from_admission"]<=h for h in (24,48,72) for r in bad)
    require(after==0,"Postdischarge event reached an eligible landmark")
    from scan_labs import check_dict
    items=[{**{k:r[k] for k in ("itemid","label","fluid","category")},"biomarker":ITEMS[r["itemid"]]}
           for r in sorted(check_dict(),key=lambda x:int(x["itemid"]))]
    manifest,completeness=coverage(ev,rows)
    ranges=[dict(biomarker=m,range_low=spec[2],range_high=spec[3],
                 raw_measurements=c["retained"]+c["outside_range"],excluded_measurements=c["outside_range"],
                 excluded_pct=100*c["outside_range"]/(c["retained"]+c["outside_range"]))
            for (m,spec),c in zip(MARKERS.items(),audit)]
    datasets={LAB:ev,WS:ws,FEAT:rows,STRICT:strict,BROAD:broad,
              "last_meld_scores":lr,"landmark_features":lm}
    summaries={"Table_01_longitudinal_itemids":items,
               "Table_01_longitudinal_extraction_manifest":manifest,
               "Table_02_dynamic_feature_completeness":completeness,
               "Table_02_biomarker_range_qc":ranges}
    HERE.mkdir(exist_ok=True,parents=True)
    if not args.source_only:
        checks=[]
        for name in (LAB,WS,FEAT,STRICT):
            checks+=compare(name,datasets[name],archived(name))
        for name,table in summaries.items():
            checks+=compare(name,table,texttable(name))
        members=confirm_members(rows,lm)
        overview=[]
        for name in dict.fromkeys(r["table"] for r in checks):
            f=[r for r in checks if r["table"]==name]
            overview.append(dict(table=name,n_rows=f[0]["rows"],n_columns=len(f),cells=len(f)*f[0]["rows"],
               blank_disagreements=sum(r["blank_disagreements"] for r in f),
               observed_disagreements=sum(r["observed_disagreements"] for r in f),
               largest_numeric_error=max(float(r["max_absolute_error"] or 0) for r in f)))
        write_to(HERE/"field_verification.csv",checks)
        write_to(HERE/"table_verification.csv",overview)
        write_to(HERE/"trajectory_membership.csv",members)
        require(all(r["observed_disagreements"]+r["blank_disagreements"]==0 for r in checks),"Table verification failed")
        require(all(r["mismatched_admissions"]==0 for r in members),"Trajectory membership mismatch")
        print("All field checks and all 25 trajectory sample comparisons passed.")
    for name,table in datasets.items():
        write_to(PRIVATE/(name+".csv.gz"),table)
    for name,table in summaries.items():
        write_to(HERE/(name+".csv"),table)
    write_to(HERE/"laboratory_filter_counts.csv",audit)
    write_to(HERE/"landmark_counts.csv",lm_summary)
    print("Patient-level files stay in the private lab directory.")
    print("Source rows 118171367, retained events",len(ev),"observed windows",len(ws),
          "union admissions",len(rows),"strict",len(strict),"broad",len(broad))


if __name__=="__main__":
    try:
        run()
    except ValidationError as exc:
        sys.exit(str(exc))
    except Exception as exc:
        sys.exit("Laboratory rebuild stopped: "+type(exc).__name__+". No sensitive rows printed.")

