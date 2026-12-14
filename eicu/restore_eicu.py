"""Local-only eICU-CRD adapter for the HCC feasibility study. Python 3.10+.

Use --raw PATH --verify to compare a licensed, complete eICU v2.0 release
with the study archive. --prefiltered PATH --verify checks a subset only. --archive-check cannot test upstream completeness.
--raw PATH --demo checks the demo format only. --test uses artificial data.
"""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
import io
import math
import os
from pathlib import Path
import re
import statistics
import sys
from zipfile import ZipFile

BASE = Path(os.environ["HCC_REBUILD_WORK"])/"eicu_v2" if os.getenv("HCC_REBUILD_WORK") else None
ARCH = Path(os.environ["HCC_ZIP"]) if os.getenv("HCC_ZIP") else None
U = "patientunitstayid"
H = "patienthealthsystemstayid"
P = "uniquepid"
WINDOWS = ("w0_24","w24_48","w48_72")
MARKERS = {"total bilirubin":"bilirubin_total","pt - inr":"inr","creatinine":"creatinine",
           "sodium":"sodium","wbc x 1000":"wbc","platelets x 1000":"platelet",
           "lactate":"lactate","albumin":"albumin"}
PAT = (U+" "+H+" gender age ethnicity hospitalid wardid apacheadmissiondx admissionheight "
       "hospitaladmittime24 hospitaladmitoffset hospitaladmitsource hospitaldischargeyear "
       "hospitaldischargetime24 hospitaldischargeoffset hospitaldischargelocation "
       "hospitaldischargestatus unittype unitadmittime24 unitadmitsource unitvisitnumber unitstaytype "
       "admissionweight dischargeweight unitdischargetime24 unitdischargeoffset "
       "unitdischargelocation unitdischargestatus uniquepid").split()
DIAG = [U,"diagnosisstring","icd9code","diagnosispriority"]
LAB = [U,"labresultoffset","labname","labresult"]
DCOLS = DIAG+["strict_hcc"]
PCOLS = PAT+["unitvisitnumber_num","age_num","hospital_mortality"]
LCOLS = LAB+["labname_lower","biomarker","hours_from_icu_admission"]
WCOLS = [U,"biomarker","window","first","last","median","min","max","count"]
NAMES = {"diagnosis":"Table_10_eicu_strict_hcc_diagnoses","patient":"eicu_strict_hcc_cohort",
         "lab":"eicu_hcc_core_labs_0_72h","window":"eicu_hcc_window_summaries",
         "cohort_audit":"Table_10_eicu_cohort_audit","coverage":"Table_10_eicu_longitudinal_repeat_coverage",
         "landmarks":"Table_10_eicu_landmark_feasibility"}
TEXT = set(DIAG+[H,P,"strict_hcc","biomarker","window","labname","labname_lower","criterion","marker_set",
                 "gender","ethnicity","hospitalid","wardid","apacheadmissiondx","hospitaladmittime24",
                 "hospitaladmitsource","hospitaldischargetime24","hospitaldischargelocation","hospitaldischargestatus",
                 "unittype","unitadmittime24","unitadmitsource","unitstaytype","unitdischargetime24",
                 "unitdischargelocation","unitdischargestatus"])
TOL=1e-8
RAW_REQUIRED = {"patient":PAT, "diagnosis":DIAG+["diagnosisid","activeupondischarge","diagnosisoffset"],
                "lab":LAB+["labid","labtypeid","labresulttext","labmeasurenamesystem","labmeasurenameinterface","labresultrevisedoffset"]}
FULL_SIZES = {"patient":200859,"diagnosis":2710672,"lab":39132531}
DEMO_SIZES = {"patient":2520,"diagnosis":24978,"lab":434660}
# Exact labels are required. Distinct aliases or extra lab names are not silently substituted.
csv.field_size_limit(16*1024*1024)


class AuditError(Exception):
    pass


def check(ok, reason):
    if not ok:
        raise AuditError(reason)


def num(v):
    try:
        x=float(v)
    except (ValueError,TypeError):
        return None
    return x if math.isfinite(x) else None


def text(v):
    return "" if v is None else str(v)


def source_table(src, table, stack, archived):
    if archived:
        name=NAMES[table]
        member="data/tables/"+name+".csv" if name.startswith("Table_") else "data/derived/"+name+".csv.gz"
        z=stack.enter_context(ZipFile(src))
        check(z.namelist().count(member)==1,"Missing or duplicated study member "+table)
        raw=stack.enter_context(z.open(member))
        compressed=member.endswith(".gz")
    else:
        matches={table+".csv",table+".csv.gz"}
        if src.is_dir():
            paths=[p for p in src.rglob("*") if p.is_file() and p.name.lower() in matches and "__MACOSX" not in p.parts]
            check(len(paths)==1,"Expected one raw CSV for "+table)
            raw=stack.enter_context(paths[0].open("rb"))
            compressed=paths[0].name.lower().endswith(".gz")
        else:
            z=stack.enter_context(ZipFile(src))
            paths=[s for s in z.namelist() if Path(s).name.lower() in matches and "__MACOSX" not in Path(s).parts]
            check(len(paths)==1,"Expected one raw ZIP member for "+table)
            raw=stack.enter_context(z.open(paths[0]))
            compressed=paths[0].lower().endswith(".gz")
    if compressed:
        raw=stack.enter_context(gzip.GzipFile(fileobj=raw))
    return stack.enter_context(io.TextIOWrapper(raw,encoding="utf-8-sig",newline=""))


def rows(src,table,audit,archived=False,keep=None):
    # Read logical records, including quoted fields with embedded newlines.
    # Select only target units before allocating a dict for the large lab table.
    with ExitStack() as stack:
        reader=csv.reader(source_table(src,table,stack,archived),strict=True)
        header=[s.strip().lower() for s in next(reader,[])]
        check(header and len(header)==len(set(header)) and "" not in header, "Malformed header in "+table)
        if not archived:
            check(set(RAW_REQUIRED[table])<=set(header),"Missing required columns in "+table)
        idx=header.index(U) if keep is not None else None
        n=0
        for record in reader:
            if not record:
                continue
            n+=1
            if len(record)!=len(header):
                raise AuditError("Ragged CSV record in "+table)
            if keep is not None and record[idx] not in keep:
                continue
            yield dict(zip(header,record))
        check(n>0,"Empty source "+table)
        audit.append(dict(source="archived" if archived else "raw",table=table,
                          records=n,columns=len(header)))


def save(path, rows_to_write, fields=None):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix(path.suffix+".tmp")
    fields=fields or list(rows_to_write[0])
    opener=gzip.open if path.name.endswith(".gz") else open
    with opener(temp,"wt",encoding="utf8",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=fields)
        wr.writeheader()
        wr.writerows(rows_to_write)
    temp.replace(path)


def is_hcc(codes):
    # Exact ICD tokens only. No free-text fuzzy matching.
    return any(t.replace(".","") in {"1550","C220"}
               for t in re.split(r"[,;\s|]+",codes.strip().upper()))


def dx_extract(source):
    rows_out=[]
    for d in source:
        if not is_hcc(d["icd9code"]):
            continue
        check(d[U].isdigit(),"Diagnosis unit ID missing")
        # Keep duplicate diagnosis entries because the archived projection omits
        # diagnosisid, diagnosisoffset and other fields distinguishing source entries.
        rows_out.append({**{k:d[k] for k in DIAG},"strict_hcc":"True"})
    return sorted(rows_out,key=lambda r:int(r[U]))


def patient_extract(source,dx,archive_mode):
    codes={d[U] for d in dx}
    found=set()
    candidates=defaultdict(list)
    for p in source:
        if p[U] not in codes:
            continue
        check(p[U] not in found and p[H].isdigit() and p[P].strip(),"Duplicate ICU stay or missing admission/person")
        found.add(p[U])
        visit=num(p["unitvisitnumber"])
        # Honor the original archived indicator only for comparison.
        # All outcome summaries below keep unknown discharge status distinct.
        r={k:p[k] for k in PAT}
        r.update(unitvisitnumber_num=visit,age_num=num(p["age"]),
                 hospital_mortality=int(p["hospitaldischargestatus"].strip().lower()=="expired"))
        rank=(visit if visit is not None else math.inf,int(p[U]))
        candidates[p[H]].append((rank,r))
    check(archive_mode or found==codes,"Incomplete link from diagnosis ICUs to raw patients")
    out=[]
    ties=0
    for h,g in sorted(candidates.items(),key=lambda kv:int(kv[0])):
        check(len({r[P] for rank,r in g})==1,"Conflicting patient identifiers within hospital stay")
        g.sort(key=lambda item:item[0])
        ties+=int(len(g)>1 and g[0][0][0]==g[1][0][0])
        out.append(g[0][1])
    metrics=dict(diagnosis_records=len(dx),distinct_qualifying_icu_stays=len(codes),
        available_qualifying_patient_rows=len(found),missing_qualifying_patient_rows=len(codes-found),
        hospital_stays=len(out),patients=len({r[P] for r in out}),
        repeated_icu_admissions_within_same_stay="" if archive_mode else len(found)-len(out),
        lowest_visit_ties="" if archive_mode else ties)
    return out,metrics


def labs_extract(source,patients):
    keep={r[U] for r in patients}
    out=[]
    seen=set()
    audit=Counter()
    for r in source:
        if r[U] not in keep:
            continue
        audit["rows_with_selected_icu"]+=1
        lab=r["labname"].strip().lower()
        if lab not in MARKERS:
            audit["non_target_lab"]+=1
            continue
        t=num(r["labresultoffset"])
        v=num(r["labresult"])
        if t is None:
            audit["missing_time"]+=1
            continue
        if not 0<=t<=4320:
            audit["outside_0_4320"]+=1
            continue
        if v is None:
            audit["missing_or_nonnumeric"]+=1
            continue
        signature=(r[U],t,lab,v)
        if signature in seen:
            audit["same_measurement"]+=1
            continue
        seen.add(signature)
        out.append({U:r[U],"labresultoffset":t,"labname":r["labname"],"labresult":v,
                    "labname_lower":lab,"biomarker":MARKERS[lab],"hours_from_icu_admission":t/60})
    # Preserve source order within unit. This reproduces the historical first/last convention.
    out.sort(key=lambda r:int(r[U]))
    audit["retained_rows"]=len(out)
    audit["retained_units"]=len({r[U] for r in out})
    audit["timestamp_ties"]=len(out)-len({(r[U],r["biomarker"],r["labresultoffset"]) for r in out})
    return out, {k:audit[k] for k in ("rows_with_selected_icu non_target_lab missing_time outside_0_4320 "
        "missing_or_nonnumeric same_measurement retained_rows retained_units timestamp_ties").split()}


def windows(labs,chronological=False):
    groups=defaultdict(list)
    for r in labs:
        t=r["labresultoffset"]
        w=WINDOWS[int(t>=1440)+int(t>=2880)]
        groups[r[U],r["biomarker"],w].append((t,r["labresult"]))
    out=[]
    for (u,m,w),pairs in sorted(groups.items(),key=lambda q:(int(q[0][0]),q[0][1],q[0][2])):
        if chronological:
            pairs=sorted(pairs,key=lambda p:p[0])
        v=[x for _,x in pairs]
        out.append({U:u,"biomarker":m,"window":w,"first":v[0],"last":v[-1],
                    "median":statistics.median(v),"min":min(v),"max":max(v),"count":len(v)})
    return out


def known(p):
    return p["hospitaldischargestatus"].strip().lower() in {"alive","expired"}


def deceased(p):
    return p["hospitaldischargestatus"].strip().lower()=="expired"


def at_risk(p,h):
    t=num(p["unitdischargeoffset"])
    return t is not None and t>h*60


def clinical_tables(patients,labs,ws):
    cases={r[U]:r for r in patients}
    cohort=[dict(hospital_stays=len(patients),unique_patients=len({r[P] for r in patients}),
             icu_units_after_hospital_stay_deduplication=len(cases),hospital_deaths=sum(map(deceased,patients)))]
    records=Counter((r[U],r["biomarker"]) for r in labs)
    nwindows=Counter((r[U],r["biomarker"]) for r in ws)
    presence=defaultdict(set)
    for r in ws:
        presence[r[U],r["window"]].add(r["biomarker"])
    coverage=[]
    for m in MARKERS.values():
        for label,counts,cutoff in (("at_least_1",records,1),("at_least_2",records,2),
                                    ("at_least_3",records,3),("two_plus_windows",nwindows,2),
                                    ("all_three_windows",nwindows,3)):
            group=[r for r in patients if counts[r[U],m]>=cutoff]
            coverage.append(dict(biomarker=m,criterion=label,cohort_n=len(cases),eligible_n=len(group),
                           eligible_pct=100*len(group)/len(cases) if cases else None,
                           hospital_deaths=sum(map(deceased,group))))
    components={"bilirubin_total","inr","creatinine","sodium"}
    landmarks=[]
    feasible=[]
    people=defaultdict(list)
    for r in patients:
        people[r[P]].append(r)
    for i,h in enumerate((24,48,72)):
        risk=[r for r in patients if at_risk(r,h)]
        for label,required in (("meld_components",components),("meld_na_wbc",components|{"wbc"})):
            ok=[r for r in risk if required<=presence[r[U],WINDOWS[i]]]
            landmarks.append(dict(landmark_h=h,marker_set=label,at_risk_in_icu_n=len(risk),
                at_risk_hospital_deaths=sum(map(deceased,risk)),complete_n=len(ok),
                complete_pct=100*len(ok)/len(risk) if risk else None,hospital_deaths_complete=sum(map(deceased,ok))))
        for history in ([False] if i==0 else [False,True]):
            eligible=[r for r in risk if all(components|{"wbc"}<=presence[r[U],WINDOWS[j]]
                        for j in ([i-1,i] if history else [i]))]
            ids={r[U] for r in eligible}
            limits=[(all(r[U] in ids for r in g),any(r[U] in ids for r in g)) for g in people.values()]
            feasible.append(dict(hour=h,model="history" if history else "current",stays=len(eligible),
                people=len({r[P] for r in eligible}),observed_deaths=sum(map(deceased,eligible)),
                unknown_status=sum(not known(r) for r in eligible),known_status_n=sum(map(known,eligible)),
                one_stay_per_person_min=sum(i[0] for i in limits),one_stay_per_person_max=sum(i[1] for i in limits)))
    return {"cohort_audit":cohort,"coverage":coverage,"landmarks":landmarks},feasible


def labels(t):
    return {"diagnosis":DCOLS,"patient":PCOLS,"lab":LCOLS,"window":WCOLS}.get(t)


def align_key(table,r):
    # Preserve person-ID leading zeros. No patient identifier is used as a time surrogate.
    if table=="diagnosis":
        return (r[U],r["icd9code"],r["diagnosisstring"],r["diagnosispriority"])
    if table=="patient":
        return (r[U],)
    if table=="lab":
        return (r[U],r["labname"].strip().lower(),num(r["labresultoffset"]),num(r["labresult"]))
    if table=="window":
        return (r[U],r["biomarker"],r["window"])
    if table=="landmarks":
        return (num(r["landmark_h"]),r["marker_set"])
    if table=="coverage":
        return (r["biomarker"],r["criterion"])
    return ("all",)


def discrepancies(table,actual,ref,level):
    # Compare as keyed multisets to retain repeated diagnosis rows. The field-level
    # comparison is restricted to matched rows; unmatched multiplicities fail separately.
    names=list(ref[0])
    cols=labels(table) or names
    check(set(cols)==set(names) and all(set(row)==set(cols) for row in actual),"Unexpected field set in "+table)
    left=defaultdict(list);right=defaultdict(list)
    for row in actual:left[align_key(table,row)].append(row)
    for row in ref:right[align_key(table,row)].append(row)
    extra=sum(max(0,len(group)-len(right.get(k,[]))) for k,group in left.items())
    missing=sum(max(0,len(group)-len(left.get(k,[]))) for k,group in right.items())
    pairs=[(a,b) for k in left.keys()&right.keys() for a,b in zip(left[k],right[k])]
    field_rows=[]
    for field in cols:
        blank1=sum(text(r[field])=="" for r in actual);blank2=sum(text(r[field])=="" for r in ref)
        text_diff=missing_diff=numeric_diff=0
        err=0.0
        for a,b in pairs:
            x,y=text(a[field]),text(b[field])
            if (not x) or (not y):
                missing_diff+=int(x!=y)
            elif field in TEXT:
                text_diff+=int(x!=y)
            else:
                i,j=num(x),num(y)
                if i is None or j is None:
                    text_diff+=int(x!=y)
                else:
                    e=abs(i-j)
                    err=max(e,err)
                    numeric_diff+=int(e>TOL)
        field_rows.append(dict(table=table,scope=level,field=field,
            compare_as="exact text" if field in TEXT else "numeric with absolute tolerance",
            tolerance="" if field in TEXT else TOL,matched_rows=len(pairs),
            missing_actual=blank1,missing_reference=blank2,missingness_errors=missing_diff,
            string_errors=text_diff,numeric_errors=numeric_diff,max_abs_error="" if field in TEXT else err))
    diffs=sum(x["missingness_errors"]+x["string_errors"]+x["numeric_errors"] for x in field_rows)
    return dict(table=table,scope=level,actual_rows=len(actual),archived_rows=len(ref),fields=len(cols),
            unmatched_extra=extra,unmatched_missing=missing,compared_cells=len(pairs)*len(cols),
            cell_errors=diffs,row_key_order_differences=sum(align_key(table,a)!=align_key(table,b)
                for a,b in zip(actual,ref))+abs(len(actual)-len(ref)),
            passes_keyed_comparison=int(extra+missing+diffs==0)),field_rows


def timing_audit(cases,labs,ws,ordered,fe):
    index={r[U]:r for r in cases}
    n_icu=n_hosp=0
    restricted=[]
    for r in labs:
        t=r["labresultoffset"]
        u=index[r[U]]
        icu=num(u["unitdischargeoffset"])
        hosp=num(u["hospitaldischargeoffset"])
        n_icu+=int(icu is not None and t>icu)
        n_hosp+=int(hosp is not None and t>hosp)
        if icu is not None and t<=icu and hosp is not None and t<=hosp:
            restricted.append(r)
    restricted_ws=windows(restricted)
    _,restricted_fe=clinical_tables(cases,restricted,restricted_ws)
    ordered_index={align_key("window",r):r for r in ordered}
    unchanged=Counter()
    for r in ws:
        s=ordered_index[align_key("window",r)]
        for field in ("first","last","median","min","max","count"):
            unchanged[field]+=int(abs(s[field]-r[field])>TOL)
    sequences=defaultdict(list)
    for r in labs:
        t=r["labresultoffset"]
        sequences[r[U],r["biomarker"],int(t>=1440)+int(t>=2880)].append(t)
    timed=dict(labs=len(labs),after_icu_discharge=n_icu,after_hospital_discharge=n_hosp,
               within_both=len(restricted),source_windows=len(ws),within_both_windows=len(restricted_ws),
               out_of_time_order_windows=sum(x!=sorted(x) for x in sequences.values()),
               tied_time_windows=sum(len(set(x))!=len(x) for x in sequences.values()),
               **{field+"_changed_by_time_sort":unchanged[field] for field in ("first","last","median","min","max","count")},
               changed_landmark_feasibility_summaries=sum(a!=b for a,b in zip(fe,restricted_fe)))
    def eligible(window_data):
        avail=defaultdict(set)
        result={}
        for q in window_data:
            avail[q[U],q["window"]].add(q["biomarker"])
        for p in cases:
            for i,h in enumerate((24,48,72)):
                if not at_risk(p,h):continue
                for w in ({0:[0],1:[0,1],2:[1,2]})[i]:
                    k=p[U],i,WINDOWS[w]
                    result[k]=avail[p[U],WINDOWS[w]]
        return result
    a,b=eligible(ws),eligible(restricted_ws)
    timed["changed_available_marker_sets_in_required_windows"]=sum(a[k]!=b[k] for k in a)
    return timed


def repeat_summary(cases):
    groups=defaultdict(list)
    for p in cases:groups[p[P]].append(p)
    repeated=[g for g in groups.values() if len(g)>1]
    bylength=Counter(map(len,groups.values()))
    return dict(stays=len(cases),unique_people=len(groups),one_stay=bylength[1],two_stays=bylength[2],
        three_stays=bylength[3],more_than_three=sum(len(g)>3 for g in repeated),
        repeated_people=len(repeated),same_year_repeats=sum(len({x["hospitaldischargeyear"] for x in g})==1 for g in repeated),
        one_per_person_choices=math.prod(map(len,groups.values())) if groups else 0,
        observed_deaths=sum(map(deceased,cases)),unknown_outcome=sum(not known(r) for r in cases),
        observed_outcomes=sum(map(known,cases)))




SUBSET_FIELDS = ("patient_rows diagnosis_rows lab_rows strict_diagnoses strict_units matched_patients matched_labs").split()


def declared_counts(source):
    # These are supplied assertions, never proof of origin.
    with ExitStack() as stack:
        r=csv.DictReader(source_table(source,"source_counts",stack,False),strict=True)
        check(r.fieldnames is not None and sorted(r.fieldnames)==sorted(SUBSET_FIELDS),
              "Expected seven source_counts fields")
        counts=next(r,None)
        check(counts is not None and next(r,None) is None and None not in counts and
              all(text(counts[k]).isdigit() for k in SUBSET_FIELDS),"Expected one row of aggregate counts")
    return {k:int(counts[k]) for k in SUBSET_FIELDS}


def restricted_extract(source,audit,dest):
    claimed=declared_counts(source)
    diagnosis=list(rows(source,"diagnosis",audit))
    dx=dx_extract(diagnosis)
    allowed={r[U] for r in dx}
    patients=list(rows(source,"patient",audit))
    # Repeated rows in the projected diagnosis table are valid; repeated raw IDs are not.
    def primary_keys(data,key):
        ids={r[key] for r in data}
        return "" not in ids and len(ids)==len(data)
    check(primary_keys(diagnosis,"diagnosisid") and primary_keys(patients,U),
          "Missing or duplicated source row key in the prefiltered delivery")
    check({p[U] for p in patients}==allowed and len(dx)==len(diagnosis),
          "Prefiltered diagnosis or patient selection inconsistent")
    cases,unit_counts=patient_extract(patients,dx,False)
    seen_labs=set()
    def checked_labs():
        for r in rows(source,"lab",audit):
            check(r[U] in allowed and r["labid"] and r["labid"] not in seen_labs,
                  "Out-of-scope or duplicate laboratory key in prefiltered delivery")
            seen_labs.add(r["labid"])
            yield r
    labs,lab_counts=labs_extract(checked_labs(),cases)
    observations={t+"_rows":n for t,n in FULL_SIZES.items()}
    observations.update(strict_diagnoses=len(dx),strict_units=len(allowed),
                        matched_patients=len(patients),matched_labs=len(seen_labs))
    counts=[dict(metric=k,asserted=claimed[k],expected=observations[k],
                 comparison="published full row count only" if k.endswith("_rows") else "local extract count",
                 agrees=int(observations[k]==claimed[k])) for k in SUBSET_FIELDS]
    save(dest/"prefiltered_counts.csv",counts)
    check(all(r["agrees"] for r in counts),"Reported source counts disagree with reference or local files")
    check(0<len(allowed)==len(patients)<=len(dx) and
          unit_counts["available_qualifying_patient_rows"]==len(allowed),
          "Inconsistent qualifying unit linkage")
    for entry in audit:
        if entry["source"]=="raw":
            entry["source"]="prefiltered"
            entry["expected_rows"]=claimed[{"diagnosis":"strict_diagnoses",
                "patient":"matched_patients","lab":"matched_labs"}[entry["table"]]]
    return dx,cases,unit_counts,labs,lab_counts


def read_archive(archive,audit):
    check(archive is not None and archive.is_file(),"Specify a trusted study archive using HCC_ZIP")
    refs={k:list(rows(archive,k,audit,True)) for k in NAMES}
    cases=refs["patient"]
    units={r[U] for r in cases}
    check(len(units)==len(cases)==len({r[H] for r in cases}) and
          units<={d[U] for d in refs["diagnosis"]} and
          all(r[U] in units for r in refs["lab"]+refs["window"]),
          "Inconsistent archived stay linkage")
    check(len(refs["cohort_audit"])==1 and
          sum(num(w["count"]) or 0 for w in refs["window"])==len(refs["lab"]),
          "Inconsistent archived summary dimensions")
    return refs


def run(dest,source=None,verify=False,demo=False,archive=ARCH,fixture=False,prefiltered=False):
    in_archive=source is None
    check(not (demo and (in_archive or verify)),"Demo must be separate from verification")
    audit=[];refs={}
    if in_archive:
        refs=read_archive(archive,audit)
    if prefiltered:
        check(not in_archive and verify and not demo,"--prefiltered requires --verify and a separate input")
        dx,cases,unit_counts,labs,lab_counts=restricted_extract(source,audit,dest)
    else:
        src=refs["diagnosis"] if in_archive else rows(source,"diagnosis",audit)
        dx=dx_extract(src)
        patients=refs["patient"] if in_archive else rows(source,"patient",audit)
        cases,unit_counts=patient_extract(patients,dx,in_archive)
        keep={r[U] for r in cases}
        observations=refs["lab"] if in_archive else rows(source,"lab",audit,keep=keep)
        labs,lab_counts=labs_extract(observations,cases)
    if not in_archive and not prefiltered:
        expected=DEMO_SIZES if demo else FULL_SIZES
        for item in audit:
            if item["source"]=="raw":
                item["expected_rows"]=expected[item["table"]]
        if not fixture:
            check(all(item["records"]==expected[item["table"]] for item in audit if item["source"]=="raw"),
                  "Raw row counts do not match the intended release")
    audit=[dict(**{k:r.get(k,"") for k in ("source","table","records","columns","expected_rows")}) for r in audit]
    if not demo:
        check(len({r[H] for r in cases})==len(cases)>0,"No unique study hospital stays")
        check(labs,"No qualified laboratory results")
    ws=windows(labs)
    chrono=windows(labs,chronological=True)
    reports,fe=clinical_tables(cases,labs,ws)
    timing=timing_audit(cases,labs,ws,chrono,fe)
    repeats=repeat_summary(cases)
    check(sum(w["count"] for w in ws)==len(labs) and
          len({align_key("window",w) for w in ws})==len(ws) and
          repeats["observed_outcomes"]+repeats["unknown_outcome"]==len(cases),
          "Inconsistent assay totals or outcome partition")
    current={r["landmark_h"]:r for r in reports["landmarks"] if r["marker_set"]=="meld_na_wbc"}
    for f in fe:
        now=current[f["hour"]]
        check(f["known_status_n"]+f["unknown_status"]==f["stays"] and
              f["observed_deaths"]<=f["known_status_n"] and
              f["one_stay_per_person_min"]<=f["one_stay_per_person_max"]==f["people"]<=f["stays"] and
              f["stays"]<=now["complete_n"]<=now["at_risk_in_icu_n"] and
              f["observed_deaths"]<=now["hospital_deaths_complete"],
              "Inconsistent landmark risk or outcome counts")
        if f["model"]=="current":
            check((f["stays"],f["observed_deaths"])==(now["complete_n"],now["hospital_deaths_complete"]),
                  "Current-window selection disagrees with feasibility summary")
    derived={"diagnosis":dx,"patient":cases,"lab":labs,"window":ws}
    if not demo:
        for table,data in derived.items():
            save(dest/"private"/(NAMES[table]+".csv.gz"),data,labels(table))
        save(dest/"private"/"chronological_windows.csv.gz",chrono,WCOLS)
        save(dest/"private"/"outcome_missingness.csv.gz",[{U:p[U],"known_outcome":int(known(p)),
             "observed_hospital_death":int(deceased(p)) if known(p) else ""} for p in cases])
    save(dest/"input_tables.csv",audit)
    save(dest/"unit_selection.csv",[unit_counts])
    save(dest/"lab_selection.csv",[lab_counts])
    save(dest/"repeated_stays_and_outcomes.csv",[repeats])
    save(dest/"timing.csv",[timing])
    save(dest/"feasibility.csv",fe)
    for k,report in reports.items():
        save(dest/(NAMES[k]+".csv"),report)
    check(not any(timing[k+"_changed_by_time_sort"] for k in ("median","min","max","count")),
          "Chronological sorting changed a permutation-invariant statistic")
    ok=True
    core_ok=""
    # For full release input, finalize every selection and summary before opening the archive.
    if verify and not in_archive:
        archive_info=[]
        refs=read_archive(archive,archive_info)
        save(dest/"input_tables.csv",audit+[dict(**x,expected_rows="") for x in archive_info])
    if in_archive or verify:
        stats=[];errors=[]
        for k,data in {**derived,**reports}.items():
            scope="prefiltered input vs study archive" if prefiltered else "source vs study archive"
            if in_archive:
                scope=("archive input consistency only" if k in ("patient","diagnosis","lab")
                       else "recalculated from archived rows")
            summary,fields=discrepancies(k,data,refs[k],scope)
            stats.append(summary);errors.extend(fields)
        save(dest/"table_comparisons.csv",stats)
        save(dest/"field_comparisons.csv",errors)
        _,chrono_errors=discrepancies("window",chrono,refs["window"],"chronological order vs archived order")
        save(dest/"chronological_vs_archive.csv",chrono_errors)
        ok=all(s["passes_keyed_comparison"] for s in stats)
        if prefiltered:
            # Unordered extracts may alter first/last even if every measured value and all
            # medians match. This exception is never available in complete-release mode.
            core_ok=all(not r["unmatched_extra"] and not r["unmatched_missing"] for r in stats) and all(
                r["string_errors"]+r["numeric_errors"]+r["missingness_errors"]==0 for r in errors
                if not (r["table"]=="window" and r["field"] in {"first","last"}))
    status="prefiltered input only" if prefiltered else "archives only" if in_archive else "demo only" if demo else "raw verification" if verify else "raw extraction only"
    save(dest/"run_status.csv",[dict(mode=status,upstream_verified=int(verify and not in_archive and not prefiltered and ok and not fixture),
          prefiltered=int(prefiltered),prefiltered_excluding_order_sensitive_fields=int(core_ok) if prefiltered else "",
          archive_targets_compared=int(in_archive or verify),all_keyed_comparisons_passed=int(ok) if in_archive or verify else "",
          qualifying_icu_units=len({r[U] for r in dx}),selected_hospital_stays=len(cases),
          unique_patients=len({r[P] for r in cases}),lab_records=len(labs),window_records=len(ws))])
    if prefiltered and core_ok and not ok:
        print("Prefiltered core matches; first or last values differ. Inspect field_comparisons.csv.")
    else:
        check(ok,"Compare the discrepancy reports. Upstream equivalence was not established.")
    return dict(mode=status,diagnoses=len(dx),icu_units=len({r[U] for r in dx}),stays=len(cases),
                people=len({r[P] for r in cases}),labs=len(labs),windows=len(ws))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--raw",type=Path,help="eICU v2.0 directory or ZIP. Include patient, diagnosis and lab.")
    g.add_argument("--prefiltered",type=Path,help="Subset of three full-schema tables plus source_counts.csv, requires --verify")
    g.add_argument("--archive-check",action="store_true")
    g.add_argument("--test",action="store_true")
    p.add_argument("--verify",action="store_true",help="Compare the raw extraction with HCC_ZIP")
    p.add_argument("--demo",action="store_true",help="Check official v2.0.1 demo format only")
    args=p.parse_args()
    if BASE is not None and BASE.resolve().is_relative_to(Path(__file__).resolve().parents[1]):
        p.error("Choose protected outputs outside the code tree.")
    if BASE is None:
        p.error("Set HCC_REBUILD_WORK to a private working directory.")
    if args.prefiltered is not None:
        if not args.verify or args.demo:
            p.error("A prefiltered extract requires --verify and cannot be the demo.")
    elif (args.demo and args.verify) or ((args.demo or args.verify) and args.raw is None):
        p.error("Use --demo or --verify only with --raw. Do not combine them.")
    if args.test:
        import test_fixture
        test_fixture.exercise(sys.modules[__name__])
        return
    destination=BASE/("prefiltered" if args.prefiltered is not None else "archived" if args.archive_check else "demo" if args.demo else "from_source")
    # Prevent a stale success flag if an earlier run was interrupted.
    save(destination/"run_status.csv",[dict(mode="not completed",upstream_verified=0)])
    result=run(destination,args.prefiltered or args.raw,args.verify,args.demo,prefiltered=args.prefiltered is not None)
    print("Cohort and laboratory audit completed. Counts are available only in the protected workspace.")
    if args.archive_check or args.demo or args.prefiltered is not None:
        print("Full eICU source selection has not been verified in this mode.")


if __name__=="__main__":
    try:
        main()
    except AuditError as exc:
        sys.exit(str(exc))
    except Exception as exc:
        sys.exit("Local eICU task stopped. "+type(exc).__name__+" details suppressed to protect restricted records.")
