"""Independent aggregate checks for eICU discharge status and landmark laboratory timing.

Local standard-library code. All keys and individual results remain in memory.
No web requests or patient-level outputs. Input files must be locally authorized.
"""
import argparse, csv, gzip, io, math, os, re, statistics, sys
from collections import defaultdict, Counter
from pathlib import Path
from zipfile import ZipFile

UNIT = "patientunitstayid"
STAY = "patienthealthsystemstayid"
STATUS = "hospitaldischargestatus"
VALID = {"alive","expired"}
LABS = {"total bilirubin":"bilirubin_total","pt - inr":"inr","creatinine":"creatinine",
        "sodium":"sodium","wbc x 1000":"wbc","albumin":"albumin",
        "platelets x 1000":"platelet","lactate":"lactate"}
CORE = {"bilirubin_total","inr","creatinine","sodium","wbc"}
BINS = ("w0_24","w24_48","w48_72")
def require(ok,reason):
    if not ok:
        raise RuntimeError(reason)

def locate(root,table):
    cand=[x for x in root.iterdir() if x.name.lower()==(table+".csv.gz").lower()]
    require(len(cand)==1,"Check the required CSV.GZ table names.")
    return cand[0]

def source(root,table,fields,size=None):
    with gzip.open(locate(root,table),"rt",encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,strict=True)
        names=[x.lower().strip() for x in next(reader)]
        require(set(fields) <= set(names),"Column mismatch.")
        take=[names.index(k) for k in fields]
        n=0
        for row in reader:
            if not row:continue
            require(len(names)==len(row),"Malformed source record.")
            n+=1
            yield tuple(row[i] for i in take)
        if size:require(n==size,"Unexpected source row count for "+table)

def from_archive(path,name):
    with ZipFile(path) as z,z.open("data/derived/eicu_"+name+".csv.gz") as f,gzip.GzipFile(fileobj=f) as g,io.TextIOWrapper(g,encoding="utf-8-sig",newline="") as t:
        return list(csv.DictReader(t))

def write(out,table,data):
    out.mkdir(exist_ok=True,parents=True)
    with (out/(table+".csv")).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader();w.writerows(data)

def cohort(root,archive):
    dx=set(); dx_offset={}
    for u,code,offset in source(root,"diagnosis",[UNIT,"icd9code","diagnosisoffset"],2710672):
        if re.search(r"(?:^|[,\s|;])(?:1550|C220)(?=[,\s|;]|$)",code.upper().replace(".","")):
            dx.add(u)
            if offset.strip(): dx_offset[u]=min(int(offset),dx_offset.get(u,math.inf))
    index={}
    patients={}
    for u,h,person,visit,hd,ud,offset,location in source(root,"patient",[UNIT,STAY,"uniquepid","unitvisitnumber",STATUS,"unitdischargestatus","unitdischargeoffset","hospitaldischargelocation"],200859):
        require(u not in patients,"Duplicate unit key.")
        patients[u]=(h,hd.lower().strip(),person,ud.lower().strip(),offset,location)
        if u not in dx:continue
        rank=(int(visit) if visit else math.inf,int(u))
        if h not in index or rank<index[h][0]:index[h]=(rank,u)
    target={u:patients[u] for _,u in index.values()}
    require(dx and dx<=patients.keys() and set(target)<=dx and
            len(target)==len(index) and set(index)=={patients[u][0] for u in dx} and
            all(h and person for h,_,person,*_ in target.values()),"Incomplete cohort linkage.")
    if archive:
        stored=from_archive(archive,"strict_hcc_cohort")
        require(len(stored)==len(target) and {p[UNIT] for p in stored}==set(target) and
                all(target[p[UNIT]][:3]==(p[STAY],p[STATUS].lower().strip(),p["uniquepid"]) for p in stored),
                "Different patients or discharge status.")
    relatives={u:values for u,values in patients.items() if values[0] in index}
    return target,relatives,dx_offset

def outcome_checks(root,out,target,relatives):
    ap=defaultdict(set)
    ap_rows=Counter()
    for u,status in source(root,"apachePatientResult",[UNIT,"actualhospitalmortality"]):
        if u in relatives:
            stay=relatives[u][0]
            ap_rows[stay]+=1
            ap[stay].add(status.lower().strip())
    result=[]
    for group in ("all","observed","missing"):
        counts=dict(population=group,selected_stays=0,all_linked_units=0,other_linked_units=0,
                    other_units_with_explicit_status=0,stays_with_other_status=0,
                    apache_rows=0,stays_with_apache_rows=0,stays_with_apache_definite=0,
                    apache_alive_only=0,apache_expired_only=0,apache_discordant_within=0,
                    discordant_with_known_status=0,explicit_status_conflict=0,
                    nonblank_discharge_location=0,known_unit_status=0)
        for u,(h,hd,pid,ud,offset,location) in target.items():
            if group=="observed" and hd not in VALID:continue
            if group=="missing" and hd in VALID:continue
            others=[v for k,v in relatives.items() if v[0]==h and k!=u]
            require(all(x[2]==pid for x in others),"Conflicting patient links.")
            other_outcomes=[v[1] for v in others if v[1] in VALID]
            counts["selected_stays"]+=1
            counts["all_linked_units"]+=1+len(others)
            counts["other_linked_units"]+=len(others)
            counts["other_units_with_explicit_status"]+=len(other_outcomes)
            counts["stays_with_other_status"]+=bool(other_outcomes)
            counts["apache_rows"]+=ap_rows[h]
            counts["stays_with_apache_rows"]+=ap_rows[h]>0
            known=ap[h]&VALID
            counts["stays_with_apache_definite"]+=bool(known)
            counts["apache_alive_only"]+=known=={"alive"}
            counts["apache_expired_only"]+=known=={"expired"}
            counts["apache_discordant_within"]+=len(known)>1
            counts["discordant_with_known_status"]+=hd in VALID and bool(known-{hd})
            counts["explicit_status_conflict"]+=len((set(other_outcomes)|{hd})&VALID)>1
            counts["nonblank_discharge_location"]+=bool(location.strip())
            counts["known_unit_status"]+=ud in VALID
        result.append(counts)
    write(out,"discharge_linkage",result)
    total,observed,missing=result
    require(total["selected_stays"]==len(target) and total["all_linked_units"]==len(relatives) and
            all(total[k]==observed[k]+missing[k] for k in total if k!="population"),
            "Inconsistent discharge linkage or outcome partition.")
    print("Same-admission discharge audit finished.",flush=True)


def laboratory(root,target):
    obs=[]
    ids={u.encode() for u in target}
    with gzip.open(locate(root,"lab"),"rb") as fh:
        fields=next(csv.reader([next(fh).decode("utf-8-sig").lower()]))
        require(fields[:2]==["labid",UNIT] and {"labname","labresult","labresultoffset","labresultrevisedoffset"}<=set(fields),"Lab columns changed.")
        n=0
        for rec in fh:
            if not rec.strip():continue
            if rec.count(b'"')%2:
                parts=[rec]
                for line in fh:
                    parts.append(line)
                    if line.count(b'"')%2:break
                else:raise RuntimeError("Truncated lab row.")
                rec=b''.join(parts)
            n+=1
            key=rec.split(b",",2)[1].strip(b'"')
            if key not in ids:continue
            row=next(csv.reader(io.StringIO(rec.decode("utf-8")),strict=True))
            require(len(row)==len(fields),"Lab row malformed.")
            x=dict(zip(fields,row))
            name=x["labname"].strip().lower()
            if name not in LABS:continue
            try:
                t=int(x["labresultoffset"]);v=float(x["labresult"])
            except ValueError:continue
            if not (0<=t<=4320 and math.isfinite(v)):continue
            revised=x["labresultrevisedoffset"]
            obs.append((x[UNIT],LABS[name],t,v,int(revised) if revised.strip() else None))
        require(n==39132531,"Unexpected lab row count.")
    return obs

def summarize(obs,stop=None):
    x=defaultdict(list)
    seen=set()
    for u,m,t,val,rev in obs:
        if stop is not None and (rev is None or rev>stop):continue
        k=(u,m,t,val)
        if k in seen:continue
        seen.add(k)
        x[u,m,BINS[int(t>=1440)+int(t>=2880)]].append(val)
    return {k:statistics.median(v) for k,v in x.items()},len(seen)

def timed_checks(out,target,obs,archive,dx_offset):
    baseline,n=summarize(obs)
    require(0<len(baseline)<=n==len({x[:4] for x in obs}) and
            {u for u,_,_ in baseline}=={x[0] for x in obs}<=target.keys(),
            "Lab totals or unit linkage differ.")
    if archive:
        export=from_archive(archive,"hcc_window_summaries")
        require(len(export)==len(baseline) and {(x[UNIT],x["biomarker"],x["window"]) for x in export}==set(baseline) and
                all(math.isclose(baseline[x[UNIT],x["biomarker"],x["window"]],float(x["median"]),rel_tol=1e-8,abs_tol=1e-8) for x in export),"Archive window mismatch.")
    timing=[]; combined=[]
    for h in [24,48,72]:
        now,_=summarize(obs,h*60)
        at={u for u,v in target.items() if float(v[4])>h*60}
        for model in ["current"]+([] if h==24 else ["history"]):
            windows=BINS[h//24-(2 if model=="history" else 1):h//24]
            required=[(m,w) for m in CORE for w in windows]
            val=lambda u,d:all((u,m,w) in d for m,w in required)
            full={u for u in at if val(u,baseline)}
            rt={u for u in at if val(u,now)}
            require(rt<=full,"Temporal eligibility invariant.")
            changed=lambda u:any(not math.isclose(baseline[(u,m,w)],now[(u,m,w)],rel_tol=1e-10,abs_tol=1e-10) for m,w in required)
            row=dict(landmark_hour=h,model=model,at_risk=len(at),original_n=len(full),
                     original_known=sum(target[u][1] in VALID for u in full),
                     original_deaths=sum(target[u][1]=="expired" for u in full),
                     retained_n=len(rt),lost=len(full-rt),median_changed=sum(map(changed,rt)),
                     known_retained=sum(target[u][1] in VALID for u in rt),
                     deaths_retained=sum(target[u][1]=="expired" for u in rt),
                     persons_retained=len({target[u][2] for u in rt}))
            timing.append(row)
            diagnosis_seen={u for u in full if dx_offset.get(u,math.inf)<=h*60}
            both=rt & diagnosis_seen
            combined.append(dict(landmark_hour=h,model=model,original_n=len(full),
                original_known=row["original_known"],original_deaths=row["original_deaths"],
                diagnosis_by_landmark=len(diagnosis_seen),lab_revision_by_landmark=len(rt),
                retained_n=len(both),lost=len(full-both),known_retained=sum(target[u][1] in VALID for u in both),
                deaths_retained=sum(target[u][1]=="expired" for u in both),
                median_changed=sum(map(changed,both)),persons_retained=len({target[u][2] for u in both})))
            if model=="current":
                current,available,documented=full,rt,both
            else:
                require(full<=current and rt<=available and both<=documented,
                        "History eligibility exceeds current-window eligibility.")
    require(all(r["original_n"]==r["retained_n"]+r["lost"] and
                r["deaths_retained"]<=r["known_retained"]<=r["retained_n"] and
                r["deaths_retained"]<=r["original_deaths"]<=r["original_known"]<=r["original_n"]
                for r in timing+combined),"Inconsistent timing denominators.")
    write(out,"revision_timing",timing)
    write(out,"combined_timing",combined)
    write(out,"laboratory_audit",[dict(unique_assays=n,windows=len(baseline),input_records=len(obs),
         missing_revision_offsets=sum(x[-1] is None for x in obs),
         revision_before_collection=sum(x[-1] is not None and x[-1]<x[2] for x in obs))])
    print("Landmark timing audit finished.",flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source",type=Path,required=True,help="Directory of authorized eICU-CRD v2.0 CSV.GZ files")
    ap.add_argument("--archive",type=Path,help="Optional trusted study ZIP with archived eICU exports")
    ap.add_argument("--out",type=Path,required=True,help="Output directory for aggregate CSV files")
    ap.add_argument("--outcome-only",action="store_true")
    args=ap.parse_args()
    if args.out.resolve().is_relative_to(Path(__file__).resolve().parents[1]):
        ap.error("Choose protected outputs outside the code tree.")
    require(not args.out.resolve().is_relative_to(args.source.resolve()),"Separate outputs from sources.")
    target,relatives,dx_offset=cohort(args.source,args.archive)
    outcome_checks(args.source,args.out,target,relatives)
    if not args.outcome_only:timed_checks(args.out,target,laboratory(args.source,target),args.archive,dx_offset)
if __name__=="__main__":
    try:main()
    except RuntimeError as exc:sys.exit(str(exc))
    except Exception as exc:sys.exit("Audit interrupted: "+type(exc).__name__)

