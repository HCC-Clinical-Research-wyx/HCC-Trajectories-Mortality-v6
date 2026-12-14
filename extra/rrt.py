"""Run from the parent directory with Python 3.10+. No raw tables are unpacked.
The private CSV is for local linkage only. Never release it with study results.
"""
import csv
import gzip
import io
import math
import sys
from collections import defaultdict
from datetime import datetime, timedelta, date
from zipfile import ZipFile

from extra_io import SOURCE as RAW, PRIVATE as PRIV, prepare, strict_rows

OUT = prepare("rrt")
# Official v2.2 release checks: github.com/MIT-LCP/mimic-code/blob/5dc6117100ce2a4e42d8a6c9c05ca0a8f295c399/mimic-iv/buildmimic/postgres/validate.sql
N = dict(admissions=431231, procedures_icd=669186, d_icd_procedures=85257, d_items=4014,
         procedureevents=696092, inputevents=8978893, chartevents=313645063)
ICD = {("9",v) for v in ("3995","5498")} | {("10",v) for v in
       ("5A1D00Z","5A1D60Z","5A1D70Z","5A1D80Z","5A1D90Z","3E1M39Z")}
PE = {"225441":"Hemodialysis","225802":"Dialysis - CRRT","225803":"Dialysis - CVVHD",
      "225805":"Peritoneal Dialysis","225809":"Dialysis - CVVHDF","225955":"Dialysis - SCUF"}
CE = {"226499":"Hemodialysis Output","224154":"Dialysate Rate","224191":"Hourly Patient Fluid Removal",
      "225806":"Volume In (PD)","225807":"Volume Out (PD)","228005":"PBP (Prefilter) Replacement Rate",
      "228006":"Post Filter Replacement Rate","224144":"Blood Flow (ml/min)","224153":"Replacement Rate",
      "226457":"Ultrafiltrate Output","227290":"CRRT mode","225965":"Peritoneal Dialysis Catheter Status"}
IE = {"227525":"Calcium Gluconate (CRRT)","227536":"KCl (CRRT)"}
STATUS = {"finishedrunning","stopped","paused","changed"}
H72 = timedelta(hours=72)
dt = datetime.fromisoformat


class AuditError(Exception):
    pass


def must(expr, reason):
    if not expr:
        raise AuditError(reason)


def rows(z, table, fields, items=None):
    module = "hosp" if table in ("admissions","procedures_icd","d_icd_procedures") else "icu"
    with z.open(f"mimic-iv-2.2/{module}/{table}.csv.gz") as raw, gzip.GzipFile(fileobj=raw) as gz:
        src = csv.reader(io.TextIOWrapper(gz,encoding="utf-8-sig",newline=""), strict=True)
        header = next(src)
        must(set(fields.split()) <= set(header), "schema "+table)
        it = header.index("itemid") if items else None
        n = 0
        for r in src:
            n += 1
            must(len(r)==len(header), "width "+table)
            if items is None or r[it] in items:
                yield dict(zip(header,r))
        must(n==N[table], "count "+table)
        print(table,"checked",flush=True)


def key(r):
    return r["subject_id"],r["hadm_id"]


def code(r):
    return r["icd_version"].strip(),r["icd_code"].replace(".","").strip().upper()


def stays():
    result = {}
    for r in strict_rows():
        p = key(r)
        must(p not in result and all(v.isdigit() and len(v)==8 for v in p),"cohort keys")
        result[p] = dt(r["admittime"]),dt(r["dischtime"])
    must(len(result)==len(set(s for s,h in result))==len(set(h for s,h in result))==997,"cohort size")
    return result


def good_value(v):
    try:
        x = float(v)
        return math.isfinite(x) and x>0
    except ValueError:
        return False


def direct(z,ad):
    matched = set()
    for r in rows(z,"admissions","subject_id hadm_id admittime dischtime admit_provider_id"):
        p = key(r)
        if p in ad:
            must(p not in matched and ad[p]==(dt(r["admittime"]),dt(r["dischtime"])),"admission linkage")
            matched.add(p)
    must(len(matched)==len(ad),"cohort linkage")
    observed = set()
    for r in rows(z,"d_icd_procedures","icd_code icd_version long_title"):
        if code(r) in ICD:
            must(any(w in r["long_title"].lower() for w in ("dialysis","urinary filtration","dialysate")),"ICD labels")
            observed.add(code(r))
    must(observed==ICD, "ICD dictionary")
    D = {**PE,**IE,**CE}
    obs = {r["itemid"]:(r["label"],r["linksto"]) for r in rows(z,"d_items","itemid label linksto",D)}
    must(obs=={i:(lbl,"procedureevents" if i in PE else "inputevents" if i in IE else "chartevents") for i,lbl in D.items()},"ICU dictionary")
    flags = {p:set() for p in ad}
    scuf = defaultdict(list)
    for r in rows(z,"procedures_icd","subject_id hadm_id chartdate icd_version icd_code"):
        p = key(r)
        if p not in ad or code(r) not in ICD or not r["chartdate"]:
            continue
        a,b = ad[p]
        day = date.fromisoformat(r["chartdate"])
        if a.date() <= day <= b.date():
            flags[p].add("icd_any")
            if day < (a+H72).date():
                flags[p].add("icd72")
            if day <= (a+H72).date():
                flags[p].add("icd72_possible")
    for r in rows(z,"procedureevents","subject_id hadm_id stay_id statusdescription starttime endtime itemid value",PE):
        p = key(r)
        if p not in ad or "".join(r["statusdescription"].lower().split()) not in STATUS:
            continue
        if not good_value(r["value"]) or not r["starttime"] or not r["endtime"]:
            continue
        a,b = ad[p]
        start,end = dt(r["starttime"]), dt(r["endtime"])
        if r["itemid"]=="225955":
            if end>start:
                scuf[p,r["stay_id"]].append((start,end))
            continue
        if a<=start<=b and end>start:
            flags[p].add("pe_any")
            if start<=a+H72:
                flags[p].add("pe72")
    for f in flags.values():
        if f & {"icd_any","pe_any"}:
            f.add("rrt_any")
        if f & {"icd72","pe72"}:
            f.add("rrt72")
        if f & {"icd72_possible","pe72"}:
            f.add("rrt72_possible")
    return flags,scuf


def write_private(flags, extended=False):
    cols = ["rrt_any","rrt72","rrt72_possible"] + (["rrt72_extended","rrt_any_extended"] if extended else [])
    PRIV.mkdir(exist_ok=True)
    path = PRIV/("rrt.csv" if extended else "rrt_primary.csv")
    tmp = path.with_suffix(".part")
    with tmp.open("w",encoding="utf8",newline="") as f:
        w = csv.writer(f)
        w.writerow(["subject_id","hadm_id"]+cols)
        for p,s in flags.items():
            w.writerow([*p,*(int(c in s) for c in cols)])
    tmp.replace(path)
    print("Primary available" if not extended else "Extended available", flush=True)


def totals(flags):
    return {c:sum(c in f for f in flags.values()) for c in set.union(*flags.values())}

def target_chart(z,ad):
    # Subject and admission are the first two fields, both unquoted 8-digit IDs.
    # A physical line may lie inside a quoted value. CSV quote parity is evaluated
    # on every row containing a quote before testing prefixes. Escaped "" pairs
    # leave parity unchanged. Verify the logical record total against v2.2.
    prefixes = {(",".join(p)+",").encode() for p in ad}
    with z.open("mimic-iv-2.2/icu/chartevents.csv.gz") as raw, gzip.GzipFile(fileobj=raw) as gz:
        header = next(csv.reader([gz.readline().decode("utf-8-sig")]))
        must(header[:2]==["subject_id","hadm_id"] and set("stay_id charttime itemid value valuenum".split())<=set(header),"chart schema")
        item = header.index("itemid")
        n=0
        src = iter(gz)
        for line in src:
            n += 1
            if n % 50000000 == 0:
                print("Chart scan",n,"logical rows",flush=True)
            if b'"' in line and line.count(b'"')%2:
                lines = [line]
                for part in src:
                    lines.append(part)
                    if part.count(b'"')%2:
                        break
                else:
                    raise AuditError("unterminated chart record")
                line = b"".join(lines)
            if line[:18] not in prefixes:
                if line[8:9]==b"," and line[17:18]==b",":
                    continue
                # Fallback for unanticipated quoted key fields.
            r = next(csv.reader(io.StringIO(line.decode("utf8"),newline=""),strict=True))
            must(len(r)==len(header),"chart record width")
            if r[item] in CE and (r[0],r[1]) in ad:
                yield dict(zip(header,r))
        must(n==N["chartevents"],"chart count")
        print("chartevents checked",flush=True)


def extension(z,ad,flags,scuf):
    # Restrict to recorded treatment, not a line, a prescription, a target, or SCUF.
    # A single isolated CRRT-mode entry or arterial blood flow does not suffice.
    observations=defaultdict(set)
    for r in target_chart(z,ad):
        p = key(r)
        a,b = ad[p]
        if not r["charttime"]:
            continue
        stamp = dt(r["charttime"])
        if not a<=stamp<=b:
            continue
        k = p,r["stay_id"],stamp
        if r["itemid"]=="227290":
            mode = r["value"].upper().strip()
            if mode in ("CVVH","CVVHD","CVVHDF","SCUF"):
                observations[k].add(mode)
        elif good_value(r["valuenum"]):
            observations[k].add(r["itemid"])
    for r in rows(z,"inputevents","subject_id hadm_id stay_id statusdescription starttime endtime itemid amount",IE):
        p = key(r)
        if p not in ad or "".join(r["statusdescription"].lower().split()) not in STATUS:
            continue
        if not good_value(r["amount"]) or not r["starttime"] or not r["endtime"]:
            continue
        a,b = ad[p]
        start,end = dt(r["starttime"]), dt(r["endtime"])
        if a<=start<=b and end>start:
            observations[p,r["stay_id"],start].add("crrt_input")
    for (p,stay,stamp),evidence in observations.items():
        if "SCUF" in evidence or any(start<=stamp<=end for start,end in scuf.get((p,stay),[])):
            continue
        signals = set()
        if evidence & {"226499","225806","225807","224154","224153","228005","228006"}:
            signals.add("chart")
        if evidence & {"CVVH","CVVHD","CVVHDF"} and evidence & {"224144","224191","226457"}:
            signals.add("chart")
        if "crrt_input" in evidence:
            signals.add("infusion")
        for source in signals:
            flags[p].add(source+"_any")
            if stamp<=ad[p][0]+H72:
                flags[p].add(source+"72")
    for f in flags.values():
        for scope in ("72","_any"):
            if f & {s+scope for s in ["rrt","chart","infusion"]}:
                f.add("rrt"+scope+"_extended")
    return flags


def write_table(path, rows_to_write):
    with path.open("w",encoding="utf8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows_to_write[0]))
        w.writeheader()
        w.writerows(rows_to_write)


def summarize(ad,flags):
    # Recreate eligibility before class modeling from observed window values.
    groups = {"strict_HCC":set(ad)}
    cohorts = {h:set() for h in (24,48,72)}
    samples = {"meld_na":set(), "creatinine":set()}
    for r in strict_rows():
        p = key(r)
        a,b = ad[p]
        for h in cohorts:
            boundary = a+timedelta(hours=h)
            if b>boundary and (not r["deathtime"] or dt(r["deathtime"])>boundary):
                cohorts[h].add(p)
        if p not in cohorts[72]:
            continue
        for marker in samples:
            suffix = "_median" if marker=="creatinine" else ""
            v = [r[f"{marker}_w{start}_{start+24}{suffix}"] for start in (0,24,48)]
            if sum(x.strip().lower() not in {"","na","nan","null"} and math.isfinite(float(x)) for x in v)>=2:
                samples[marker].add(p)
    for h,g in cohorts.items():
        groups[f"inpatient_survivors_{h}h"]=g
    for marker,g in samples.items():
        groups["trajectory_"+marker]=g
    must([len(cohorts[h]) for h in (24,48,72)]==[811,653,563],"risk set sizes")
    must(len(groups["trajectory_meld_na"])==390 and len(groups["trajectory_creatinine"])==547,"trajectory sizes")
    for f in flags.values():
        must("rrt72" not in f or {"rrt_any","rrt72_possible","rrt72_extended"}<=f,"flag nesting")
        must("rrt72_possible" not in f or "rrt_any" in f,"date nesting")
        must(not f.intersection({"rrt_any","rrt72_extended"}) or "rrt_any_extended" in f,"extended nesting")
    tab = []
    fields = ["rrt_any","rrt72","rrt72_possible","rrt72_extended","rrt_any_extended"]
    for group,points in groups.items():
        row = dict(group=group,n=len(points))
        for field in fields:
            n = sum(field in flags[p] for p in points)
            row[field+"_n"] = n
            row[field+"_pct"] = round(100*n/len(points),3)
        tab.append(row)
    write_table(OUT/"rrt_summary.csv",tab)
    audit = []
    for source in ("icd_any","icd72","icd72_possible","pe_any","pe72"):
        audit.append(dict(primary_source=source,cohort_n=len(ad),patients=sum(source in f for f in flags.values())))
    write_table(OUT/"rrt_sources.csv",audit)
    audit = [dict(table=k,validated_release_rows=v) for k,v in N.items()]
    write_table(OUT/"rrt_input_audit.csv",audit)

def main():
    with ZipFile(RAW) as z:
        ad = stays()
        flags,scuf = direct(z,ad)
        write_private(flags)
        flags = extension(z,ad,flags,scuf)
        write_private(flags,extended=True)
        summarize(ad,flags)
        print("Aggregate RRT summaries written",flush=True)


if __name__=="__main__":
    try:
        main()
    except AuditError as exc:
        sys.exit(str(exc))
    except Exception as exc:
        sys.exit("Audit stopped: "+type(exc).__name__)

