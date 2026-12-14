"""Run local source checks with optional author-only reference comparisons."""
import argparse
import csv
from datetime import datetime, timedelta
import math
from pathlib import Path
import subprocess
import sys

from extra_io import EXTRA, PRIVATE, SUMMARY, prepare, strict_rows


ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT/"reference"
TASKS = ("rrt", "afp", "medication", "liver")
MARKERS = ("meld_na", "bilirubin_total", "inr", "creatinine", "sodium", "wbc", "platelet")


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def key(r):
    return r["subject_id"], r["hadm_id"]


def window_available(r, marker, left):
    suffix = "" if marker=="meld_na" else "_median"
    value = r[f"{marker}_w{left}_{left+24}{suffix}"].strip().lower()
    return value not in {"","nan","na","null"} and math.isfinite(float(value))


def risk_sets():
    groups = {k:set() for k in ("all_admissions","inpatient_72h",*MARKERS)}
    for r in strict_rows():
        p = key(r)
        groups["all_admissions"].add(p)
        boundary = datetime.fromisoformat(r["admittime"])+timedelta(hours=72)
        if datetime.fromisoformat(r["dischtime"])<=boundary:
            continue
        if r["deathtime"] and datetime.fromisoformat(r["deathtime"])<=boundary:
            continue
        groups["inpatient_72h"].add(p)
        for m in MARKERS:
            if sum(window_available(r,m,start) for start in (0,24,48))>=2:
                groups[m].add(p)
    require(groups["inpatient_72h"] <= groups["all_admissions"] and
            all(groups[m] and groups[m] <= groups["inpatient_72h"] for m in MARKERS),
            "Empty or inconsistent marker risk sets.")
    return groups


def crosscheck():
    groups=risk_sets()
    data={k:{} for k in groups["all_admissions"]}
    for name in ("afp","rrt","liver","med"):
        observed=set()
        with (PRIVATE/(name+".csv")).open("r",encoding="utf-8-sig",newline="") as f:
            for r in csv.DictReader(f,strict=True):
                p=key(r)
                require(p in data and p not in observed,"Inconsistent admission keys.")
                observed.add(p)
                for field,bit in r.items():
                    if field in ("subject_id","hadm_id"):
                        continue
                    require(bit in {"0","1"} and field not in data[p],"Invalid binary indicator.")
                    data[p][field]=int(bit)
        require(observed==data.keys(),"Incomplete patient flags.")
    for r in data.values():
        windows=sum(r["afp"+str(k)] for k in range(3))
        r["afp_num"]=int(windows>=1)
        r["afp_rep"]=int(windows>=2)
        r["local_or_transplant"]=max(r["liver72"],r["transplant72"])
        r["broad_exclude"]=max(r["local_or_transplant"],r["arterial_chemo72"],r["drug_admin72"])
        r["rrt_broad"]=max(r["rrt72_possible"],r["rrt72_extended"])
        require(r["afp_rep"]<=r["afp_num"]<=r["afp_any"] and
                r["drug_admin72"]<=r["drug_admin"]<=r["drug_mention"]<=r["emar_observed"] and
                r["drug_admin72"]<=r["emar72_observed"]<=r["emar_observed"] and
                r["drug_rx72"]<=r["drug_rx"] and
                r["rrt72"]<=r["rrt72_possible"]<=r["rrt_any"] and
                r["rrt72"]<=r["rrt72_extended"]<=r["rrt_any_extended"] and
                r["liver72"]==max(r["resection72"],r["ablation72"]) and
                r["liver72"]<=r["liver72_possible"]<=r["liver_any"],"Flag consistency failed.")
    fields=("afp_num","afp_rep","rrt_any","rrt72","rrt72_possible","rrt72_extended",
            "rrt_broad","liver72","liver72_possible","liver_any","local_or_transplant","broad_exclude")
    out=[]
    for pop,keys in groups.items():
        for field in fields:
            n=sum(data[p][field] for p in keys)
            out.append(dict(population=pop,indicator=field,count=n,denominator=len(keys),
                            percent=100*n/len(keys)))
    save(SUMMARY/"exposure_denominators.csv",out)


def read_table(path):
    with path.open("r",encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,strict=True)
        header=next(reader)
        rows=list(reader)
    require(all(len(r)==len(header) for r in rows),"Unexpected aggregate file format.")
    return header,sorted(rows)


def compare():
    files=sorted(REFERENCE.rglob("*.csv"))
    require(len(files)==12,"Missing aggregate reference files.")
    report=[]
    for src in files:
        name=src.relative_to(REFERENCE)
        a,x=read_table(src)
        b,y=read_table(SUMMARY/name)
        require(a==b and len(x)==len(y),"Aggregate layout mismatch: "+name.as_posix())
        disagreements=0
        for old,new in zip(x,y):
            for field,left,right in zip(a,old,new):
                if field=="percent":
                    disagreements+=int(abs(float(left)-float(right))>1e-10)
                else:
                    disagreements+=int(left!=right)
        report.append(dict(table=name.as_posix(),rows=len(x),columns=len(a),
                           cells_compared=len(x)*len(a),disagreements=disagreements))
    save(SUMMARY/"aggregate_agreement.csv",report)
    require(not any(r["disagreements"] for r in report),"Aggregate discrepancies found.")
    print("All 12 aggregate reference tables matched.",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only",action="store_true",
                        help="Use existing restricted flags and aggregate source summaries.")
    parser.add_argument("--no-compare",action="store_true",
                        help="Run without opening the accompanying historical summaries.")
    args=parser.parse_args()
    prepare("rrt")
    if not args.check_only:
        for name in TASKS:
            print("Processing",name,flush=True)
            subprocess.run([sys.executable,"-X","utf8","-B",str(ROOT/(name+".py"))],
                           check=True)
    crosscheck()
    if not args.no_compare and REFERENCE.is_dir():
        compare()
    else:
        print("Finished source linkage. Historical CSVs are optional and excluded from this distribution.")


if __name__=="__main__":
    try:
        main()
    except RuntimeError as exc:
        sys.exit(str(exc))
    except Exception as exc:
        sys.exit("Local verification stopped: "+type(exc).__name__)
