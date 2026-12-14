"""Local-only, streaming extraction of liver procedure proxies from MIMIC-IV v2.2.

Run python -B liver.py after rebuilding the strict laboratory table.
The restricted patient flags must stay in the private folder.
"""
from collections import defaultdict
import csv
from datetime import date, datetime, timedelta
import gzip
import io
import os
import re
import sys
from zipfile import ZipFile

from extra_io import SOURCE, PRIVATE, prepare, strict_rows
HERE = prepare("liver")
COUNTS = {"admissions": 431231, "d_icd_procedures": 85257, "d_hcpcs": 89200,
          "procedures_icd": 669186, "hcpcsevents": 150771}
H72 = timedelta(hours=72)


def check(ok):
    if not ok:
        raise ValueError("Consistency check failed")


def read_rows(name):
    member = "mimic-iv-2.2/hosp/" + name + ".csv.gz"
    with ZipFile(SOURCE) as z, z.open(member) as raw, gzip.GzipFile(fileobj=raw) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8-sig", newline="") as f:
            n = 0
            for r in csv.DictReader(f, strict=True):
                n += 1
                yield r
            check(n == COUNTS[name])


def key(r):
    return r["subject_id"], r["hadm_id"]


def icd(r):
    return r["icd_version"].strip(), r["icd_code"].strip().upper().replace(".", "")


def cohort():
    index = {}
    eligible = set()
    for r in strict_rows():
        p = key(r)
        check(p not in index and all(v.isdigit() for v in p))
        check(r["strict_hcc"].lower() in {"true", "1"})
        a, b = datetime.fromisoformat(r["admittime"]), datetime.fromisoformat(r["dischtime"])
        check(a <= b)
        index[p] = (a, b)
        if b > a + H72 and (not r["deathtime"] or datetime.fromisoformat(r["deathtime"]) > a+H72):
            eligible.add(p)
    check(len(index) == len({p[0] for p in index}) == len({p[1] for p in index}) == 997)
    check(eligible and eligible <= index.keys())
    verified = set()
    for r in read_rows("admissions"):
        p = key(r)
        if p in index:
            check(p not in verified and index[p] == (
                datetime.fromisoformat(r["admittime"]), datetime.fromisoformat(r["dischtime"])))
            verified.add(p)
    check(verified == set(index))
    return index, eligible


def pcs(operation, parts, approaches):
    return {"0F"+operation+body+route+"ZZ" for body in parts for route in approaches}


# Codes are exact after removal of dots. The code system is part of the key.
# The additional destruction category is an audit only, outside the primary proxy.
DICTIONARY = [
    ("9", {"5022","503"}, "resection", "partial hepatectomy|lobectomy of liver"),
    ("10", pcs("B","012","034") | pcs("T","12","04"),
     "resection", "(excision|resection).*liver"),
    ("9", {"5023","5024","5025","5026"}, "ablation", "ablation.*liver"),
    ("10", pcs("5","012","034"), "ablation", "destruction.*liver"),
    ("9", {"5029"}, "other_destruction", "destruction.*liver"),
    ("10", {c[:-1]+"F" for c in pcs("5","012","034")},
     "electroporation", "destruction.*liver.*electroporation"),
    ("9", {"5051","5059"}, "transplant", "liver.*transplant|transplant.*liver"),
    ("10", {"0FY00Z0","0FY00Z1","0FY00Z2"}, "transplant", "transplantation of liver"),
    ("9", {"3880","3886"}, "occlusion9", "occlusion"),
    ("10", {"04L33CZ","04L33DZ","04L33ZZ"}, "occlusion10", "occlusion of hepatic artery"),
    ("9", {"9925"}, "chemo9", "chemother"),
    ("10", {"3E05305"}, "chemo10", "antineoplastic.*peripheral artery"),
    ("9", {"3891","8840","8847"}, "arterial9", "catheter|arterio"),
    ("10", {part+contrast+qualifier for part in ("B412","B41B")
            for contrast in "01Y" for qualifier in ("10","ZZ")},
     "arterial10", "fluoroscopy.*(hepatic|abdominal).*arter"),
]
HCPCS = {"embol_hcpcs": {"37204","37243","75894"},
         "chemo_hcpcs": {"96420","96422","96423","96425"}}


def verify_codes():
    selected = {(v,c):(group,keyword) for v,codes,group,keyword in DICTIONARY for c in codes}
    check(len(selected) == sum(len(codes) for _,codes,_,_ in DICTIONARY))
    found = set()
    for r in read_rows("d_icd_procedures"):
        k = icd(r)
        if k in selected:
            group, pattern = selected[k]
            title = r["long_title"].lower()
            check(k not in found and re.search(pattern,title))
            if group in ("ablation","resection"):
                check(not re.search("diagnostic|biopsy|transplant|total hepatectomy", title))
            found.add(k)
    check(found == set(selected))
    hc = {code:group for group, codes in HCPCS.items() for code in codes}
    found = {r["code"].strip() for r in read_rows("d_hcpcs") if r["code"].strip() in hc}
    check(found == set(hc))
    return {k:v[0] for k,v in selected.items()}, hc


def events(index):
    lookup, hc = verify_codes()
    evidence = {p:defaultdict(set) for p in index}
    coverage = {}
    for table in ("procedures_icd","hcpcsevents"):
        documented = set()
        for r in read_rows(table):
            p = key(r)
            if p not in index or not r["chartdate"]:
                continue
            day = date.fromisoformat(r["chartdate"])
            a,b = index[p]
            if not a.date() <= day <= b.date():
                continue
            documented.add(p)
            group = (lookup.get(icd(r)) if table=="procedures_icd"
                     else hc.get(r["hcpcs_cd"].strip().upper()))
            if group:
                evidence[p][group].add(day)
        coverage[table] = len(documented)
    return evidence, coverage


GROUPS = {
    "liver":"Primary composite of resection or ablation/destruction",
    "resection":"Partial liver excision or lobar resection",
    "ablation":"Ablation or liver destruction proxy",
    "transplant":"Liver transplantation, separate from primary composite",
    "tace":"Same-day embolization/occlusion and chemotherapy codes, unconfirmed TACE",
    "arterial_chemo":"Broader same-day arterial procedure and chemotherapy screen",
}


def classify(e):
    # Date sets enforce same-day AND same-admission co-occurrence.
    dual = ((e["occlusion9"] & e["chemo9"]) | (e["occlusion10"] & e["chemo10"]) |
            (e["embol_hcpcs"] & (e["chemo9"] | e["chemo10"] | e["chemo_hcpcs"])) |
            ((e["occlusion9"] | e["occlusion10"]) & e["chemo_hcpcs"]))
    arterial = dual | (e["arterial9"] & e["chemo9"]) | (e["arterial10"] & e["chemo10"])
    return {"liver": e["resection"] | e["ablation"], "resection": e["resection"],
            "ablation": e["ablation"], "transplant": e["transplant"],
            "tace": dual, "arterial_chemo": arterial}


def make_flags(index,evidence):
    flags = {}
    for p,(a,b) in index.items():
        f = {}
        cutoff = (a+H72).date()
        for group,days in classify(evidence[p]).items():
            f[group+"_any"] = int(bool(days))
            f[group+"72"] = int(any(d < cutoff for d in days))
            f[group+"72_possible"] = int(any(d <= cutoff for d in days))
            check(f[group+"72"] <= f[group+"72_possible"] <= f[group+"_any"])
        for suffix in ("_any","72","72_possible"):
            check(f["liver"+suffix] == max(f["resection"+suffix],f["ablation"+suffix]))
            check(f["tace"+suffix] <= f["arterial_chemo"+suffix])
        flags[p] = f
    return flags


def masked(n):
    return "<10" if 0 < n < 10 else str(n)


def save(index,eligible,flags,coverage,evidence):
    PRIVATE.mkdir(exist_ok=True)
    outfile = PRIVATE/"liver.csv"
    tmp = outfile.with_suffix(".tmp")
    fields = list(next(iter(flags.values())))
    with os.fdopen(os.open(tmp, os.O_CREAT|os.O_EXCL|os.O_WRONLY, 0o600),
                   "w", encoding="utf-8",newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["subject_id","hadm_id",*fields])
        for p in index:
            writer.writerow([*p,*(flags[p][k] for k in fields)])
    os.replace(tmp, outfile)
    with (HERE/"procedure_summary.csv").open("w",encoding="utf-8",newline="") as f:
        w = csv.writer(f)
        w.writerow(["population","n","proxy","definition","before_landmark_date",
                    "through_landmark_date","whole_admission"])
        for pop,keys in (("Index admissions",index),("Alive and in hospital at 72 h",eligible)):
            for group,definition in GROUPS.items():
                w.writerow([pop,len(keys),group,definition]+[
                    masked(sum(flags[p][group+s] for p in keys)) for s in ("72","72_possible","_any")])
    with (HERE/"procedure_audit.csv").open("w",encoding="utf-8",newline="") as f:
        w = csv.writer(f)
        w.writerow(["audit","index_admissions_n","patients_with_evidence"])
        for source,n in coverage.items():
            w.writerow(["Dated records during admission in "+source,len(index),masked(n)])
        for group in ("other_destruction","electroporation"):
            w.writerow(["Excluded from primary code list: "+group,len(index),
                        masked(sum(bool(evidence[p][group]) for p in index))])
        w.writerow(["Both resection and ablation codes",len(index),masked(
            sum(f["resection_any"] and f["ablation_any"] for f in flags.values()))])


def main():
    index,eligible = cohort()
    ev,coverage = events(index)
    flags = make_flags(index,ev)
    save(index,eligible,flags,coverage,ev)
    print("Liver procedure checks complete. Aggregate tables written.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        # Never print source rows, timestamps or patient-level error values.
        tb = exc.__traceback__
        lines = []
        while tb is not None:
            lines.append(str(tb.tb_lineno))
            tb = tb.tb_next
        sys.exit("Extraction stopped: "+type(exc).__name__+" at lines "+",".join(lines))
