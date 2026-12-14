"""Offline MIMIC-IV v2.2 audit. Use the rebuilt strict-cohort feature table.
The private directory contains restricted records and must not be shared.
"""
import csv
import gzip
import io
import math
import os
import re
import sys
from collections import Counter, defaultdict
from contextlib import contextmanager
from datetime import datetime, timedelta
from zipfile import ZipFile

from extra_io import SOURCE, PRIVATE, STRICT, prepare, strict_rows
from hashlib import sha256
OUT=prepare("afp")
PREFIX = "mimic-iv-2.2/hosp/"
LABS = PREFIX+"labevents.csv.gz"
AFP = "50864"
N_LABS = 118171367


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


@contextmanager
def stream(archive, member):
    with ZipFile(archive) as z, z.open(member) as m, gzip.GzipFile(fileobj=m) as f:
        with io.TextIOWrapper(f, encoding="utf-8-sig", newline="") as text:
            yield csv.DictReader(text, strict=True)


def index_records():
    stays = {}
    for r in strict_rows():
        p = (r["subject_id"],r["hadm_id"])
        stays[p] = (datetime.fromisoformat(r["admittime"]), datetime.fromisoformat(r["dischtime"]),
                    r["icd_version"].strip(),r["icd_code"].strip().upper().replace(".",""))
    require(len(stays) == len({p[0] for p in stays}) == len({p[1] for p in stays}) == 997, "Index mismatch")
    return stays


def numeric(x):
    try:
        v = float(x)
        return math.isfinite(v) and v >= 0
    except ValueError:
        return False


def classify(r):
    value = r["value"].strip().lower()
    comment = re.sub(r"\s+", " ", r["comments"].strip().lower())
    num = r"(?:\d+(?:[.,]\d*)?|\.\d+)(?:e[+-]?\d+)?"
    cmp = r"(?:(?:less than|greater than|below|above|[<>])\s*=?\s*"+num+r")"
    reject = r"cancel|not (?:run|performed|done)|insufficient|quantity not sufficient|wrong (?:tube|patient)|erroneous|unacceptable|rejected|unable to|invalid result|test error"
    cancelled = bool(re.search(reject,value+" "+comment))
    units = r"(?:\s*(?:ng\s*/\s*m[lL]|iu\s*/\s*m[lL]|ug\s*/\s*l))?"
    prefix = r"^(?:[_\s]*)(?:(?:alpha-?fetoprotein|afp)\s*)?(?:(?:result|level|value)\s*)?(?:is|was|of|[:=])?\s*"
    bound = re.match(prefix+cmp+units+r"(?:\b|\s|$)",comment)
    structured = bool(re.fullmatch(r"(?:"+cmp+r"|"+num+r")"+units,value))
    if cancelled:
        kind = "cancelled"
    elif numeric(r["valuenum"]):
        kind = "numeric"
    elif structured:
        kind = "value_number_or_limit"
    elif bound and not re.search("reference|range|normal|cut.?off|sensitivity|detect",comment[:bound.end()]):
        kind = "comment_leading_bound"
    else:
        kind = "unresolved"
    return [kind, int(bool(re.search(cmp,comment))), int(bool(re.match(prefix+num,comment))),
            int(bool(re.search(r"ng\s*/\s*ml",comment))), int(bool(re.search("referred|send out|see|report|performed",comment))),
            int(not bool(comment)), int(bool(re.search("reference|range|normal|cut.?off|sensitivity|detect",comment)))]


def lab_cache(stays):
    # Cache only selected columns for subjects in the index set. The cache is private.
    subjects = {p[0] for p in stays}
    with ZipFile(SOURCE) as z:
        crc = z.getinfo(LABS).CRC
    # Use the source member metadata and only hash the rebuilt small cohort file.
    cohort_key=sha256(STRICT.read_bytes()).hexdigest()[:16]
    cache=PRIVATE/f"afp_flags_rebuilt_{crc:08x}_{cohort_key}.csv.gz"
    if cache.is_file():
        return cache
    temp = cache.with_suffix(f".{os.getpid()}.part")
    with ZipFile(SOURCE) as z, z.open(LABS) as member, gzip.GzipFile(fileobj=member) as f, \
            gzip.open(temp, "wt", encoding="utf-8", newline="") as dest:
        head = next(csv.reader([f.readline().decode("utf-8-sig")]))
        selected = ["subject_id", "hadm_id", "charttime", "storetime"]
        require(head[:5] == ["labevent_id","subject_id","hadm_id","specimen_id","itemid"], "Lab schema mismatch")
        require(set(selected+["comments","value","valuenum"]) <= set(head), "Required lab fields not found")
        writer = csv.writer(dest)
        writer.writerow(selected+["kind","has_limit","leading_number","has_units","has_referral","blank","has_reference"])
        count = 0
        hits = 0
        pattern = re.compile(rb'(?m)^"?[0-9]+"?,"?[0-9]+"?,"?[0-9]*"?,"?[0-9]+"?,"?50864"?,')
        while True:
            # Bound memory when other large source tables are being streamed.
            block = f.read(512*1024)
            if not block:
                break
            block += f.readline()
            count += block.count(b"\n") + int(not block.endswith(b"\n"))
            # Only parse candidate lines. Checking the exact v2.2 record count
            # below rejects multiline CSVs instead of silently dropping records.
            pos = 0
            while True:
                pos = block.find(b"50864",pos)
                if pos < 0:
                    break
                start = block.rfind(b"\n",0,pos)+1
                pos += 5
                if not pattern.match(block,start):
                    continue
                stop = block.find(b"\n",pos)
                stop = len(block) if stop<0 else stop
                fields = next(csv.reader([block[start:stop].decode("utf-8")],strict=True))
                require(len(fields)==len(head) and fields[4]==AFP,"Invalid AFP row")
                pos = stop+1
                hits += 1
                r = dict(zip(head,fields))
                if r["subject_id"] in subjects:
                    writer.writerow([r[c] for c in selected]+classify(r))
            if count//25000000 > (count-block.count(b"\n"))//25000000:
                print("Laboratory scan",count//1000000,"million rows",flush=True)
        require(count == N_LABS and 0 < hits <= count,"Unexpected laboratory record count")
        print("Laboratory scan complete.",flush=True)
    temp.replace(cache)
    return cache


def save(filename, rows):
    with filename.open("w", encoding="utf-8", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)


def rebuild(stays):
    codes = {("9", "1550"), ("10", "C220")}
    diagnoses = {}
    count = Counter()
    with stream(SOURCE, PREFIX+"diagnoses_icd.csv.gz") as rows:
        for nd, r in enumerate(rows, 1):
            code = (r["icd_version"].strip(), r["icd_code"].strip().replace(".", "").upper())
            if code in codes:
                diagnoses[r["subject_id"],r["hadm_id"]] = code
                count[code] += 1
    require(nd==4756326 and len(diagnoses)==sum(count.values()), "Check diagnosis release")
    records = defaultdict(list)
    found = set()
    with stream(SOURCE, PREFIX+"admissions.csv.gz") as rows:
        for na, r in enumerate(rows, 1):
            p = r["subject_id"], r["hadm_id"]
            if p in diagnoses:
                require(p not in found, "Duplicate admission")
                found.add(p)
                a = datetime.fromisoformat(r["admittime"])
                b = datetime.fromisoformat(r["dischtime"])
                death = datetime.fromisoformat(r["deathtime"]) if r["deathtime"] else None
                records[p[0]].append((a,p,b,death))
    require(na==431231 and found==set(diagnoses), "Admission release mismatch")
    first = {}
    deaths = {}
    ties = 0
    for admissions in records.values():
        admissions.sort(key=lambda rec: rec[0])
        a,p,b,d = admissions[0]
        ties += int(len(admissions)>1 and admissions[1][0]==a)
        first[p] = (a,b,*diagnoses[p])
        deaths[p] = d
    require(not ties and first==stays, "Index verification failed")
    measures = [
        ("ICD diagnosis records",nd),("ICD-9 1550 records",count["9","1550"]),
        ("ICD-10 C220 records",count["10","C220"]),("Unique strict admissions",len(diagnoses)),
        ("Hospital admission records",na),("Strict admissions matched on both keys",len(found)),
        ("Unique strict patients",len(records)),("Ties for earliest admission",ties),
        ("First admissions matched on both keys",len(set(first) & set(stays))),
        ("Matched admission and discharge times",sum(first[p][:2]==stays[p][:2] for p in stays)),
        ("Matched ICD code and version",sum(first[p][2:]==stays[p][2:] for p in stays))]
    lm = {}
    for h in (24,48,72):
        lm[h] = {p for p,(a,b,*_) in stays.items() if b>a+timedelta(hours=h)
                 and (deaths[p] is None or deaths[p]>a+timedelta(hours=h))}
        measures.append((f"Alive in hospital at {h} h",len(lm[h])))
    require(lm[72] and lm[72] <= lm[48] <= lm[24] <= set(stays), "Landmark risk sets inconsistent")
    save(OUT/"cohort_verification.csv",[dict(check=k,n=v) for k,v in measures])
    return lm


def dictionary():
    candidates = []
    with stream(SOURCE, PREFIX+"d_labitems.csv.gz") as rows:
        for n, r in enumerate(rows, 1):
            if re.search("afp|feto|foeto", r["label"], re.I):
                candidates.append(dict(itemid=r["itemid"],label=r["label"],fluid=r["fluid"],
                                       category=r["category"],selected=int(r["itemid"]==AFP)))
    require(n==1622 and len(candidates)==5 and
            [(r["label"],r["fluid"]) for r in candidates if r["selected"]]==[("Alpha-Fetoprotein","Blood")],
            "AFP dictionary check failed")
    save(OUT/"afp_dictionary.csv",candidates)


def analyze(stays,lm,cache):
    by_patient = {p[0]:p for p in stays}
    selected = []
    count = Counter()
    with gzip.open(cache,"rt",encoding="utf-8",newline="") as f:
        for r in csv.DictReader(f,strict=True):
            require(r["kind"] in {"cancelled","numeric","value_number_or_limit",
                                  "comment_leading_bound","unresolved"}, "Invalid cached category")
            p = by_patient[r["subject_id"]]
            a,b,*_ = stays[p]
            if r["hadm_id"] and p[1]!=r["hadm_id"]:
                continue
            if not r["charttime"]:
                continue
            t = datetime.fromisoformat(r["charttime"])
            link = "two_keys" if r["hadm_id"] else "missing_admission_id"
            if not a<=t<=b:
                if link=="two_keys":
                    count[link,"outside_admission",r["kind"]]+=1
                continue
            window = min((t-a).days,2) if t<=a+timedelta(hours=72) else 3
            count[link,"through_72h" if window<3 else "after_72h",r["kind"]]+=1
            stored = datetime.fromisoformat(r["storetime"]) if r["storetime"] else None
            selected.append((p,link,window,r["kind"],stored))
    require(count and len(selected)==sum(n for (_,period,_),n in count.items()
                                         if period!="outside_admission"), "AFP audit totals inconsistent")
    save(OUT/"afp_record_audit.csv",[dict(linkage=k[0],period=k[1],result_category=k[2],records=v)
                                     for k,v in sorted(count.items())])
    estimates = []
    flags = {p:dict(subject_id=p[0],hadm_id=p[1],afp0=0,afp1=0,afp2=0,afp_any=0) for p in stays}
    for linkage in ("two_keys","plus_missing_admission_id"):
        for definition in ("numeric","numeric_or_reported_limit","all_rows_upper_bound"):
            available = defaultdict(set)
            released = set()
            for p,link,w,kind,stored in selected:
                if linkage=="two_keys" and link!="two_keys":
                    continue
                if definition=="numeric" and kind!="numeric":
                    continue
                if definition=="numeric_or_reported_limit" and kind not in (
                        "numeric","value_number_or_limit","comment_leading_bound"):
                    continue
                available[p].add(w)
                if w<3:
                    a,b,*_ = stays[p]
                    if stored is not None and a<=stored<=min(a+timedelta(hours=72),b):
                        released.add(p)
                    if linkage=="two_keys":
                        if definition=="numeric":
                            flags[p]["afp"+str(w)]=1
                        elif definition=="numeric_or_reported_limit":
                            flags[p]["afp_any"]=1
            for sample,patients in [("strict_index",set(stays)),("inpatient_72h",lm[72])]:
                out = dict(cohort=sample,linkage=linkage,result_definition=definition,n=len(patients))
                early = {p:available[p]&{0,1,2} for p in patients}
                stats = {f"w{i*24}_{(i+1)*24}":sum(i in early[p] for p in patients) for i in range(3)}
                stats.update(any_0_72=sum(bool(z) for z in early.values()),
                             at_least_two_windows=sum(len(z)>=2 for z in early.values()),
                             three_windows=sum(len(z)==3 for z in early.values()),
                             any_index_stay=sum(bool(available[p]) for p in patients),
                             stored_by_72h_or_discharge=len(patients & released))
                for k,v in stats.items():
                    out[k]=v
                    out[k+"_pct"]=round(100*v/len(patients),3)
                estimates.append(out)
    save(OUT/"afp_coverage.csv",estimates)
    require(flags.keys()==stays.keys() and all(d["afp_any"]>=max(d["afp0"],d["afp1"],d["afp2"]) for d in flags.values()),
            "AFP flag consistency failed")
    save(PRIVATE/"afp.csv",list(flags.values()))
    print("Coverage checks complete. Restricted flags saved privately.")


if __name__ == "__main__":
    try:
        stays = index_records()
        dictionary()
        cache = lab_cache(stays)
        landmarks = rebuild(stays)
        analyze(stays,landmarks,cache)
    except Exception as exc:
        sys.exit("Local audit stopped: " + type(exc).__name__ +
                 (": "+str(exc) if isinstance(exc,RuntimeError) else ""))
