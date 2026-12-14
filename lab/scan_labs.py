"""Stream MIMIC-IV 2.2 lab rows for exactly the two index cohorts.
No internet access. All patient-level output is restricted to the private work root.
"""
import csv
from datetime import datetime, timedelta
from collections import Counter, defaultdict
import gzip
import hashlib
import io
import math
import os
from pathlib import Path
import sys
from zipfile import ZipFile

SOURCE = Path(os.getenv("MIMIC_ZIP", "mimic-iv-2.2.zip"))
ARCHIVE = Path(os.getenv("HCC_ZIP", "trusted_study_archive.zip"))
ROOT = Path(os.getenv("HCC_REBUILD_WORK", "private_work")).resolve()
COHORT = Path(os.getenv("HCC_COHORT", ROOT / "cohort" / "cohort_hcc_dynamic.csv.gz"))
PRIVATE = ROOT / "lab"
HERE = Path(os.getenv("HCC_LAB_SUMMARY", str(ROOT/"audit"/"lab")))
PREFIX = "mimic-iv-2.2/hosp/"
LAB_MEMBER = PREFIX + "labevents.csv.gz"
EVENT_COLUMNS = "subject_id hadm_id itemid charttime valuenum valueuom".split()
MARKERS = {
    "bilirubin_total": ("Bilirubin, Total", "50885 53089", 0.05, 100.0),
    "inr": ("INR(PT)", "51237 51675", 0.5, 20.0),
    "creatinine": ("Creatinine", "50912 52546", 0.1, 30.0),
    "sodium": ("Sodium", "50983 52623", 90.0, 200.0),
    "wbc": ("White Blood Cells", "51300 51301 51755 51756", 0.1, 500.0),
    "platelet": ("Platelet Count", "51265 51704", 1.0, 2000.0),
    "lactate": ("Lactate", "50813 52442 53154", 0.1, 40.0),
    "albumin": ("Albumin", "50862 53085", 0.5, 7.0),
}
ITEMS = {i:m for m,(_,ids,_,_) in MARKERS.items() for i in ids.split()}


class ValidationError(Exception):
    pass


def require(ok, message):
    if not ok:
        raise ValidationError(message)


def load_zip(path, member):
    with ZipFile(path) as z, z.open(member) as file, gzip.GzipFile(fileobj=file) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8-sig", newline="") as text:
            return list(csv.DictReader(text, strict=True))


def archived(name):
    return load_zip(ARCHIVE, "data/derived/" + name + ".csv.gz")


def read_private(file):
    with gzip.open(file, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, strict=True))


def index_rows(cohort):
    result = {}
    for r in cohort:
        p = (r["subject_id"], r["hadm_id"])
        require(p not in result and all(k.isdigit() for k in p), "Bad or duplicated cohort key")
        result[p] = (datetime.fromisoformat(r["admittime"]), datetime.fromisoformat(r["dischtime"]))
    require(len(result)==len(set(h for s,h in result))==1078, "Unexpected union size")
    return result


def check_dict():
    dictionary = load_zip(SOURCE, PREFIX+"d_labitems.csv.gz")
    require(len(dictionary)==1622,"Unexpected v2.2 dictionary size")
    relevant = [r for r in dictionary if r["itemid"] in ITEMS]
    require(len(relevant)==len(ITEMS) and {r["itemid"] for r in relevant}==set(ITEMS), "Item key mismatch")
    for r in relevant:
        label = "WBC Count" if r["itemid"]=="51300" else MARKERS[ITEMS[r["itemid"]]][0]
        require((r["label"], r["fluid"])==(label,"Blood"),"Laboratory label or fluid mismatch")
    return relevant


def scan(cohort, refresh=False):
    require(all(not p.resolve().is_relative_to(Path(__file__).resolve().parents[1])
                for p in (PRIVATE,HERE)), "Choose protected outputs outside the code tree.")
    check_dict()
    index = index_rows(cohort)
    # Fingerprint the source member, all target keys and the extraction specification.
    # The intermediate contains no unlinked or nonspecific patient records.
    with ZipFile(SOURCE) as z:
        info = z.getinfo(LAB_MEMBER)
    spec = ("v1",info.CRC, info.file_size, sorted(index), sorted(ITEMS))
    suffix = hashlib.sha256(repr(spec).encode()).hexdigest()[:16]
    PRIVATE.mkdir(parents=True, exist_ok=True)
    target = PRIVATE / ("lab_candidates_"+suffix+".csv.gz")
    if target.is_file() and not refresh:
        print("Using cohort-specific checked source cache.", flush=True)
        return target
    pairs = {(s.encode(),h.encode()) for s,h in index}
    temp = target.with_suffix(".part."+str(os.getpid()))
    count = 0
    n_matches = 0
    with ZipFile(SOURCE) as z, z.open(LAB_MEMBER) as member, gzip.GzipFile(fileobj=member) as raw, \
            gzip.open(temp, "wt", encoding="utf8", newline="") as dest:
        header = next(csv.reader([raw.readline().decode("utf-8-sig")]))
        require(header[:5]==["labevent_id","subject_id","hadm_id","specimen_id","itemid"] and
                set(EVENT_COLUMNS + ["order_provider_id"])<=set(header), "Unexpected laboratory schema")
        writer = csv.writer(dest)
        writer.writerow(EVENT_COLUMNS)
        src = iter(raw)
        for line in src:
            count += 1
            if count % 25000000==0:
                print("Source laboratory rows checked", count, flush=True)
            # Quote parity is applied before prefix filtering. Escaped double quotes are
            # pairs. Join multiline fields so one logical record is always counted once.
            if b'"' in line and line.count(b'"')%2:
                buf = [line]
                for part in src:
                    buf.append(part)
                    if part.count(b'"')%2:
                        break
                else:
                    raise ValidationError("Unterminated CSV record")
                line = b"".join(buf)
            fields = line.split(b",",3)
            if len(fields)!=4 or (fields[1].strip(b'"'),fields[2].strip(b'"')) not in pairs:
                continue
            vals = next(csv.reader(io.StringIO(line.decode("utf-8"),newline=""),strict=True))
            require(len(vals)==len(header), "Invalid target CSV record")
            if vals[4] in ITEMS:
                row = dict(zip(header,vals))
                writer.writerow([row[c] for c in EVENT_COLUMNS])
                n_matches += 1
    require(count==118171367 and n_matches>0, "Unexpected v2.2 laboratory count")
    temp.replace(target)
    print("Verified source rows",count,"linked target-item records",n_matches,flush=True)
    return target


if __name__=="__main__":
    try:
        cohort = archived("cohort_hcc_dynamic") if "--archived-keys" in sys.argv else read_private(COHORT)
        scan(cohort,refresh="--refresh" in sys.argv)
    except ValidationError as exc:
        sys.exit(str(exc))
    except Exception as exc:
        sys.exit("Source extraction stopped: "+type(exc).__name__)
