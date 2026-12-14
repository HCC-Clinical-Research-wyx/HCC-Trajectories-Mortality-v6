"""Local SHA-256 comparison for the eICU-CRD 2.0 distribution. Python >=3.10.

Usage: python -B verify_eicu.py "PATH/TO/EICU" --output "PATH/OUTSIDE/SOURCE"
Only raw bytes of files named in SHA256SUMS.txt are read. Tables are never
decompressed. Success means agreement with the supplied local manifest. It
does not establish authenticity of the manifest or source database.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import os
import re
import stat
import sys
import tempfile

MANIFEST = "SHA256SUMS.txt"
CORE = {"patient.csv.gz", "diagnosis.csv.gz", "lab.csv.gz"}
NAMES = """customLab hospital admissionDrug nurseAssessment nurseCharting
carePlanGoal note allergy vitalPeriodic pastHistory microLab carePlanGeneral
carePlanCareProvider treatment admissionDx carePlanInfectiousDisease diagnosis
vitalAperiodic medication apachePredVar carePlanEOL lab apacheApsVar infusionDrug
respiratoryCare apachePatientResult intakeOutput physicalExam respiratoryCharting
patient nurseCare""".split()
EXPECTED = {n + ".csv.gz" for n in NAMES} | {"LICENSE.txt"}
GRAMMAR = re.compile(r"([a-fA-F0-9]{64})[ \t]+\*?([a-zA-Z0-9_.-]+)")

def regular(p):
    meta = p.lstat()
    return stat.S_ISREG(meta.st_mode) and not (
        getattr(meta, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
    )

def read_manifest(root):
    p = root / MANIFEST
    if not regular(p) or not 0 < p.stat().st_size < 1024*1024:
        raise ValueError("Invalid or missing checksum manifest.")
    raw = p.read_bytes()
    entries = {}
    for number, line in enumerate(raw.decode("utf-8-sig").splitlines(),1):
        if not line.strip():
            continue
        m = GRAMMAR.fullmatch(line.strip())
        if not m or m[2] not in EXPECTED or m[2] in entries:
            raise ValueError(f"Malformed, unsafe or duplicate entry at line {number}.")
        entries[m[2]] = m[1].lower()
    if not entries:
        raise ValueError("No eligible entries in the manifest.")
    return entries, hashlib.sha256(raw).hexdigest()

def verify_file(path):
    if not regular(path):
        return "UNSAFE", "", ""
    h = hashlib.sha256()
    n = 0
    with path.open('rb') as handle:
        start = os.fstat(handle.fileno())
        while chunk := handle.read(4*1024*1024):
            h.update(chunk)
            n += len(chunk)
        end = os.fstat(handle.fileno())
    if n != start.st_size or end.st_size != start.st_size or start.st_mtime_ns != end.st_mtime_ns:
        return "CHANGED", n, ""
    return "", n, h.hexdigest()

def write(out, name, data):
    out.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=out, delete=False, encoding="utf-8",newline="") as file:
        w = csv.DictWriter(file,fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)
    os.replace(file.name,out/name)

def verify(root,out):
    root=root.resolve(strict=True)
    out=out.resolve()
    if not root.is_dir() or out.is_relative_to(root):
        raise ValueError("Select a source directory and a separate output directory.")
    manifest,manifest_hash=read_manifest(root)
    extra = [p for p in root.iterdir() if p.name not in manifest and p.name!=MANIFEST]
    files = []
    for name,expected in sorted(manifest.items(), key=lambda item:(item[0] not in CORE, item[0])):
        try:
            status,size,observed=verify_file(root/name)
        except FileNotFoundError:
            status,size,observed="MISSING","",""
        except OSError:
            status,size,observed="UNREADABLE","",""
        status=status or ("PASS" if expected==observed else "MISMATCH")
        files.append(dict(file=name,study_table=int(name in CORE),bytes=size,
                          expected_sha256=expected,observed_sha256=observed,status=status))
    if manifest_hash!=hashlib.sha256((root/MANIFEST).read_bytes()).hexdigest():
        raise ValueError("Manifest changed while running.")
    passed=sum(r["status"]=="PASS" for r in files)
    ncore=sum(r["status"]=="PASS" and r["study_table"] for r in files)
    ok=passed==len(EXPECTED) and ncore==len(CORE)
    summary=dict(manifest_sha256=manifest_hash,manifest_records=len(manifest),
                 passed=passed,failed=len(manifest)-passed,expected_but_unlisted=len(EXPECTED-set(manifest)),
                 data_tables_matched=sum(r["status"]=="PASS" and r["file"].endswith(".csv.gz") for r in files),
                 study_tables_matched=ncore,unlisted_entries_ignored=len(extra),
                 matched_bytes=sum(r["bytes"] for r in files if r["status"]=="PASS"),
                 complete_local_manifest_match=int(ok))
    write(out,"checksums_by_file.csv",files)
    write(out,"checksums_summary.csv",[summary])
    print("SHA-256 matches: %s/%s listed, %s/3 study tables. Ignored %s unlisted directory entries." %
          (passed,len(files),ncore,len(extra)))
    return 0 if ok else 1

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    if a.output.resolve().is_relative_to(Path(__file__).resolve().parents[1]):
        p.error("Choose protected outputs outside the code tree.")
    try:
        return verify(a.directory,a.output)
    except (OSError,UnicodeError) as e:
        print("Cannot complete manifest verification (%s)." % type(e).__name__,file=sys.stderr)
        return 2
    except ValueError as e:
        print(str(e),file=sys.stderr)
        return 2

if __name__=="__main__":
    sys.exit(main())
