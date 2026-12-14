"""Shared locations for the private MIMIC-IV linkage extension."""
import csv
import gzip
import os
from pathlib import Path

if not os.environ.get("HCC_REBUILD_WORK") or not os.environ.get("MIMIC_ZIP"):
    raise SystemExit("Supply HCC_REBUILD_WORK and MIMIC_ZIP.")
WORK = Path(os.environ["HCC_REBUILD_WORK"]).resolve()
SOURCE = Path(os.environ["MIMIC_ZIP"]).resolve()
STRICT = WORK/"lab"/"analytic_strict_hcc_dynamic_features.csv.gz"
EXTRA = WORK/"extra"
PRIVATE = EXTRA/"private"
SUMMARY = EXTRA/"summary"


def prepare(section):
    if EXTRA.resolve().is_relative_to(Path(__file__).resolve().parents[1]):
        raise RuntimeError("Use a workspace separate from this code directory.")
    if not STRICT.is_file() or not SOURCE.is_file():
        raise RuntimeError("Check the MIMIC ZIP and rebuilt strict laboratory table.")
    if not __debug__:
        raise RuntimeError("Run without -O to retain audit assertions.")
    PRIVATE.mkdir(parents=True,exist_ok=True,mode=0o700)
    out=SUMMARY/section
    out.mkdir(parents=True,exist_ok=True)
    return out


def strict_rows():
    subjects,stays=set(),set()
    with gzip.open(STRICT,"rt",encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f,strict=True):
            s,h=r["subject_id"],r["hadm_id"]
            if (s in subjects or h in stays or not s.isdigit() or not h.isdigit()
                    or r["strict_hcc"].lower() not in {"true","1"}):
                raise RuntimeError("Invalid strict cohort.")
            subjects.add(s)
            stays.add(h)
            yield r
    if len(subjects)!=997:
        raise RuntimeError("Wrong strict-cohort size.")
