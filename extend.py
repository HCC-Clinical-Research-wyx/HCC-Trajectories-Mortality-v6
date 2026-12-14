"""Internal coordinator for the multi-start ICD-10 audit. The main process controls paths."""
from pathlib import Path
import hashlib
import os
import sys
import subprocess
import shutil
from concurrent.futures import ThreadPoolExecutor

def launch(r,root,work,env,check,jobs):
    dest=work/"locked_search"
    dest.mkdir(parents=True,exist_ok=True)
    e=env.copy()
    e.update(SEARCH_WORK=str(dest),HCC_AUDIT="0",HCC_KEEP_PRIVATE="1",HCC_ANCHORED="0")
    for file in ("protocol.md","protocol.sha256","search.R","rank.R","audit.R"):
        shutil.copyfile(root/"multistart"/file,dest/file)
    for line in (dest/"protocol.sha256").read_text(encoding="utf-8-sig").splitlines():
        code,file=line.split()
        if hashlib.sha256((dest/file).read_bytes()).hexdigest().lower()!=code.lower():
            raise RuntimeError("Protocol or search code checksum differs")
    def rs(script,*args):
        subprocess.run([r,"--vanilla",str(script),*args],env=e,cwd=work,check=True)
    def batch(fun,values):
        with ThreadPoolExecutor(max_workers=min(3,jobs)) as pool:
            list(pool.map(fun,values))
    # Both searches fit from rebuilt measurements only. The reference file is
    # hidden during optimization, even in an author's run in verification mode.
    e["HCC_ZIP"]=str(work/"no_archive_during_search")
    print("Fitting 18 fixed-count sensitivity models",flush=True)
    batch(lambda sc:rs(root/"secondary/sensitivity.R",sc),["broad_median","strict_last","icd10_c220_median"])
    print("Fitting 60 starts per targeted marker",flush=True)
    batch(lambda worker:rs(dest/"search.R",worker),["1","2","3"])
    rs(dest/"rank.R")
    if check:
        e["HCC_ZIP"]=env["HCC_ZIP"]
        e["HCC_AUDIT"]="1"
        rs(dest/"audit.R")
    rs(root/"secondary/evaluate_18.R")

