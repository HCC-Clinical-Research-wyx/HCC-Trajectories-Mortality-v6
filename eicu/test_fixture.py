"""Synthetic integration tests. No study records, identifiers or clinical free text are read."""
import csv
import gzip
import io
from pathlib import Path
import tempfile
from zipfile import ZipFile, ZIP_DEFLATED


def fixture(mod):
    # Artificial units 9 and 10 repeat the admissions of units 1 and 2.
    # Unit 11 has only a nonqualifying code. Preserve leading zeroes on the fake person keys.
    people=[];dx=[];lab=[]
    for i in range(1,12):
        h=i if i<=8 else i-8
        p={k:"" for k in mod.PAT}
        p.update(patientunitstayid=str(i),patienthealthsystemstayid=str(h),
            uniquepid=f"000{((h-1)%6)+1}",unitvisitnumber="2" if i>8 else "1",
            hospitaldischargestatus="Expired" if h==3 else "" if h==4 else "Alive",
            age="> 89" if h==8 else "52",hospitaldischargeyear="2014",unitdischargeoffset="4600",
            hospitaladmitoffset="-100" if i<=8 else "-5000",
            hospitaldischargeoffset="4601")
        people.append(p)
    # Deliberately put the later ICU visit first in file order.
    people.reverse()
    for j in range(32):
        d={k:"" for k in mod.RAW_REQUIRED["diagnosis"]}
        d.update(diagnosisid=str(j),patientunitstayid=str(j%10+1 if j<31 else 11),diagnosisoffset="60",
            diagnosisstring='synthetic, ""quoted""\nmultiline', diagnosispriority="Primary",
            icd9code=("C22.1, 155.2" if j==31 else ("155.0, C22.0","c220","1550")[j%3]))
        dx.append(d)
    raw_names=list(mod.MARKERS)
    # Five units with eight markers in each of three windows, then twelve repeat measurements.
    for j in range(132):
        q=j%120
        labname=raw_names[(q//3)%8]
        tm=(0,1440,2880)[q%3]+(10 if j<120 else 0)
        if q==119:
            tm=4320
        r={k:"" for k in mod.RAW_REQUIRED["lab"]}
        r.update(labid=str(j),patientunitstayid=str(q//24+1),labname=labname,
                 labresultoffset=str(tm),labresultrevisedoffset=str(tm+5),labresult="2" if j<120 else "1")
        lab.append(r)
    for i,edits in enumerate(({},{"labresultoffset":"4321"},{"labresultoffset":"-1"},
                             {"labresult":""},{"labresult":"NaN"},{"labname":"excluded"},
                             {"patientunitstayid":"9"})):
        lab.append({**lab[0],**edits,"labid":str(2000+i)})
    return {"patient":people,"diagnosis":dx,"lab":lab}


def encode(records,upper=False):
    io_out=io.StringIO(newline="")
    if upper:
        io_out.write("\ufeff")
    rows=csv.writer(io_out)
    rows.writerow([k.upper() if upper else k for k in records[0]])
    rows.writerows([list(r.values()) for r in records])
    return io_out.getvalue().encode("utf8")


def exercise(m):
    results=[]
    def ensure(ok,case):
        if not ok:
            raise m.AuditError("Synthetic fixture failed: "+case)
        results.append(dict(test=case,passed=1))
    m.BASE.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=m.BASE) as temp:
        root=Path(temp)
        data=fixture(m)
        raw=root/"plain";raw.mkdir()
        rawgz=root/"compressed";rawgz.mkdir()
        for k,r in data.items():
            (raw/(k+".csv")).write_bytes(encode(r,upper=True))
            (rawgz/(k+".csv.gz")).write_bytes(gzip.compress(encode(r)))
        paths=[raw,rawgz]
        for compressed in (False,True):
            f=root/("gz.zip" if compressed else "plain.zip")
            with ZipFile(f,"w",ZIP_DEFLATED) as z:
                for k,r in data.items():
                    payload=encode(r,upper=True)
                    z.writestr("nested/tables/"+k+(".csv.gz" if compressed else ".csv"),
                               gzip.compress(payload) if compressed else payload)
            paths.append(f)
        ensure(all(m.is_hcc(v) for v in ["155.0","C22.0","x; c220","1550|X"]) and
               not any(m.is_hcc(v) for v in ["C22.1","155.2","C2200","11550",""]),"ICD tokens")
        dx=m.dx_extract(data["diagnosis"])
        people,edges=m.patient_extract(data["patient"],dx,False)
        ensure(len(dx)==31 and edges["distinct_qualifying_icu_stays"]==10 and
               edges["repeated_icu_admissions_within_same_stay"]==2,"preserve diagnosis multiplicity and count ICU units")
        ensure(len(people)==8 and all(p["unitvisitnumber"]=="1" for p in people),"prefer lowest visit number")
        ensure(m.repeat_summary(people)["unique_people"]==6 and m.repeat_summary(people)["unknown_outcome"]==1,
               "repeated admissions and missing outcomes")
        lab,filters=m.labs_extract(data["lab"],people)
        ensure(len(lab)==132 and filters["same_measurement"]==1 and filters["missing_or_nonnumeric"]==2,
               "deduplicate labs and remove missing or nonfinite results")
        ws=m.windows(lab)
        ensure(len(ws)==120 and set([0,1440,2880,4320])<={r["labresultoffset"] for r in lab} and
               filters["outside_0_4320"]==2,"bounded time windows")
        ensure([r["count"] for r in ws if r[m.U]=="1" and r["biomarker"]=="bilirubin_total"]==[2,2,2],
               "24h and 48h cutoffs belong to the following interval")
        bytime=m.windows(lab,True)
        ensure(sum(a["first"]!=b["first"] for a,b in zip(ws,bytime))==12 and
               all(a["median"]==b["median"] for a,b in zip(ws,bytime)),"stable chronological first and last sensitivity")
        aggregates,_=m.clinical_tables(people,lab,ws)
        mock=root/"artificial_archive.zip"
        with ZipFile(mock,"w",ZIP_DEFLATED) as z:
            for table,rr in {"diagnosis":dx,"patient":people,"lab":lab,"window":ws,**aggregates}.items():
                name=m.NAMES[table]
                if name.startswith("Table_"):
                    z.writestr("data/tables/"+name+".csv",encode(rr))
                else:
                    z.writestr("data/derived/"+name+".csv.gz",gzip.compress(encode(rr)))
        for j,path in enumerate(paths):
            run=m.run(root/str(j),source=path,verify=True,archive=mock,fixture=True)
            ensure((run["diagnoses"],run["icu_units"],run["stays"],run["people"],run["labs"],run["windows"])==
                   (31,10,8,6,132,120),["CSV directory","gzip directory","ZIP of CSV","ZIP of compressed CSV"][j])
        bad=[dict(r) for r in ws]
        bad[0]["first"]+=2*m.TOL
        bad[1]["median"]=None
        bad[2]["last"]+=m.TOL/2
        a,b=m.discrepancies("window",bad,ws,"fixture")
        ensure(a["cell_errors"]==2 and not a["passes_keyed_comparison"],"numeric tolerance and missingness")
        miss,_=m.discrepancies("diagnosis",dx[:-1],dx,"fixture")
        ensure(miss["unmatched_missing"]==1 and not miss["passes_keyed_comparison"],"unmatched duplicate diagnosis")
        try:
            m.run(root/"refusal",source=raw,verify=False)
        except m.AuditError:
            ensure(True,"reject incomplete release")
        else:
            raise m.AuditError("Incomplete source was not rejected")
        subset=root/"subset"
        subset.mkdir()
        synthetic={"diagnosis":data["diagnosis"][:31],"patient":[r for r in data["patient"] if r[m.U]!="11"],
                   "lab":data["lab"]}
        for name,records in synthetic.items():
            (subset/(name+".csv.gz")).write_bytes(gzip.compress(encode(records)))
        counts={k+"_rows":v for k,v in m.FULL_SIZES.items()}
        counts.update(strict_diagnoses=31,strict_units=10,matched_patients=10,matched_labs=len(synthetic["lab"]))
        m.save(subset/"source_counts.csv",[counts])
        result=root/"partial"
        m.run(result,source=subset,verify=True,archive=mock,prefiltered=True)
        def status():
            with (result/"run_status.csv").open(encoding="utf-8") as f:
                return next(csv.DictReader(f))
        r=status()
        ensure(r["upstream_verified"]=="0" and r["prefiltered"]=="1" and r["all_keyed_comparisons_passed"]=="1",
               "prefiltered delivery never confirms full source")
        try:
            m.run(root/"wrong_mode",source=subset,verify=True,archive=mock)
        except m.AuditError:
            ensure(True,"full release mode rejects a valid subset")
        else:
            raise m.AuditError("Subset accepted as full source")
        (subset/"lab.csv.gz").write_bytes(gzip.compress(encode(list(reversed(synthetic["lab"])))))
        m.run(result,source=subset,verify=True,archive=mock,prefiltered=True)
        r=status()
        ensure(r["upstream_verified"]=="0" and r["all_keyed_comparisons_passed"]=="0" and
            r["prefiltered_excluding_order_sensitive_fields"]=="1","distinguish first-last drift from core verification")
        counts["matched_labs"]+=1
        m.save(subset/"source_counts.csv",[counts])
        try:
            m.run(root/"incorrect",source=subset,verify=True,archive=mock,prefiltered=True)
        except m.AuditError:
            ensure(True,"reject mismatched subset counts")
        else:
            raise m.AuditError("Inconsistent count manifest accepted")
    m.save(m.BASE/"synthetic_checks.csv",results)
    print("Artificial checks passed:",len(results))


