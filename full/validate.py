"""End-of-run integrity checks. No subject-level information is written."""
import csv, io, gzip, math, os, zipfile
from pathlib import Path
w=Path(os.environ["HCC_REBUILD_WORK"])
d=w/"results"
out=d/"checks"
out.mkdir(exist_ok=True,parents=True)
results=[]
def check(test,observed,expected):
    results.append(dict(test=test,observed=observed,expected=expected,passed=observed==expected))
def read(name):
    with (d/name).open("r",encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def write(name,rows):
    with (out/(name+".csv")).open("w",encoding="utf-8",newline="") as f:
        a=csv.DictWriter(f,fieldnames=list(rows[0]))
        a.writeheader()
        a.writerows(rows)
def indexed(rows,fields):
    ix={tuple(r[f] for f in fields):r for r in rows}
    if len(ix)!=len(rows):raise ValueError("Duplicate comparison keys")
    return ix
def istrue(v):return str(v).lower() in {"true","1"}
def count(name,n):
    rows=read(name+".csv")
    check(name+" rows",len(rows),n)
    return rows
land=count("revision/flow/landmark_counts",3)
# Compare separate implementations by label. Clinical counts stay inside this run.
def by_hour(rows):
    out={int(a["landmark_h"]):a for a in rows}
    if len(out)!=len(rows) or set(out)!={24,48,72}:
        raise ValueError("Missing or duplicate landmark")
    return out

flow=by_hour(land)
clinical=by_hour([r for r in read("../audit/cohort/landmark_counts.csv") if r["cohort"]=="strict"])
lab=by_hour([r for r in read("../audit/lab/landmark_counts.csv") if r["cohort"]=="strict_hcc"])
flow_vars=("admissions","inpatient_death","postdischarge_known_death","postdischarge_ambiguous",
           "discharged_alive","inpatient_alive","inpatient_events")
check("Cohort versus landmark partition",all(
      all(int(flow[h][k])==int(clinical[h][k]) for k in flow_vars)
      and sum(int(flow[h][k]) for k in flow_vars[1:6])==int(flow[h]["admissions"])
      for h in flow),True)
check("Laboratory eligibility versus complete-case flow",all(
      int(flow[h]["inpatient_alive"])==int(lab[h]["inpatient_n"])
      and int(flow[h]["n"])==int(lab[h]["complete_n"])
      and int(flow[h]["death_90d"])==int(lab[h]["deaths"])
      and int(flow[h]["n"])+int(flow[h]["missing_previous"])+int(flow[h]["missing_current"])==int(flow[h]["inpatient_alive"])
      for h in flow),True)
precision=read("revision/traj/early_death_precision.csv")
assert len(precision)==1
pt=precision[0]
components=("timestamp_deaths","date_only_certain","date_only_uncertain")
check("Early mortality timing, including date-only uncertainty",
      sum(int(pt[k]) for k in components)==int(pt["midnight_convention"]) and
      all(int(pt[k])==int(flow[24][v]) for k,v in zip(components,flow_vars[1:4])),True)
q=count("../lcmm/results/independent_quality",28)
sel={r["marker"]:int(r["k"]) for r in q if istrue(r["selected"])}
check("Selected primary solutions",sel,dict(meld_na=3,bilirubin_total=3,inr=2,creatinine=2,sodium=2,wbc=3,platelet=4))
n_class=count("revision/traj/trajectory_classes",19)
check("Modal assignments",sum(int(x["n"]) for x in n_class),3509)
count("revision/traj/Table_03_trajectory_observed_means",57)
count("revision/traj/trajectory_global",28)
count("revision/traj/trajectory_contrasts",48)
pseudo=count("revision/traj/pseudoclass_global",21)
check("Draws per marker",sorted({int(r["draws"]) for r in pseudo}),[500])
count("revision/time/adjusted_rmst",60)
for t,n in [("05_trajectory_cox_models",12),("09_trajectory_ipw_sensitivity",12),
            ("12_trajectory_interaction_tests",24),("12_trajectory_subgroup_effects",48)]:
    count("survival/Table_"+t,n)
pred=count("prediction/landmark_performance",21)
primary=[r for r in pred if r['scenario']=='strict_median']
check("Model denominators versus landmark flow",
      len(primary)==11 and {int(r['landmark_h']) for r in primary}==set(flow) and
      all(int(r['n'])==int(flow[int(r['landmark_h'])]['n']) and
          int(r['events'])==int(flow[int(r['landmark_h'])]['death_90d']) for r in primary),True)
check("Primary and sensitivity bootstrap attempts",sum(int(x['bootstrap_attempts']) for x in pred),16000)
check("Bootstrap completion above 99% per model",all(float(x["bootstrap_success"])>.99*int(x["bootstrap_attempts"]) for x in pred),True)
count("prediction/landmark_comparisons",12)
count("prediction/landmark_coefficients",100)
mi=count("revision/pred/mi48_rubin_delta_auc",1)[0]
check("Imputation n, deaths, m, paired resamples",tuple(int(mi[x]) for x in ["n","events","imputations","bootstrap_replicates_per_imputation"]),(int(flow[48]["inpatient_alive"]),int(flow[48]["inpatient_events"]),20,1000))
check("Positive Rubin total variance",float(mi["total_variance"])>0,True)
count("revision/pred/mi48_pooled_D1",1)
count("revision/pred/extended_sample_size",15)
count("revision/pred/extended_bootstrap_validation",21)
e=count("eicu/transfer_counts",3)
# Independently tabulated transfer denominators, with missing outcomes kept distinct.
possible=indexed(read("../eicu_v2/from_source/feasibility.csv"),["hour","model"])
def transfer_matches(row):
    k=(row["landmark_h"], "history" if row["model"]=="dynamic" else row["model"])
    if k not in possible:return False
    f=possible[k]
    fields=[("stays","stays"),("patients","people"),("outcomes_known","known_status_n"),
            ("outcomes_unknown","unknown_status"),("deaths_observed","observed_deaths")]
    return (all(int(row[a])==int(f[b]) for a,b in fields) and
            int(row["outcomes_known"])+int(row["outcomes_unknown"])==int(row["stays"]) and
            0<=int(row["deaths_observed"])<=int(row["outcomes_known"]) and
            int(row["patients"])<=int(row["stays"]))
check("eICU transfer definitions",set(indexed(e,["landmark_h","model"]))==
      {("24","current"),("48","current"),("48","dynamic")},True)
check("eICU transfer outcomes versus independent feasibility",all(transfer_matches(a) for a in e),True)
check("eICU source verification",read("../eicu_workflow_status.csv")[0]["completed"],"1")
check("eICU release checksums requested",read("../eicu_workflow_status.csv")[0]["manifest_checked"],"1")
fits=count("../evaluation/sensitivity_fits",54)
effects=read("../evaluation/sensitivity_effects.csv")
count("../locked_search/summary/starts",180)
check("Sensitivity fit counts by analysis rule",sorted(sum(a["rule"]==k for a in fits) for k in set(a["rule"] for a in fits)),[18]*3)
exp=read("clinical/summary/exposure_denominators.csv")
raw=read("../extra/summary/exposure_denominators.csv")
common=["population","indicator"]
x,y=[indexed(z,common) for z in (exp,raw)]
check("Agreement with clinical source counts",bool(x) and bool(y) and set(y)<=set(x) and
      all(x[k]["count"]==v["count"] and x[k]["denominator"]==v["denominator"] for k,v in y.items()),True)
for f in ["renal_sensitivity","liver_sensitivity","first_value_treatment","liver_draws_global","liver_draws_contrasts"]:
    check(f+" nonempty",len(read("clinical/summary/"+f+".csv"))>0,True)
for f,n in [("Table_1",15),("Table_2",12),("Table_3",11)]:count("manuscript/"+f,n)
for f in ["Table_4_replay","Table_4_locked"]:check(f+" available",len(read("manuscript/"+f+".csv"))>0,True)
for stem in ["Figure_"+s+"_" for s in ("1","2","3","4","5","S1","S2","S3","S4")]+["Additional_adjusted_RMST","Additional_treatment"]:
    for ext,signature in [("png",b"\x89PNG"),("pdf",b"%PDF")]:
        paths=list((w/"figures").glob(stem+"*."+ext))
        ok=len(paths)==1 and paths[0].stat().st_size>2000
        if ok:
            with paths[0].open('rb') as f:ok=f.read(4)==signature
        check(stem+" "+ext,ok,True)


# Optional aggregate agreement report. Archived values never select the independent fit.
if os.environ.get("HCC_AUDIT","0")=="1":
    with zipfile.ZipFile(os.environ["HCC_ZIP"]) as z:
        def source(table):
            b=z.read("data/tables/Table_"+table+".csv")
            return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig").replace("\r",""))))
        old=source("03_trajectory_model_comparison")
        cold=indexed(old,["marker","classes"])
        candidates=[]
        for r in q:
            ref=cold[(r["marker"],r["k"])]
            delta=float(r["BIC"])-float(ref["BIC"])
            candidates.append(dict(marker=r["marker"],k=r["k"],selected=r["selected"],
                BIC_new=r["BIC"],BIC_old=ref["BIC"],delta_BIC=delta,
                same_convergence=r["convergence"]==ref["convergence"],within_0_001=abs(delta)<.001))
        write("candidate_comparison",candidates)
        check("Selected BIC differences below 0.001",all(r["within_0_001"] for r in candidates if istrue(r["selected"])),True)
        with gzip.open(w/"lcmm/private/trajectory_class_assignments_accepted.csv.gz","rt",encoding="utf-8-sig") as f:
            fresh=indexed(list(csv.DictReader(f)),["marker","hadm_id"])
        with z.open("data/derived/trajectory_class_assignments_accepted.csv.gz") as data:
            with gzip.open(data,"rt",encoding="utf-8-sig") as f: original=indexed(list(csv.DictReader(f)),["marker","hadm_id"])
        check("Same patient-marker keys",fresh.keys()==original.keys(),True)
        check("Matched modal class count",sum(v["trajectory_class"]==original[k]["trajectory_class"] for k,v in fresh.items()),3509)
        def compare(tag,cur,ref,keys,fields):
            a,b=[indexed(t,keys) for t in [cur,ref]]
            check(tag+" keys",a.keys()==b.keys(),True)
            for field in fields:
                err=max(abs(float(row[field])-float(b[k][field])) for k,row in a.items())
                check(tag+" "+field+" errors <1e-6",err<1e-6,True)
                deltas.append(dict(table=tag,field=field,n=len(a),absolute_maximum=err))
        deltas=[]
        compare("Main trajectory",read("../lcmm/results/independent_class_contrasts.csv"),
                source("03_trajectory_mortality_associations"),["marker","term"],["OR","CI_low","CI_high"])
        compare("MI coefficients",read("revision/pred/Table_09_mi_landmark48_pooled_coefficients.csv"),
                source("09_mi_landmark48_pooled_coefficients"),["model","term"],["estimate","se","OR","CI_low","CI_high","p"])
        compare("MI scores",read("revision/pred/Table_09_mi_landmark48_per_imputation.csv"),
                source("09_mi_landmark48_per_imputation"),["imputation"],["n","events","auc_current","auc_dynamic","delta_auc","likelihood_ratio_p"])
        hist=indexed(source("07_trajectory_sensitivity_quality"),["scenario","marker"])
        rows=[]
        for r in fits:
            ref=hist[(r["scenario"],r["marker"])]
            delta=float(r["BIC"])-float(ref["BIC"])
            same=abs(delta)<.001 and r['conv']==ref['convergence'] and r["n"]==ref["n"] and istrue(r["eligible"])==istrue(ref['passes_quality'])
            rows.append(dict(rule=r['rule'],scenario=r['scenario'],marker=r['marker'],new_BIC=r['BIC'],
                             old_BIC=ref['BIC'],delta_BIC=delta,same_n_convergence_BIC_eligibility=same))
        write("sensitivity_comparison",rows)
        replay=[r for r in effects if r["rule"] in ("historical_match","posthoc_replay")]
        if sum(r["same_n_convergence_BIC_eligibility"] for r in rows if r["rule"] in ("historical_match","posthoc_replay"))==18:
            compare("Post hoc sensitivity",replay,source("07_trajectory_sensitivity_associations"),
                    ["scenario","marker","term"],["OR","CI_low","CI_high","p"])
        write("numeric_deltas",deltas)
write("workflow_checks",results)
failed=[r["test"] for r in results if not r["passed"]]
print("Workflow checks:",len(results)-len(failed),"of",len(results),"passed.")
if failed:raise SystemExit("Failed checks: "+", ".join(failed))


