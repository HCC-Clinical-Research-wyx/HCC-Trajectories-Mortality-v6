"""Assemble the revised manuscript's four main tables from the newly computed results."""
from pathlib import Path
import csv, os, html
W=Path(os.environ["HCC_REBUILD_WORK"])
D=W/"results"
OUT=D/"manuscript"
OUT.mkdir(parents=True,exist_ok=True)
def read(p):
    with (D/p).open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def fmt(x,k=2):
    v=f'{float(x):.{k}f}'
    return v[1:] if v.startswith('-') and float(v)==0 else v
def pval(x):return '<0.001' if float(x)<.001 else fmt(x,3)
def ci(r,f):return fmt(r[f])+' ('+fmt(r["CI_low"])+', '+fmt(r["CI_high"])+')'
def save(n,rows):
    assert len(rows)
    with (OUT/(n+".csv")).open("w",encoding="utf-8-sig",newline="") as f:
        a=csv.DictWriter(f,fieldnames=list(rows[0]))
        a.writeheader()
        a.writerows(rows)
html_out=['''<!doctype html><html lang="en"><meta charset="utf-8">
<title>HCC manuscript | Recomputed estimates</title>
<style>body{max-width:1200px;margin:4% auto;padding:0 1em;color:#17374b;font:15px/1.5 Arial,sans-serif}
h1{margin-bottom:0}h2{border-top:3px solid #12688e;padding-top:.4em;font-size:1.35em}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:14px}
td,th{padding:.5em;text-align:left;border-bottom:1px solid #c4d6da}th{color:white;background:#12688e}
tbody tr:nth-child(even){background:#edf4f6}tr{break-inside:avoid}p{max-width:90ch}
@media print{@page{size:A4 landscape;margin:10mm}body{margin:0}h2{break-before:page}h2:first-of-type{break-before:auto}
td,th{font-size:10pt;padding:.31em}th{background:white;color:#123}thead{display:table-header-group}}</style>
<h1>Early biomarkers and 90-day mortality</h1><p>Reconstructed analysis of the index HCC cohort. Estimates use the current run.
For author review. Small cells need disclosure review before release.</p>''']
def render(name,title,rows,note):
    save(name,rows)
    h=html.escape
    html_out.append('<h2>'+h(title)+'</h2><table><thead><tr>'+''.join('<th>'+h(x)+'</th>' for x in rows[0])+'</tr></thead><tbody>')
    for row in rows:html_out.append('<tr>'+''.join('<td>'+h(str(x))+'</td>' for x in row.values())+'</tr>')
    html_out.append('</tbody></table><p>'+h(note)+'</p>')
base=read("baseline/Table_13_baseline_by_90d_mortality.csv")
strict=next(r for r in read("../audit/cohort/cohort_counts.csv") if r["definition"]=="strict")
total,events=int(strict["index_admissions"]),int(strict["death_90d"])
assert 0<events<total
rows=[{'Characteristic':r['variable'],'Observed':r['nonmissing_n'],'Overall':r['overall'],'Survived':r['survived_90d'],'Died':r['died_90d'],'P':pval(r['p'])} for r in base]
assert len(rows)==15
render("Table_1","Table 1. Index admissions by vital status at day 90",rows,
       f"Among {total} patients, {total-events} survived and {events} died. Cells show the median [Q1, Q3] or n (%). P values use the Wilcoxon rank-sum or Pearson chi-square test.")
labels={'meld_na':'MELD-Na','bilirubin_total':'Total bilirubin','inr':'INR','creatinine':'Creatinine',
        'sodium':'Sodium','wbc':'WBC','platelet':'Platelets'}
def key(r):return (r['marker'],r['term'].replace('trajectory_class',''))
def indexed(rows,k=key):
    m={k(r):r for r in rows}
    assert len(m)==len(rows)
    return m
or_rows=indexed(read('../lcmm/results/independent_class_contrasts.csv'))
g=indexed(read('../lcmm/results/independent_global_tests.csv'),lambda r:r['marker'])
hr=indexed(read('survival/Table_05_trajectory_cox_models.csv'))
time=indexed([r for r in read('revision/time/adjusted_rmst.csv') if r['specification']=='clinical'],lambda r:(r['marker'],r['class']))
assert len(or_rows)==12 and or_rows.keys()==hr.keys()==time.keys()
rows=[]
for k,b in sorted(or_rows.items(),key=lambda t:(list(labels).index(t[0][0]),int(t[0][1]))):
    m,c=k
    a=time[k]
    assert b['n']==a['n']==hr[k]['n'] and b['events']==a['events']==hr[k]['events']
    rows.append({'Marker':labels[m],'Class vs 1':c,'N / deaths':b['n']+' / '+b['events'],
                 'Adjusted OR (95% CI)':ci(b,'OR'),'Raw P':pval(b['raw_p']),'Global q':pval(g[m]['q_BH']),
                 'Adjusted HR (95% CI)':ci(hr[k],'HR'),
                 'Adjusted RMST difference, days (95% CI)':f"{fmt(a['difference_days'])} ({fmt(a['ci_low'])}, {fmt(a['ci_high'])})"})
render("Table_2","Table 2. Trajectory class and mortality from hour 72 through day 90",rows,
       "Each biomarker has a separate risk set. Class 1 has the lowest overall mean. Global q values use seven likelihood-ratio tests. Cox hazard ratios are descriptive given departures from proportional hazards. Adjusted restricted mean survival time (RMST) uses 87 days after the landmark and HC3 standard errors.")
models={'benchmark_meld_na':'Benchmark','current_meld_na_wbc':'Current','dynamic_change':'Two-window','clinical_dynamic':'Extended'}
pred=[r for r in read('prediction/landmark_performance.csv') if r['scenario']=='strict_median']
rows=[]
for r in sorted(pred,key=lambda r:(int(r['landmark_h']),list(models).index(r['model']))):
    a=lambda col:fmt(r[col],3)
    rows.append({'Time':r['landmark_h']+' h','Model':models[r['model']],'N':r['n'],'Deaths':r['events'],
        'Apparent AUC (95% CI)':a("auc_apparent")+' ('+a("auc_ci_low")+', '+a("auc_ci_high")+')',
        'Corrected AUC':a('auc_optimism_corrected'),'Corrected Brier score':a('brier_optimism_corrected'),
        'Corrected intercept / slope':fmt(r['calibration_intercept_optimism_corrected'])+' / '+fmt(r['calibration_slope_optimism_corrected'])})
assert len(rows)==11
render("Table_3","Table 3. Prediction of mortality by day 90 at each inpatient landmark",rows,
       "The four models use MELD-Na, current MELD-Na and WBC, both windows, and the available marker history plus clinical predictors, respectively. The 24-hour extended model uses current markers only in addition to clinical predictors. Bootstrap correction uses a new reproducible random stream. Use the accompanying likelihood-ratio tests for nested comparisons.")

effects=read('../evaluation/sensitivity_effects.csv')
scs={'broad_median':'Broader cohort, median','icd10_c220_median':'ICD-10 C22.0, median','strict_last':'Strict cohort, last value'}
targets=['bilirubin_total','creatinine','inr','sodium']
def contrast(s,r):
    return {'Analysis':s,'Marker':labels[r['marker']],'Class contrast':key(r)[1]+' vs 1',
            'Adjusted OR (95% CI)':ci(r,'OR'),'Raw P':pval(r['p'])}
def select(rule):
    rows=[]
    for sc,title in scs.items():
        for m in targets:
            subset=[r for r in effects if r['rule']==rule and r['scenario']==sc and r['marker']==m]
            rows.extend(contrast(title,r) for r in subset)
    for r in read('survival/Table_09_trajectory_ipw_sensitivity.csv'):
        if r['marker'] in targets: rows.append(contrast('Strict cohort, IPW',r))
    return rows
replay='historical_match' if any(r['rule']=='historical_match' for r in effects) else 'posthoc_replay'
old=select(replay)
render("Table_4_replay","Table 4. Selected contrasts using the historical sensitivity solutions",old,
       "This retrospective replay uses starting values chosen after comparison with the archived fits. Treat it as an audit of the historical table. Only solutions meeting the class-size, convergence and classification criteria are shown. IPW denotes inverse probability weighting.")
render("Table_4_locked","Table 4 companion. Selected contrasts under the outcome-blind ranking rule",select("locked_update"),
       "The ranking rule was fixed for the reconstruction after discrepancies had been identified. Full results, eligibility flags, sparse fits and alternative starts are in evaluation/. Missing contrasts did not pass the screen. The two tables do not constitute independent replications.")
(OUT/'main_tables.html').write_text('\n'.join(html_out)+'\n</html>\n',encoding='utf-8')
# Summarize the five flow stages directly from denominator tables.
co=read('../audit/cohort/cohort_counts.csv')
flow=read('revision/flow/landmark_counts.csv')
tr=read('revision/flow/trajectory_counts.csv')
e=next(r for r in read('../eicu_v2/from_source/feasibility.csv') if r['hour']=='48' and r['model']=='history')
summary=[dict(stage='index_'+r['definition'],n=r['index_admissions'],events=r['death_90d'],detail='First qualifying admission in this definition') for r in co]
summary.append(dict(stage='trajectory_landmark72',n='',events='',detail=', '.join(labels[r['marker']]+' n='+r['n'] for r in tr)))
r=next(r for r in flow if r['landmark_h']=='48')
summary.append(dict(stage='landmark48_complete_case',n=r['n'],events=r['death_90d'],detail="48-hour complete-case model"))
summary.append(dict(stage='eicu_exploratory_dynamic',n=e['stays'],events=e['observed_deaths'],detail='Hospital mortality, two windows'))
save('Table_13_cohort_flow_counts',summary)
print("Manuscript tables rebuilt. Historical sensitivity rows:",len(old))

