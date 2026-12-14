"""Independent local cross-check of eICU v2.0 HCC case selection and diagnosis timing.
Only summary rows are written. All record linkage is performed in memory.
Requires Python >=3.10 and authorized local CSV.gz files.
"""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import gzip,io,csv,re,hashlib,sys,os
from pathlib import Path
from zipfile import ZipFile

U='patientunitstayid'
H='patienthealthsystemstayid'
P='uniquepid'
DX_KEYS=(U,'diagnosisstring','icd9code','diagnosispriority')
TARGET=frozenset(['155.0','1550','C22.0','C220'])
WORDS=re.compile(r'\b(?:hepatocellular[\s_-]+(?:carcinoma|ca|cancer)|hepatoma)\b',re.I)

def check(ok,reason):
    if not ok: raise RuntimeError(reason)

def table(filename):
    with gzip.open(filename,'rt',encoding='utf-8-sig',newline='') as t:
        reader=csv.DictReader(t,strict=True)
        reader.fieldnames=[k.lower().strip() for k in reader.fieldnames]
        yield from reader

def load_archive(path,name):
    with ZipFile(path) as archive:
        data=archive.read(name)
        if name.endswith('.gz'):data=gzip.decompress(data)
        return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig').replace('\r','')),strict=True))

def dump(dest,key,rows):
    check(bool(rows),'Empty aggregate table')
    dest.mkdir(parents=True,exist_ok=True)
    with (dest/(key+'.csv')).open('w',encoding='utf-8',newline='') as t:
        w=csv.DictWriter(t,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def unlock(src):
    manifest=src/'SHA256SUMS.txt'
    sums={}
    if manifest.is_file():
        for row in manifest.read_text(encoding='utf-8-sig').splitlines():
            col=row.strip().split(None,1)
            if len(col)==2:sums[Path(col[1].lstrip('*')).name.lower()]=col[0].lower()
    data=[]
    for key in ['diagnosis','patient']:
        x=src/(key+'.csv.gz')
        sha=hashlib.sha256()
        with x.open('rb') as f:
            for b in iter(lambda:f.read(2**20),b''):sha.update(b)
        target=sums.get(x.name)
        if target:check(target==sha.hexdigest(),'Digest differs from local manifest')
        data.append(dict(table=key,bytes=x.stat().st_size,sha256=sha.hexdigest(),local_manifest_checked=int(bool(target))))
    return data

def keyed(lst,key):
    out=defaultdict(list)
    for r in lst:out[r[key]].append(r)
    return out

def by_visit(p):return int(p['unitvisitnumber']),int(p[U])
def by_elapsed(p):return -int(p['hospitaladmitoffset']),int(p[U])
def select(groups,fun):
    return {h:min(g,key=fun) for h,g in groups.items()}

def ids(g):return {r[U] for r in g.values()}

def status(p):return p['hospitaldischargestatus'].strip().lower()
def known(p):return status(p) in ('alive','expired')
def count_cases(g):
    cases=list(g.values())
    return dict(stays=len(cases),persons=len(set(r[P] for r in cases)),known_outcome=sum(known(p) for p in cases),
                known_deaths=sum(status(p)=='expired' for p in cases),unknown=sum(not known(p) for p in cases))
def main(src,archive,dest,window_file=None):
    files=unlock(src)
    diagnosis=[]
    words=set()
    matched_code=set()
    n_diag=0
    split=re.compile(r'[,;|\s]+')
    for d in table(src/'diagnosis.csv.gz'):
        n_diag+=1
        words_match=bool(WORDS.search(d['diagnosisstring']))
        if words_match:words.add(d[U])
        tokens=set(split.split(d['icd9code'].strip().upper()))
        if tokens & TARGET:
            diagnosis.append(d)
            matched_code.add(d[U])
    check(n_diag==2710672,'Unexpected eICU v2.0 diagnosis record count')
    dx=keyed(diagnosis,U)
    check(len({r['diagnosisid'] for r in diagnosis})==len(diagnosis),'Duplicate diagnosis keys')
    targets=set(dx)
    units={}
    n_patient=0
    for p in table(src/'patient.csv.gz'):
        n_patient+=1
        if p[U] in targets:
            check(p[U] not in units,'Duplicate patient unit')
            units[p[U]]=p
    check(n_patient==200859 and set(units)==targets,'Release or case unit key mismatch')
    candidate=keyed(list(units.values()),H)
    check('' not in candidate and all(x[P] for x in units.values()),'Missing patient or stay identifier')
    allunits=[x for x in table(src/'patient.csv.gz') if x[H] in candidate]
    stay=keyed(allunits,H)
    check(all(len({x[P] for x in group})==1 for group in stay.values()),'More than one person per hospital visit')
    check(len({x[U] for x in allunits})==len(allunits),'Duplicate hospital unit')
    hospital_first=select(stay,by_visit)
    episode=select(candidate,by_visit)
    by_time=select(candidate,by_elapsed)
    kept=ids(episode)
    lost=targets-kept
    selected=list(episode.values())
    by_person=keyed(selected,P)
    repeats=[g for g in by_person.values() if len(g)>1]
    cnt=Counter(map(len,candidate.values()))
    year_repeat=sum(len(set(p['hospitaldischargeyear'] for p in g))==1 for g in repeats)
    earliest={u:min(int(d['diagnosisoffset']) for d in rows) for u,rows in dx.items()}
    def dx_before(p):
        # Relative to the chosen unit's admission, compare the earliest diagnosis
        # from any unit during that same hospitalization. Earlier ICU admissions
        # can precede the selected ICU. Only diagnosis events are in scope.
        return min(earliest[x[U]]-int(x['hospitaladmitoffset'])+int(p['hospitaladmitoffset']) for x in candidate[p[H]])
    def tie_count(groups,fn):
        return sum(sum(fn(r)[0]==min(fn(v)[0] for v in g) for r in g)>1 for g in groups.values())
    repeated_units=[g for g in candidate.values() if len(g)>1]
    def count(key,val):return {'metric':key,'value':val}
    counts=[
      count('diagnosis_table_rows',n_diag),count('patient_table_rows',n_patient),
      count('qualifying_diagnosis_records',len(diagnosis)),count('distinct_units_with_code',len(targets)),
      count('qualifying_diagnosis_id_duplicates',len(diagnosis)-len({d['diagnosisid'] for d in diagnosis})),
      count('extra_diagnosis_rows_beyond_one_per_unit',len(diagnosis)-len(targets)),
      count('distinct_units_with_dx_string_synonym',len(words)),
      count('potential_text_only_units',len(words-targets)),count('code_without_synonym_units',len(targets-words)),
      count('units_linked_to_candidate_hospital_stays_all_diagnoses',len(allunits)),
      count('admissions_with_multiple_hcc_units',len(repeated_units)),
      count('extra_qualifying_units_not_selected',len(lost)),
      count('retained_qualifying_hospital_stays',len(episode)),
      count('qualifying_units_without_patient_row',len(targets-set(units))),
      count('extra_units_same_admission_as_selected',sum(units[u][H] in episode for u in lost)),
      count('extra_units_higher_visit_number',sum(by_visit(units[u])[0]>by_visit(episode[units[u][H]])[0] for u in lost)),
      count('tied_minimum_visit_numbers',tie_count(candidate,by_visit)),
      count('tied_earliest_admission_time',tie_count(candidate,by_elapsed)),
      count('different_first_qualifying_by_elapsed_time',len(kept-ids(by_time))),
      count('different_first_icu_any_reason',len(kept-ids(hospital_first))),
      count('selected_visit_number_greater_than_one',sum(by_visit(p)[0]>1 for p in selected)),
      count('first_icu_not_HCC_coded',len(ids(hospital_first)-targets)),
      count('unique_people',len(by_person)),count('people_with_more_than_one_admission',len(repeats)),
      count('repeat_people_same_discharge_year',year_repeat),
      count('hospital_death_observed',sum(status(p)=='expired' for p in selected)),
      count('hospital_alive_observed',sum(status(p)=='alive' for p in selected)),
      count('hospital_status_missing',sum(not known(p) for p in selected)),
      count('missing_status_resolved_by_other_ICU_same_hospital_stay',sum((not known(p)) and any(known(x) for x in stay[p[H]]) for p in selected)),
      count('hospital_status_conflict_across_known_units',sum(len({status(p) for p in g if known(p)})>1 for g in stay.values())),
      count('selected_first_code_before_icu_admission',sum(earliest[p[U]]<0 for p in selected)),
      count('selected_first_code_after_icu_discharge',sum(earliest[p[U]]>int(p['unitdischargeoffset']) for p in selected)),
      count('selected_first_code_after_hospital_discharge',sum(earliest[p[U]]>int(p['hospitaldischargeoffset']) for p in selected)),
      count('selected_units_with_earlier_record_in_other_unit',sum(dx_before(p)<earliest[p[U]] for p in selected))]
    for k,v in sorted(cnt.items()):counts.append(count('admissions_with_'+str(k)+'_qualifying_units',v))
    for k,v in sorted(Counter(map(len,by_person.values())).items()):counts.append(count('people_with_'+str(k)+'_hospital_admissions',v))
    # Freeze the source cohort before opening any historical files.
    dump(dest,'independent_input_hashes',files)
    dump(dest,'independent_cohort_flow',counts)
    variant_groups={'earliest_qualifying_visit':episode,'earliest_qualifying_elapsed':by_time,
                    'latest_qualifying_visit':{h:max(g,key=by_visit) for h,g in candidate.items()},
                    'first_icu_any_reason':hospital_first,'restrict_to_first_icu_with_HCC':{h:r for h,r in hospital_first.items() if r[U] in targets}}
    variants=[]
    for name,g in variant_groups.items():
        variants.append(dict(variant=name,**count_cases(g),different_unit_in_shared_stay=sum(p[U]!=episode[h][U] for h,p in g.items()),
                            selected_unit_without_matching_HCC_code=len(ids(g)-targets)))
    dump(dest,'unit_selection_variants',variants)
    if archive:
        original=load_archive(archive,'data/derived/eicu_strict_hcc_cohort.csv.gz')
        archived_dx=load_archive(archive,'data/tables/Table_10_eicu_strict_hcc_diagnoses.csv')
        def dx_rows(rows):return Counter(tuple(d[k] for k in DX_KEYS) for d in rows)
        old_dx=dx_rows(archived_dx)
        now_dx=dx_rows(diagnosis)
        stored={p[U]:p for p in original}
        check(len(stored)==len(original),'Repeated archived unit')
        cells=Counter()
        for u in kept & set(stored):
            for k,v in units[u].items():
                a=stored[u][k]
                if a.strip()==v.strip():continue
                try:
                    if k not in (U,H,P) and float(a)==float(v):continue
                except ValueError:pass
                cells[k]+=1
        match=[count('unmatched_historical_diagnosis_rows',sum((old_dx-now_dx).values())),
               count('unmatched_raw_diagnosis_rows',sum((now_dx-old_dx).values())),
               count('unmatched_historical_units',len(set(stored)-kept)),
               count('unmatched_reconstructed_units',len(kept-set(stored))),
               count('overlapping_units',len(kept&set(stored))),
               count('patient_source_fields_per_unit',len(selected[0])),
               count('mismatched_source_cells',sum(cells.values()))]
        dump(dest,'independent_archive_agreement',match)
        check(not (old_dx!=now_dx or kept!=set(stored) or cells),'Independent comparison differs; check aggregate diagnostics')
    if window_file:
        windows=list(table(window_file))
        check(all(r[U] in kept for r in windows),"Window outside independently selected stays")
    elif archive:
        windows=load_archive(archive,'data/derived/eicu_hcc_window_summaries.csv.gz')
    else:
        return
    core={'bilirubin_total','inr','creatinine','sodium','wbc'}
    availability=defaultdict(set)
    for row in windows:
        if row['median'] not in ('','NA'):availability[(row[U],row['window'])].add(row['biomarker'])
    ss=[('w0_24',24),('w24_48',48),('w48_72',72)]
    times=[]
    for i,(w,h) in enumerate(ss):
        alive={key for key in kept if int(units[key]['unitdischargeoffset'])>60*h}
        complete={key for key in alive if availability[key,w]>=core}
        masks={'all_selected':kept,'still_in_icu':alive,'current':complete}
        if i:masks['history']={key for key in complete if availability[key,ss[i-1][0]]>=core}
        for scenario,sample in masks.items():
            by_time={key for key in sample if earliest[key]<=60*h}
            same_admission={key for key in sample if dx_before(units[key])<=60*h}
            times.append(dict(landmark_hours=h,population=scenario,eligible_stays=len(sample),
                      code_by_landmark=len(by_time),first_code_later=len(sample-by_time),
                      first_code_exactly_at_cut=sum(earliest[key]==60*h for key in sample),
                      code_by_landmark_any_unit_in_stay=len(same_admission),
                      with_known_outcome_and_code=sum(known(units[key]) for key in by_time),
                      documented_deaths_with_code=sum(status(units[key])=='expired' for key in by_time)))
    dump(dest,'diagnosis_timing_eligibility',times)

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--windows',type=Path,help='Independently generated eICU windows CSV.GZ')
    parser.add_argument('--raw',type=Path,required=True,help='Directory with diagnosis.csv.gz and patient.csv.gz, plus SHA256SUMS.txt if present.')
    parser.add_argument('--archive',type=Path,help='Optional private study archive for post-selection checks and availability analysis.')
    parser.add_argument('--out',type=Path,required=True,help='Aggregate directory outside the code tree and data source.')
    args=parser.parse_args()
    if any(args.out.resolve().is_relative_to(p) for p in (Path(__file__).resolve().parents[1],args.raw.resolve())):
        parser.error("Choose protected outputs outside the code tree and source directory.")
    try:
        main(args.raw,args.archive,args.out,args.windows)
        print('Independent cohort checks finished; only aggregate summaries were written.')
    except RuntimeError as e:sys.exit(str(e))
    except Exception as e:sys.exit('Cohort check failed: '+type(e).__name__)

