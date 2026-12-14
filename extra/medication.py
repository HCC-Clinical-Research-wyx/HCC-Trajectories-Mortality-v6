"""Restricted inputs remain on the user's machine. Summaries report patient counts, not orders."""
import csv,gzip,io,zipfile,sys,re
from datetime import datetime,timedelta
import collections
from extra_io import SOURCE, PRIVATE, prepare, strict_rows
OUT=prepare("med")
# Sensitivity screen, not indication-specific. Treat prescriptions separately.
drugs={
 'sorafenib':'nexavar','lenvatinib':'lenvima','regorafenib':'stivarga',
 'cabozantinib':'cabometyx|cometriq','ramucirumab':'cyramza',
 'nivolumab':'opdivo','pembrolizumab':'keytruda','ipilimumab':'yervoy',
 'atezolizumab':'tecentriq','bevacizumab':'avastin|mvasi|zirabev',
 'durvalumab':'imfinzi','tremelimumab':'imjudo'}
drug=re.compile(r'(?<![a-z])(?:'+'|'.join(k+'|'+v for k,v in drugs.items())+r')(?![a-z])',re.I)
def pairs(row):
 return row['subject_id'],row['hadm_id']
def time(v):return datetime.fromisoformat(v)
def save(path,rows):
 with open(path,'w',newline='',encoding='utf-8') as fd:
  w=csv.DictWriter(fd,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def run():
 cohort={pairs(r):(time(r['admittime']),time(r['dischtime'])) for r in strict_rows()}
 assert len(cohort)==997
 flags={p:{k:0 for k in ('emar_observed','emar72_observed','drug_mention','drug_admin','drug_admin72','drug_rx','drug_rx72')} for p in cohort}
 summary=[];counts=collections.Counter()
 # csv.reader handles quoted fields and line breaks. Match subject and admission, then check timing.
 with zipfile.ZipFile(SOURCE) as z:
  for table in ['emar','prescriptions']:
   raw=use=0
   with z.open('mimic-iv-2.2/hosp/'+table+'.csv.gz') as part,gzip.GzipFile(fileobj=part) as gz,io.TextIOWrapper(gz,encoding='utf-8-sig',newline='') as fd:
    reader=csv.reader(fd); head=next(reader)
    assert head[:2]==['subject_id','hadm_id']
    em=table=='emar'
    nm=head.index('medication' if em else 'drug');ts=head.index('charttime' if em else 'starttime')
    if em: txt=head.index('event_txt')
    for r in reader:
     raw+=1
     p=r[0],r[1]
     if p not in flags or not r[ts]:continue
     a,b=cohort[p];dt=time(r[ts])
     if not a<=dt<=b:continue
     early=(dt-a)<=timedelta(hours=72)
     g=flags[p];use+=1
     if em:
      g['emar_observed']=1
      if early:g['emar72_observed']=1
     if not drug.search(r[nm]):continue
     if em:
      g['drug_mention']=1
      status=r[txt].strip().lower()
      given=status in ('administered','administered in other location','started','infusion start','infusion started')
      counts['admin_event' if given else 'other_status']+=1
      if not given:continue
      g['drug_admin']=1
      if early:g['drug_admin72']=1
     else:
      g['drug_rx']=1
      if early:g['drug_rx72']=1
   assert raw=={'emar':26850359,'prescriptions':15416708}[table]
   summary.append({'table':table,'total_source_rows':raw,'rows_matched_during_index_stay':use})
   print(table,raw,'read',flush=True)
 save(PRIVATE/'med.csv',[dict(subject_id=p[0],hadm_id=p[1],**v) for p,v in flags.items()])
 rows=[]
 for pop,selected in [('all',list(cohort)),('inpatient72',[p for p,(a,b) in cohort.items() if b-a>timedelta(hours=72)])]:
  assert selected and set(selected) <= cohort.keys()
  for key in next(iter(flags.values())):
   rows.append({'population':pop,'indicator':key,'n':sum(flags[p][key] for p in selected),'denominator':len(selected)})
 for r in rows:
  if 0 < r['n'] < 10: r['n']='<10'
 save(OUT/'screening_summary.csv',rows); save(OUT/'source_checks.csv',summary)
 print('Source check complete. Aggregate indicators written.')
if __name__=='__main__':
 try:
  run()
 except Exception as exc:
  sys.exit("Medication check stopped: "+type(exc).__name__)

