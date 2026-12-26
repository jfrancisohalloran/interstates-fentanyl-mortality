"""Section 36: the Wisconsin and Virginia seized-drug dashboards' tables, through each public Power BI report's own query service
(neither dashboard has an export). Writes, under data/raw/:
  wisconsin_drug_cases.csv   county, year closed, drug group, count of drug types identified
  virginia_seized_drugs.csv  court district, year received, substance, submissions, population, rate
The first matches the tables read from the Wisconsin page on 2026-11-02 in 667 of 668 cells (the other: 4 undated cases); the
second matches all 224 Virginia values read from the page.
Usage:  python3 -I code/142_dashboard_tables.py
"""
import json,sys,urllib.request,csv,gzip
HOST='https://wabi-us-gov-virginia-api.analysis.usgovcloudapi.net'
def call(path,key,body=None):
    r=urllib.request.Request(HOST+path,headers={'X-PowerBI-ResourceKey':key,'Accept':'application/json','Content-Type':'application/json','Origin':'https://app.powerbigov.us','Referer':'https://app.powerbigov.us/','User-Agent':'Mozilla/5.0'},data=None if body is None else json.dumps(body).encode())
    b=urllib.request.urlopen(r,timeout=120).read()
    return json.loads(gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b)
def meta(key, out):
    d=call(f'/public/reports/{key}/modelsAndExploration?preferReadOnlySession=true',key); json.dump(d,open(out,'w'))
    print('model',d['models'][0]['id'])
    for s in d['exploration']['sections']:
        print('PAGE',s.get('displayName'))
        for v in s.get('visualContainers',[]):
            sv=json.loads(v['config']).get('singleVisual',{}); pq=sv.get('prototypeQuery')
            if pq: print('  ',sv.get('visualType'),[x['Name'] for x in pq['Select']][:7])
def decode(j):
    ds=j['results'][0]['result']['data']['dsr']['DS'][0]; dicts=ds.get('ValueDicts',{}); ph=ds['PH'][0]; rows=ph[list(ph)[0]]; sch=rows[0]['S']; prev=[None]*len(sch); out=[]
    for row in rows:
        c=row.get('C',[]);R=row.get('R',0);N=row.get('Ø',0);vals=[];ci=0
        for i,s in enumerate(sch):
            if R&(1<<i): vals.append(prev[i])
            elif N&(1<<i): vals.append(None)
            else:
                v=c[ci];ci+=1
                if 'DN' in s: v=dicts[s['DN']][v]
                vals.append(v)
        prev=vals;out.append(vals)
    return out,ds.get('IC',True)
def query(key,model,frm,sel,out,where=None):
    q={'Version':2,'From':frm,'Select':sel}
    if where: q['Where']=where
    body={'version':'1.0.0','queries':[{'Query':{'Commands':[{'SemanticQueryDataShapeCommand':{'Query':q,'Binding':{'Primary':{'Groupings':[{'Projections':list(range(len(sel)))}]},'DataReduction':{'DataVolume':4,'Primary':{'Window':{'Count':30000}}},'Version':1},'ExecutionMetricsKind':1}}]},'QueryId':''}],'cancelQueries':[],'modelId':model}
    j=call('/public/reports/querydata?synchronous=true',key,body); rows,complete=decode(j)
    w=csv.writer(open(out,'w',newline='')); w.writerow([s['Name'] for s in sel]); w.writerows(rows); print(out,len(rows),'rows; complete:',complete); return rows

if __name__ == "__main__":
    import os
    WI, VA = "dc57cb33-0f83-45f1-b7b9-619c75c1b062", "1163b56f-6cf9-4c65-8435-6220e9435a19"
    raw = "data/raw"
    m = call(f"/public/reports/{WI}/modelsAndExploration?preferReadOnlySession=true", WI)
    vis = [json.loads(v["config"])["singleVisual"] for v in m["exploration"]["sections"][0]["visualContainers"] if "config" in v]
    pq = {s["visualType"]: s["prototypeQuery"] for s in vis if s.get("prototypeQuery")}
    sm, lc, bc = pq["shapeMap"], pq["lineChart"], pq["clusteredBarChart"]
    sel = [next(x for x in sm["Select"] if x["Name"].endswith(".County")), next(x for x in lc["Select"] if "Year" in x["Name"]),
           next(x for x in bc["Select"] if x["Name"] == "10 years.Drug Group"), next(x for x in sm["Select"] if x["Name"].startswith("CountNonNull"))]
    query(WI, m["models"][0]["id"], sm["From"], sel, f"{raw}/wisconsin_drug_cases.csv")
    m = call(f"/public/reports/{VA}/modelsAndExploration?preferReadOnlySession=true", VA)
    col = lambda c: {"Column": {"Expression": {"SourceRef": {"Source": "r"}}, "Property": c}, "Name": "r." + c}
    agg = lambda c, f: {"Aggregation": {"Expression": {"Column": {"Expression": {"SourceRef": {"Source": "r"}}, "Property": c}}, "Function": f}, "Name": f"A{f}(r.{c})"}
    query(VA, m["models"][0]["id"], [{"Name": "r", "Entity": "rpt SUBMISSION_BY_COURT_DISTRICT_PER_100K_PLOT_FINAL", "Type": 0}],
          [col("COURT_DISTRICT"), col("RcvdYr"), col("SUBSTANCE"), agg("DISTRIBUTION", 0), agg("DISTRICT_POPULATION", 4), agg("RATE_PER_100000", 4)],
          f"{raw}/virginia_seized_drugs.csv")
