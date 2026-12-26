"""Download the FRA North American Rail Network (US segments) from the BTS NTAD service.
Keeps node topology, status (NET), passenger service (PASSNGR), county and length,
plus each segment's two end points (geometry simplified to 50 m).
Usage: python3 12_get_rail.py OUT_CSV
"""
import sys, json, time, urllib.request, urllib.parse
import pandas as pd

URL = ('https://services.arcgis.com/xOi1kZaI0eWDREZv/arcgis/rest/services/'
       'NTAD_North_American_Rail_Network_Lines/FeatureServer/0/query')
FIELDS = 'OBJECTID,FRAARCID,FRFRANODE,TOFRANODE,STCNTYFIPS,STATEAB,RROWNER1,PASSNGR,NET,TRACKS,KM'
rows, offset = [], 0
while True:
    q = urllib.parse.urlencode(dict(where="COUNTRY='US'", outFields=FIELDS, outSR=5070,
                                    maxAllowableOffset=50, orderByFields='OBJECTID',
                                    resultOffset=offset, resultRecordCount=2000, f='json'))
    for attempt in range(5):
        try:
            d = json.load(urllib.request.urlopen(f'{URL}?{q}', timeout=120))
            break
        except Exception:
            time.sleep(5 * (attempt + 1))
    feats = d.get('features', [])
    for f in feats:
        a = f['attributes']
        paths = (f.get('geometry') or {}).get('paths') or [[[None, None]]]
        a['x0'], a['y0'] = paths[0][0][:2]
        a['x1'], a['y1'] = paths[-1][-1][:2]
        rows.append(a)
    offset += len(feats)
    if not feats or not d.get('exceededTransferLimit'):
        break
df = pd.DataFrame(rows)
df.to_csv(sys.argv[1], index=False)
print(len(df), 'segments;', df.NET.value_counts().to_dict())
