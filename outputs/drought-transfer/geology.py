import io
import sys
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

cache,out=map(Path,sys.argv[1:3])
sys.path.append(str(cache))
import shapefile

s=pd.read_csv(cache/'sites.csv')
offsets=[(0,0),(.05,0),(-.05,0),(0,.05),(0,-.05)]
points=[(row.site,row.lon+dx,row.lat+dy) for row in s.itertuples() for dx,dy in offsets]
pts=np.array([v[1:] for v in points])
codes=np.zeros(len(pts),int)
with zipfile.ZipFile(cache/'karst.zip') as archive:
    key='WHYMAP_WOKAM/shp/whymap_karst__v1_poly.'
    assert 'GCS_WGS_1984' in archive.read(key+'prj').decode()
    reader=shapefile.Reader(**{ext:io.BytesIO(archive.read(key+ext)) for ext in ['shp','dbf','shx']})
    for rec in reader.iterShapeRecords(bbox=(80,22,113,30)):
        shape=rec.shape
        x0,y0,x1,y1=shape.bbox
        selected=np.flatnonzero((pts[:,0]>=x0)&(pts[:,0]<=x1)&(pts[:,1]>=y0)&(pts[:,1]<=y1))
        if not len(selected):continue
        vertex=np.asarray(shape.points)
        parts=list(shape.parts)+[len(vertex)]
        for i in selected:
            x,y=pts[i];inside=False
            for start,end in zip(parts[:-1],parts[1:]):
                ring=vertex[start:end]
                a,b=ring[:-1],ring[1:]
                cross=(a[:,1]>y)!=(b[:,1]>y)
                a,b=a[cross],b[cross]
                intersections=a[:,0]+(b[:,0]-a[:,0])*(y-a[:,1])/(b[:,1]-a[:,1])
                inside^=bool(np.count_nonzero(intersections>x)%2)
            if inside:codes[i]=int(rec.record[0])
s['rock_code']=codes[::5]
s['env']=np.where(s.rock_code.gt(0),'mapped_karst','unmapped')
s['stable_5km']=[len(set(block>0))==1 for block in codes.reshape(-1,5)]
s.to_csv(out/'site_registry.csv',index=False)
print(s.groupby(['part','env','stable_5km']).site.count().to_string())
