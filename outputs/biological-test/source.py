from base import *
links={'plant.RData':urls['plant.RData'],**{'trait'+str(i):urls['trait205'].replace('205',str(i)) for i in [205,207,208,209]},'dogs.pdf':'https://ndownloader.figshare.com/files/39340550','us3.xml':'https://pmc-oa-opendata.s3.amazonaws.com/PMC9989186.1/PMC9989186.1.xml','uk.xml':'https://pmc-oa-opendata.s3.amazonaws.com/PMC9050668.1/PMC9050668.1.xml','uk.pdf':'https://pmc-oa-opendata.s3.amazonaws.com/PMC9050668.1/41598_2022_10341_MOESM2_ESM.pdf'}
def main():
 h={}
 for name,url in links.items():
  file=P/name
  if not file.exists():urllib.request.urlretrieve(url,file)
  h[name]=[url,hashlib.sha256(file.read_bytes()).hexdigest()]
 (O/'downloaded.json').write_text(json.dumps(h,indent=2))
 a=pd.DataFrame(r for r in extract('plant') if r['kind']=='Individual')
 a[['id','species','family','form','study','authors','year','journal','doi','t','delta']].to_csv(O/'demography.csv',index=False)
if __name__=='__main__':main()

