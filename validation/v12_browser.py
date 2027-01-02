"""Browser download tests using archived genuine payloads and controlled network replay."""
import os,sys,subprocess,time,json,csv,decimal,hashlib
from pathlib import Path
from playwright.sync_api import sync_playwright,expect
root=Path.cwd();repo=root;out=root/'v12-browser';out.mkdir(exist_ok=True)
from app.databases import alphafold_pdb_text
pdb=alphafold_pdb_text('P69905').encode()
fixture=json.loads('{"query": {"symbol": "BRCA1", "taxid": "9606", "organism": "Homo sapiens", "uniprot": "P38398"}, "sources": {"gtex_eqtl": {"status": "ok", "data": {"gene_symbol": "BRCA1", "gencode_id": "ENSG00000012048.20", "dataset": "gtex_v8", "total_reported": 1554, "rows_fetched": 20, "complete": false, "tissue_count": 8, "tissues": [{"tissue": "Liver", "count": 543, "min_p": 1.31311e-16}, {"tissue": "Artery_Tibial", "count": 474, "min_p": 3.90499e-08}, {"tissue": "Esophagus_Mucosa", "count": 19, "min_p": 2.52211e-07}, {"tissue": "Esophagus_Muscularis", "count": 477, "min_p": 6.2718e-07}, {"tissue": "Cells_Cultured_fibroblasts", "count": 30, "min_p": 2.06395e-05}, {"tissue": "Adipose_Subcutaneous", "count": 3, "min_p": 3.79291e-05}, {"tissue": "Thyroid", "count": 2, "min_p": 4.87513e-05}, {"tissue": "Skin_Sun_Exposed_Lower_leg", "count": 6, "min_p": 6.39294e-05}], "rows": [{"tissue": "Liver", "variant_id": "chr17_43333092_C_T_b38", "rsid": "rs36114164", "p_value": 1.31311e-16, "nes": -0.50732, "pos": 43333092}, {"tissue": "Liver", "variant_id": "chr17_43306410_G_A_b38", "rsid": "rs78845268", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43306410}, {"tissue": "Liver", "variant_id": "chr17_43307043_C_T_b38", "rsid": "rs35265669", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43307043}, {"tissue": "Liver", "variant_id": "chr17_43308133_T_C_b38", "rsid": "rs79860307", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43308133}, {"tissue": "Liver", "variant_id": "chr17_43308624_C_T_b38", "rsid": "rs35253360", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43308624}, {"tissue": "Liver", "variant_id": "chr17_43309681_A_G_b38", "rsid": "rs34093730", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43309681}, {"tissue": "Liver", "variant_id": "chr17_43310023_A_G_b38", "rsid": "rs71379217", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43310023}, {"tissue": "Liver", "variant_id": "chr17_43310090_T_C_b38", "rsid": "rs111241581", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43310090}, {"tissue": "Liver", "variant_id": "chr17_43310255_T_C_b38", "rsid": "rs77584072", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43310255}, {"tissue": "Liver", "variant_id": "chr17_43310361_G_A_b38", "rsid": "rs111418629", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43310361}, {"tissue": "Liver", "variant_id": "chr17_43312038_G_T_b38", "rsid": "rs35332877", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43312038}, {"tissue": "Liver", "variant_id": "chr17_43315909_T_C_b38", "rsid": "rs75467880", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43315909}, {"tissue": "Liver", "variant_id": "chr17_43315939_T_C_b38", "rsid": "rs17600502", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43315939}, {"tissue": "Liver", "variant_id": "chr17_43316084_T_C_b38", "rsid": "rs113613557", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43316084}, {"tissue": "Liver", "variant_id": "chr17_43316816_C_T_b38", "rsid": "rs17600553", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43316816}, {"tissue": "Liver", "variant_id": "chr17_43318124_G_T_b38", "rsid": "rs80228534", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43318124}, {"tissue": "Liver", "variant_id": "chr17_43318225_T_A_b38", "rsid": "rs113429486", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43318225}, {"tissue": "Liver", "variant_id": "chr17_43319126_T_C_b38", "rsid": "rs4793222", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43319126}, {"tissue": "Liver", "variant_id": "chr17_43322568_C_G_b38", "rsid": "rs2356308", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43322568}, {"tissue": "Liver", "variant_id": "chr17_43323834_G_T_b38", "rsid": "rs1079607", "p_value": 2.94289e-16, "nes": -0.50161, "pos": 43323834}], "api_url": "https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=ENSG00000012048.20&datasetId=gtex_v8&itemsPerPage=250&page=0", "retrieved_at": "2027-01-02 05:25 UTC"}}}}')
gtex=fixture['sources']['gtex_eqtl'];source=gtex['data']['rows'];fields=['tissue','variant_id','rsid','p_value','nes','pos']
env=os.environ.copy();env['PYTHONPATH']=str(repo)
server=subprocess.Popen([sys.executable,'-m','uvicorn','app.main:app','--host','127.0.0.1','--port','8766'],cwd=repo,env=env,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
rows=[]
def assert_empty(x):
    assert not x,x
    return {"errors":x}
try:
 time.sleep(1.5)
 with sync_playwright() as pw:
  browser=pw.chromium.launch(headless=True,args=['--no-sandbox','--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader'])
  for name,viewport in [('desktop',{'width':1280,'height':900}),('mobile-sized',{'width':390,'height':844})]:
   page=browser.new_page(viewport=viewport,accept_downloads=True,reduced_motion='reduce');err=[];page.on('pageerror',lambda e:err.append(str(e)))
   def route(r):
    url=r.request.url
    if '/api/structure/P69905' in url:r.fulfill(status=200,content_type='chemical/x-pdb',body=pdb)
    elif '/api/lookup' in url:r.fulfill(json={'job_id':'export-fixture'})
    elif '/api/jobs/export-fixture' in url:r.fulfill(json={'status':'done','result':fixture})
    elif '127.0.0.1:8766' in url:r.continue_()
    elif 'jsdelivr.net' in url:r.continue_()
    else:r.abort()
   page.route('**/*',route)
   def test(label,fn):
    try:
     details=fn();rows.append(dict(viewport=name,test=label,passed=True,details=details))
    except Exception as e:rows.append(dict(viewport=name,test=label,passed=False,error=str(e)[:700]))
   def dl(selector,filename):
    with page.expect_download(timeout=10000) as info:page.locator(selector).click()
    d=info.value;target=out/(name+'_'+filename);d.save_as(target);assert d.suggested_filename==filename
    return target
   page.goto('http://127.0.0.1:8766',wait_until='domcontentloaded')
   page.locator('[data-sample=protein]').click();page.locator('#go').click();expect(page.locator('#results')).to_be_visible(timeout=15000)
   page.locator('#af-acc').fill('P69905');page.locator('#af-btn').click()
   def test_pdb():
    f=dl('#dl-pdb','predicted.pdb');assert f.read_bytes()==pdb;return {'bytes':len(pdb),'sha256':hashlib.sha256(pdb).hexdigest()}
   def test_pml():
    f=dl('#dl-pml','predicted.pml');s=f.read_text();assert 'load predicted.pdb, model' in s and 'show cartoon, model' in s and 'color af_vhigh, model and b > 90' in s
    return {'bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
   test('software WebGL and model canvas',lambda: (expect(page.locator('#fold-view canvas').first).to_be_visible(timeout=20000),{'canvas':True,'software_rendering':True})[1]);test('PDB byte-exact download',test_pdb);test('PyMOL script download and required commands',test_pml)
   # Isolate lookup download from active molecular render and its animation.
   try:page.screenshot(path=str(out/(name+'_structure.png')),timeout=5000)
   except Exception:pass
   page.close()
   page=browser.new_page(viewport=viewport,accept_downloads=True,reduced_motion='reduce');page.on('pageerror',lambda e:err.append(str(e)));page.route('**/*',route)
   page.goto('http://127.0.0.1:8766',wait_until='domcontentloaded')
   page.locator('[data-sample=protein]').click();page.locator('#go').click();expect(page.locator('#results')).to_be_visible(timeout=15000)
   page.locator('#gene-sym').fill('BRCA1');page.locator('#gene-btn').click()
   expect(page.locator('[data-csv=gtex]')).to_be_visible(timeout=15000)
   def test_csv():
    f=dl('[data-csv=gtex]','gtex_eqtl_'+gtex['data']['gene_symbol']+'_'+gtex['data']['dataset']+'.csv')
    with f.open(newline='') as stream:
     reader=csv.DictReader(stream);assert reader.fieldnames==fields;got=list(reader)
    assert len(got)==len(source)
    for a,b in zip(got,source):
     for k in fields:
      v=b.get(k)
      if v is None:assert a[k]==''
      elif isinstance(v,(int,float)):assert decimal.Decimal(a[k])==decimal.Decimal(str(v)),(k,a[k],v)
      else:assert a[k]==str(v)
    return {'rows':len(got),'fields':len(fields),'byte_size':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
   test('GTEx CSV complete rows and field equality',test_csv)
   test('no uncaught JavaScript errors',lambda: (assert_empty(err)))
   try:page.screenshot(path=str(out/(name+'_lookup.png')),timeout=5000)
   except Exception:pass
   page.close()
  browser.close()
finally:
 server.terminate();server.wait(timeout=10)
 (out/'results.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
