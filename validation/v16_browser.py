import sys, pathlib, subprocess, time, os, json
from playwright.sync_api import sync_playwright
repo=pathlib.Path(sys.argv[1]).resolve(); out=pathlib.Path(sys.argv[2]).resolve(); out.mkdir(parents=True,exist_ok=True)
env=os.environ.copy(); env['PYTHONPATH']=str(repo)+os.pathsep+env.get('PYTHONPATH','')
server=subprocess.Popen([sys.executable,'-m','uvicorn','app.main:app','--host','127.0.0.1','--port','8765'],cwd=repo,env=env,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
rows=[]
try:
 time.sleep(1)
 with sync_playwright() as pw:
  browser=pw.chromium.launch(executable_path=os.environ.get('CHROMIUM_PATH') or None,args=['--no-sandbox','--disable-webgl'],headless=True)
  for mode,size in [('desktop CDN blocked',{'width':1280,'height':900}),('mobile CDN blocked',{'width':390,'height':844}),('desktop renderer failure fixture',{'width':1280,'height':900})]:
   page=browser.new_page(viewport=size)
   errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
   def route(r):
    if '127.0.0.1:8765' in r.request.url:r.continue_()
    elif 'three' in r.request.url and 'renderer failure' in mode:r.fulfill(status=200,content_type='application/javascript',headers={'Access-Control-Allow-Origin':'*'},body='export class WebGLRenderer {constructor(){throw new Error("fixture WebGL unavailable")}}')
    else:r.abort()
   page.route('**/*',route)
   def check(name,func):
    try:func();rows.append(dict(mode=mode,check=name,status='PASS'))
    except Exception as e:rows.append(dict(mode=mode,check=name,status='FAIL',error=str(e)[:350]))
   from playwright.sync_api import expect
   page.goto('http://127.0.0.1:8765',wait_until='domcontentloaded')
   check('2D fallback',lambda:expect(page.locator('html')).to_have_attribute('data-visualization','2d',timeout=8000))
   check('visible analyzer',lambda:expect(page.locator('.hero-copy')).to_have_css('opacity','1'))
   check('load DNA sample',lambda:(page.locator('[data-sample=dna]').click(),expect(page.locator('#seq')).not_to_have_value('')))
   check('analyze DNA',lambda:(page.locator('#go').click(),expect(page.locator('#results')).to_be_visible(),expect(page.locator('#dna-out')).not_to_be_empty(timeout=8000)))
   check('region recalculation',lambda:(page.locator('#dna-start').fill('2'),page.locator('#dna-end').fill('20'),page.locator('#dna-go').click(),expect(page.locator('#dna-err')).to_be_hidden()))
   check('RCMS opens and reports results',lambda:(page.locator('#seq').fill('CG'*600),page.locator('#go').click(),expect(page.locator('#dna-out')).not_to_be_empty(timeout=8000),page.locator('summary').filter(has_text='Experimental multiscale').click(),page.locator('#rcms-go').click(),expect(page.locator('#rcms-out')).to_contain_text('1 candidate intervals',timeout=8000),expect(page.locator('#rcms-out')).to_contain_text('not methylation')))
   check('RCMS NMI profile',lambda:(page.locator('#rcms-profile').select_option('nmi'),page.locator('#rcms-go').click(),expect(page.locator('#rcms-out')).to_contain_text('1 candidate intervals',timeout=8000)))
   check('RCMS invalid short input',lambda:(page.locator('#seq').fill('CG'*100),page.locator('#rcms-go').click(),expect(page.locator('#rcms-out')).to_contain_text('Profile requires',timeout=8000)))
   check('RCMS stale output clears',lambda:(page.locator('#seq').fill('CG'*600),expect(page.locator('#rcms-out')).to_be_empty()))
   check('theme',lambda:(page.locator('#theme-btn').click(),expect(page.locator('html')).to_have_attribute('data-theme','dark')))
   check('reject multi-FASTA',lambda:(page.locator('#seq').fill('>a\nACGTACGTACGT\n>b\nACGTACGTACGT'),page.locator('#go').click(),expect(page.locator('#err')).to_contain_text('Multiple FASTA')))
   check('protein analysis',lambda:(page.locator('[data-sample=protein]').click(),page.locator('#go').click(),expect(page.locator('#dna-card')).to_be_hidden()))
   check('clear sequence',lambda:(page.locator('[data-sample=clear]').click(),expect(page.locator('#seq')).to_have_value('')))
   rows.append(dict(mode=mode,check='no uncaught page errors',status='PASS' if not errors else 'FAIL',errors=errors))
   page.screenshot(path=str(out/('browser_'+mode.replace(' ','_')+'.png')),full_page=False)
   page.close()
  browser.close()
finally:
 server.terminate();server.wait(timeout=10)
 (out/'browser_results.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))

if any(row["status"] != "PASS" for row in rows) or len(rows) != 42: sys.exit(1)
