from playwright.sync_api import sync_playwright
from pathlib import Path
import sys
with sync_playwright() as pw:
 b=pw.chromium.launch(executable_path='/usr/bin/chromium',args=['--no-sandbox'])
 p=b.new_page(viewport=dict(width=1280,height=1120))
 errors=[];p.on('pageerror',lambda e: errors.append(str(e)))
 p.goto(Path(sys.argv[1]).resolve().as_uri())
 for i in [0,1,2,4,5,3]:
  p.select_option('#choice',index=i,timeout=3000)
  p.wait_for_timeout(120)
  assert p.evaluate("Array.from(document.querySelectorAll('.chart')).map(x=>x.data.length)")==[3,1,3,1]
  assert p.evaluate("document.getElementById('parts').data[0].y[4]===D.curvature[sel.selectedIndex].b_h")
 assert not errors,errors
 print('6 selectors PASS')
 b.close()
