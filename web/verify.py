from playwright.sync_api import sync_playwright
from pathlib import Path
import json,xml.etree.ElementTree as ET
with sync_playwright() as pw:
 b=pw.chromium.launch(executable_path=__import__('os').getenv('CHROMIUM','/tmp/chromium'),args=['--no-sandbox'])
 p=b.new_page(viewport={'width':1600,'height':980})
 p.set_default_timeout(2500);errors=[]
 p.on('pageerror',lambda e:errors.append(str(e)))
 p.on('console',lambda m:errors.append(m.text[:140]) if m.type=='error' else None)
 def wait():p.wait_for_timeout(340)
 def tap(s):p.locator(s).first.click();wait()
 def click(t):p.get_by_text(t,exact=False).first.click();wait()
 def info():print([p.locator(a).count() for a in ['[data-xray-canvas-id]','.edge-path','.ghost-card','.tether-overlay circle','.edge-pulse','.schematic-card']],errors)
 p.goto(Path('Proxima-XRay.html').resolve().as_uri());wait();info()
 p.screenshot(path='/tmp/px.png')
 print("start")
 tap('.stratum-pill button');info()
 tap('.stratum-pill button:nth-child(2)');info()
 p.keyboard.press('t');wait();info();p.keyboard.press('t')
 tap('.circuit-chip');info();tap('#isolate-circuit-btn');info();p.screenshot(path='/tmp/isolated.png')
 tap('#exit-circuit-isolate-btn');info()
 tap('.circuit-chip');tap('.topbar-center button:nth-child(2)');info()
 tap('.topbar-center button:nth-child(3)');print('table',p.locator('tr').count());tap('th:nth-child(3)')
 tap('.topbar-center button');p.locator('[data-xray-canvas-id="v3"]').dblclick();wait();info()
 p.locator('.edge-path').first.dispatch_event('click');wait();print(p.locator('.inspector-pane').inner_text()[:140])
 p.locator('.ghost-node').first.dispatch_event('click');wait();info()
 click('XML Sitemap');print(ET.fromstring(p.locator('.xml-pre').text_content()).tag);tap('.modal-header .seg-btn:nth-child(2)');print(len(json.loads(p.locator('.xml-pre').text_content())['sources']));tap('[aria-label="Close"]')
 p.set_viewport_size({'width':390,'height':844});p.reload();wait();info();p.screenshot(path='/tmp/pm.png')
