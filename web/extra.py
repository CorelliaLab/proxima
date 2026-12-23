exec(open('verify.py').read().split(' p.screenshot')[0]+'''
 p.context.grant_permissions(['clipboard-read','clipboard-write'])
 def layout():return p.locator('[data-xray-canvas-id]').evaluate_all('els=>els.map(e=>e.getAttribute("transform"))')
 first=layout();p.reload();wait();assert layout()==first
 tap('[title^="Copy deterministic"]')
 print('copied',ET.fromstring(p.evaluate('navigator.clipboard.readText()')).tag)
 tap('[data-xray-tree-id=p3] button')
 print('fallback',p.locator('.tether-overlay [stroke-dasharray]').count())
 tap('[data-xray-tree-id=p3] button')
 tap('[title="Zoom in"]');info();p.mouse.move(850,630);p.mouse.down();p.mouse.move(900,620,steps=6);p.mouse.up();wait();info()
 tap('[title="Fit graph to view"]')
 tap('.circuit-chip:nth-of-type(2)')
 print('walk',p.locator('.walkback-step').count())
 p.locator('.inspector-scroll').evaluate('e=>e.scrollTop=2000')
 p.locator('.walkback-step').first.dispatch_event('click');wait()
 print('scroll',p.locator('.inspector-scroll').evaluate('e=>e.scrollTop'),p.locator('.code-scroll').evaluate('e=>e.scrollTop'));info()
 tap('.topbar-center button:nth-child(2)');wait();first=layout();tap('.topbar-center button');tap('.topbar-center button:nth-child(2)');wait();print("repeat",first==layout());info()
 click('XML Sitemap')
 for num in [1,2]:
  tap('.modal-header .seg-btn:nth-child('+str(num)+')')
  with p.expect_download() as dl:tap('.modal-header .primary')
  path=dl.value.path()
  if num==1:assert ET.parse(path).getroot().tag=='xray-map'
  else:assert len(json.load(open(path))['sources'])==37
 print("downloads ok",errors)
''')
