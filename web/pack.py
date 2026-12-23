from pathlib import Path
import base64,re
d=Path('dist')
s=(d/'index.html').read_text()
def embed(m):
 p=d/m[1]
 return 'url(data:font/'+p.suffix[1:]+';base64,'+base64.b64encode(p.read_bytes()).decode()+')'
css=next((d/'assets').glob('*.css')).read_text()
css=re.sub(r'url\(\./([^)]*?\.woff2?)\)',lambda m:embed(['','assets/'+m[1]]),css)
assert 'url(./' not in css
js=next((d/'assets').glob('*.js')).read_text().replace('</script',r'<\/script')
s=re.sub(r'<script type="module".*?</script>','',s)
s=re.sub(r'<link rel="stylesheet".*?>',lambda m:'<style>'+css+'</style>',s)
s=s.replace('</body>','<script type="module">'+js+'</script></body>')
Path('Proxima-XRay.html').write_text(s)
import html
licenses=[Path('../XRAY-LICENSE'),*sorted(Path('../licenses').glob('*txt'))]
notice='\n'.join(p.name+'\n'+p.read_text() for p in licenses)
Path('Proxima-XRay.html').write_text(s.replace('</body>','<pre hidden>'+html.escape(notice)+'</pre></body>'))
