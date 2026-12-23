import ast,re,json,glob,pathlib
from pathlib import Path
papers=[Path('Proxima/monographs/'+i+'.md') for i in 'I II III IV V'.split()]+sorted(Path('.').glob('Proxima-P*/MONOGRAPH*.md'))
files=sorted(f for f in Path('.').glob('Proxima*/**/*.py') if not ('reference' in str(f) and f.name.startswith(('p5','p6'))))
if __name__=='__main__':
 for f in papers: print('|'.join(re.findall(r'^#+ (.*)',f.read_text(),re.M)))
 for i,f in enumerate(files):print(i,f.name,' '.join(n.name for n in ast.parse(f.read_text()).body if isinstance(n,(ast.ClassDef,ast.FunctionDef))))
