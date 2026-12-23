from collect import *
import html
helpers=dict(line.split('|') for line in Path('helpers.txt').read_text().splitlines())
nodes={}; sources={};edges=[]
def node(id,p,k,t,d,f='',a=1,b=None):
 nodes[id]=dict(p=p,k=k,t=t,d=d,f=str(f),a=a,b=b or len(sources.get(str(f),'').splitlines()),c=[])
 if p:nodes[p]['c'].append(id)
 return id
def link(i,j,t,line=None):
 if i!=j and [i,j,t,line] not in edges:edges.append([i,j,t,line])
rom='I II III IV V VI VII VIII'.split()
titles=['The shape of a shortcut','The unreachable bow','The last bit to arrive','The receiver moved','A quiet receiver','Finite sources','Distant clocks','Can we let go?']
desc=['What would count as faster travel? The survey separates a short time on the traveller’s clock from a message that reaches a distant receiver before light. Only the second would meet the project’s goal.','The passenger can float inside a prescribed bubble, yet a flash from the centre cannot catch its front during superluminal cruise. Scheduling a stop moves responsibility to whoever creates the field.','Give the courier one bit chosen at departure. An assumed shortcut can carry it, but the tested fast wave requires distant equipment to know the bit too early.','The field moves the destination as well as the courier. Comparing their positions at the same time exposes a delivery error that a fixed target would hide.','Two rings can reduce the disturbance near a receiver. That local cancellation does not show that a message travels faster than light.','The model now includes the emitters and absorbers. Its broad claim about the sign of a clock reading is revised in Volume VII. A second line of work begins here, shaping ordinary gravity.','Moving the sources farther away changed the sign of a timing result. A clock can register less elapsed time even while light propagation is delayed. The project also turns to holding particles with ordinary gravity.','Eight moving weights steer a particle by responding to its measured position. In the simulation the apparatus travels 60 cm in 60 hours, then withdraws. The particle stays close for a day. The apparatus supplies the motion. No warp bubble was generated.']
node('r','','Project','Proxima','Eight studies follow a question about beating light into a different problem, moving one particle with ordinary gravity. No study demonstrates a faster-than-light signal.')
for i,(f,l) in enumerate(zip(papers,Path('sections.txt').read_text().splitlines()),1):
 s=sources[str(f)]=f.read_text(); lines=s.splitlines(); h=[(j,len(m[1]),m[2]) for j,v in enumerate(lines,1) if (m:=re.match('^(#+) (.*)',v))]
 notes=l.split('|');assert len(h)==len(notes)
 root=node('v'+str(i),'r','Paper',titles[i-1],desc[i-1],f); stack=[(0,root)]
 if i>1:link('v'+str(i-1),root,'Next study')
 for j,(a,level,t) in enumerate(h[1:],1):
  while stack[-1][0]>=level:stack.pop()
  b=next((x-1 for x,y,z in h[j+1:] if y<=level),len(lines))
  k=node(f's{i}_{j}',stack[-1][1],'Section',t.replace(chr(96),'').replace('$','').replace(r'\to','→').replace(r'\infty','∞'),notes[j],f,a,b);stack.append((level,k))
link('s6_20','s7_2','Revised by')
chap=[2,3,4,4,5,5,5,5,5,5,5,6,6,6,6,6,7,7,7,7,7,7,8,8,8,8,8,8,8]
anchors=[14,3,15,10,17,10,18,21,4,23,23,1,16,2,8,12,1,2,7,12,16,3,2,4,4,8,12,14,5]
defs={};trees={}
for i,(f,l) in enumerate(zip(files,Path('functions.txt').read_text().splitlines())):
 s=sources[str(f)]=f.read_text(); tree=trees[i]=ast.parse(s);notes=l.split('|'); v=chap[i]; root=node('f'+str(i),'v'+str(v),'Python',f.name,notes[0],f)
 link(f's{v}_{anchors[i]}',root,'Related code')
 def walk(n,p,depth):
  for x in ast.iter_child_nodes(n):
   if not isinstance(x,(ast.ClassDef,ast.FunctionDef)):walk(x,p,depth);continue
   t=x.name; k=f'n{i}_{x.lineno}'
   if depth==0 and x in tree.body:
    if t=='main':d='Runs the study and collects its outputs. '+notes[0]
    elif f.name=='make_figures.py':d='Reads the saved measurements for plotting.' if t.startswith('read') else 'Draws figure '+t.split('_')[1][-1]+' from saved results. '+notes[0]
    else:d=notes.pop(1)
   else:
    d=next((b for a,b in [('rhs','Calculates how the simulated state changes at this instant.'),('ev','Checks when the trajectory reaches a stopping condition.'),('spill','Checks for a particle escaping the allowed region.'),('edge','Detects when the signal crosses the wall.'),('metric','Calculates the geometry used to trace clocks and light.'),('__init__','Sets the source positions and parameters before tracing any paths.'),('ring','Works out the ring contribution at this step.'),('obj','Scores a candidate setting so the search can improve it.'),('vel','Converts trajectory parameters to physical velocities.'),('poly_area','Measures the area enclosed by the sampled positions and velocities.'),('emittance','Measures the joint spread of positions and speeds.'),('fmt','Converts a duration into readable units.') ] if t.startswith(a)),None)
    d=next((b for a,b in helpers.items() if t.startswith(a)),d);assert d,t
    d+=' '+nodes[p]['d']
   node(k,p,'Class' if isinstance(x,ast.ClassDef) else 'Function',t,d,f,x.lineno,x.end_lineno)
   defs[i,x]=k;walk(x,k,depth+1)
 walk(tree,root,0);assert len(notes)==1
for i,tree in trees.items():
 imp={};star=[]
 for n in tree.body:
  if isinstance(n,(ast.ImportFrom,ast.Import)):
   for a in n.names:
    m=n.module if isinstance(n,ast.ImportFrom) else a.name
    for j,f in enumerate(files):
     if f.stem==m:
      link('f'+str(i),'f'+str(j),'Imports',n.lineno)
      if a.name=='*':star.append(j)
      else:imp[a.asname or a.name]=j
 def scan(n,p):
  if (i,n) in defs:p=defs[i,n]
  if isinstance(n,ast.Call):
   t=ast.unparse(n.func); key=t.split('.')[-1]; scope=p;target=None
   while scope and scope!='r':
    target=next((q for q in nodes[scope]['c'] if nodes[q]['t']==key and nodes[q]['k'] in ('Function','Class')),None)
    if target or scope.startswith('f'):break
    scope=nodes[scope]['p']
   if not target:
    for j in ([imp[t.split('.')[0]]] if t.split('.')[0] in imp else star):
     target=next((q for q in nodes['f'+str(j)]['c'] if nodes[q]['t']==key),None)
     if target:break
   if target:link(p,target,'Calls',n.lineno)
  for x in ast.iter_child_nodes(n):scan(x,p)
 scan(tree,'f'+str(i))
for sec,i,name in [('8_16',27,'run_held_out_monte_carlo'),('8_17',27,'run_liouville_check'),('8_18',27,'run_agency_and_fixed_railway_audit'),('8_10',25,'optimize_open_loop_two_pulse_brake'),('8_11',25,'audit_receiver_and_references'),('8_13',26,'run_closed_loop_octahedral'),('7_4',17,'analytic_asymptote_jensen'),('7_14',19,'run_radial_iris_paul_trap'),('2_7',0,'energy'),('2_12',0,'trace'),('3_14',1,'geodesic'),('4_14',2,'evaluate'),('5_10',5,'design'),('6_19',12,'evolve_linearized_system')]:
 link('s'+sec,next(k for (j,x),k in defs.items() if j==i and x.name==name),'Related code')
# Curated dependencies. Each arrow points to the earlier premise, computation or test.
from xray.ir import Node,Span,Edge,NodeMetrics
from xray.extractors.base import BaseExtractor,ExtractionResult
from xray.pipeline import analyze_path
from xray.serialize import to_json,to_xml
for chain in [
'8_16 8_15 8_10 8_6 7_14 7_13 6_15 6_14',
'8_16 8_13 7_15 7_14','8_18 8_9 8_11 4_15','8_17 8_16','8_7 8_5 7_14',
'7_6 7_5 7_4 7_3 6_20 6_19 6_18 5_19 5_17 4_15 4_13',
'7_19 7_18 7_17 6_10 6_9','7_11 7_9 7_8 6_14 6_13','6_7 6_5 6_4 6_3',
'5_25 5_19 5_16 5_11 5_8 4_5','5_13 5_12 5_11','4_26 4_20 4_18 4_14 4_11 4_9',
'4_3 3_25 3_21 3_15 3_11 3_10 3_4 1_2','3_22 2_20 2_15 2_13 2_9 2_8 1_7',
'3_19 3_17 3_15','2_26 2_23 2_15','2_18 2_11 2_8 1_14','1_31 1_16 1_15 1_2',
'1_18 1_14','1_23 1_14','1_30 1_2','4_16 3_5','5_18 4_14','6_11 6_10','7_13 6_14','8_11 5_17']:
 seq=['s'+a for a in chain.split()]
 for a,b in zip(seq,seq[1:]):link(a,b,'Evidence')
for i,j,fn in [('6_14',15,'solve_maxwell_4ring'),('7_13',19,'diagnose_astra_and_p6c_trajectories'),('8_9',25,'run_withdrawal_impulse_study'),('8_5',24,'run_3d_baseline'),('7_5',17,'integrate_path_and_clock'),('6_3',13,'shell_field_and_tide'),('5_11',5,'design'),('4_11',3,'integrate'),('3_10',1,'evolve'),('2_15',0,'trace')]:
 link('s'+i,next(k for (j0,x),k in defs.items() if j==j0 and x.name==fn),'Related code')
class Study(BaseExtractor):
 def can_extract(self,target):return True
 def extract(self,target,**kw):
  out=ExtractionResult('Proxima','research','Markdown + Python','Proxima headings + Python AST','r',sources=sources)
  root=Node('r','Proxima','Proxima','workspace',None,role='root',docstring=nodes['r']['d'])
  by={'r':root}
  for i,name in enumerate(['Shortcut test','Shutdown','Fresh information','Moving receiver','Local shielding','Finite sources','Clocks & traps','Particle delivery'],1):
   k='p'+str(i);by[k]=Node(k,rom[i-1]+' · '+name,name,'package','r',docstring=desc[i-1]);root.childrenIds.append(k)
  for k,n in list(nodes.items())[1:]:
   isfile=n['k'] in ('Paper','Python')
   parent=('p'+(k[1:] if k.startswith('v') else n['p'][1:])) if isfile else n['p']
   kind='file' if isfile else 'type' if n['k']=='Class' or n['c'] else 'callable'
   name=n['t']
   if k.startswith('v'):name=rom[int(k[1:])-1]+' · '+name
   if name=='make_figures.py':name=rom[int(parent[1:])-1]+' · '+name
   tags=[n['k']]
   if name=='main' or k in ('s8_16','s7_6','s5_25','s4_26','s3_22','s8_18'):tags.append('main_entry')
   first=sources[n['f']].splitlines()[n['a']-1].strip()
   by[k]=Node(k,name,by[parent].qualifiedName+' / '+name,kind,parent,filePath=n['f'],span=Span(n['a'],n['b']),docstring=n['d'],signature=first if not isfile else None,tags=tags,metrics=NodeMetrics(loc=n['b']-n['a']+1))
   by[parent].childrenIds.append(k)
  out.nodes=list(by.values())
  for u,v,t,line in edges:
   if t in ('Next study','Revised by'):continue
   kind={'Calls':'CALLS','Imports':'IMPORTS','Evidence':'READS','Related code':'READS'}[t]
   label={'Calls':'Static Python call','Imports':'Python import','Evidence':'Reading guide · builds on','Related code':'Reading guide · related implementation'}[t]
   if u=='s7_3' and v=='s6_20':label='Reading guide · revises the timing claim'
   out.edges.append(Edge('e'+str(len(out.edges)),u,v,kind,line=line or nodes[u]['a'],label=label))
  return out
doc=analyze_path('.',extractor=Study(),description='Eight monographs and their Python studies. READS marks curated research links.')
for c in doc.circuits:
 c.name={'s8_7':'Quiet start','s8_17':'Phase space','s8_13':'Feedback','s8_10':'Braking','s6_19':'Pulse timing','s8_16':'Delivery trials','s7_6':'Clock correction','s5_25':'Local shielding','s4_26':'Moving receiver','s3_22':'Shutdown schedule','s8_18':'Withdrawal'}.get(c.entryId,c.name)
print(doc.meta.stats,[c.name for c in doc.circuits])
doc.circuits.sort(key=lambda c: {'s8_16':0,'s7_6':1,'s3_22':2,'s5_25':3}.get(c.entryId,4))
base=Path('../web/src/demos')
(base/'Proxima.xray.json').write_text(to_json(doc))
(base/'Proxima.xray.xml').write_text(to_xml(doc))
