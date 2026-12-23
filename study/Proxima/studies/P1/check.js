let obj={};global.document={getElementById:id=>obj[id]??={value:({b:2,d:4,time:30})[id],style:{},clientWidth:360,getContext:()=>new Proxy({},{get:()=>()=>{}})}};global.window={}
eval(require('fs').readFileSync('Proxima-Lab.html','utf8').split('<script>')[1].split('</script>')[0])
for(let [b,a,expected] of [[2,false,'No crossing'],[2,true,'53.524 m'],[.5,false,'15.702 m'],[1,false,'No crossing'],[0,false,'14.000 m']]){obj.b.value=b;obj.stopper.checked=a;obj.b.oninput();console.log(obj.exitval.textContent,obj.e.textContent);if(obj.exitval.textContent!==expected)throw Error()}
