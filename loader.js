const C={},F={},RAW={};
const dash={colors:['#2a78d6','#1baf7a','#d99000','#8a5cd6','#777'],calc:(i,o)=>{C[i]=o},
 data:i=>{if(C[i])return{status:'ok',data:C[i].out??=C[i].fn(...C[i].inputs.map(k=>dash.data(k).data))};if(!RAW[i])throw Error('no data named '+i);return{status:'ok',data:RAW[i]}},
 draw:(n,f)=>{if(f)F[n]=f;const e=document.querySelector('[data-draw="'+n+'"]');if(!e)throw Error('no element named '+n);F[n](e)}};
const note=document.getElementById('loading');
Promise.all(["molecules", "evidence", "leads", "papers", "fit", "sought"].map(async n=>{const r=await fetch('data/'+n+'.json?v=fea37cf7');if(!r.ok)throw Error(n+': '+r.status);RAW[n]=await r.json()}))
 .then(()=>{const t=document.createElement('script');t.src='app.js?v=fea37cf7';t.onload=()=>note.remove();document.body.append(t)})
 .catch(e=>{note.textContent='The data could not be loaded ('+e.message+'). Please reload the page.'});
