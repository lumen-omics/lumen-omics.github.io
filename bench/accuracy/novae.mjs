import fs from 'node:fs';
const real=globalThis.fetch;
const H=await import('./harness.mjs'); const inner=globalThis.fetch;
globalThis.fetch=async(u,o)=>{u=String(u); if(u.includes('huggingface')){const f=(process.env.NOVAE||'./')+/(novae-\w+)-0/.exec(u)[1]+'/'+u.split('/').pop(),r=o?.headers?.Range; let b; if(r){const [a,c]=r.slice(6).split('-').map(Number),q=fs.openSync(f); b=Buffer.alloc(c-a+1); fs.readSync(q,b,0,b.length,a); fs.closeSync(q);}else b=fs.readFileSync(f); const x=new Response(b,{status:r?206:200}); Object.defineProperty(x,'url',{value:u}); return x;} return inner(u,o)};
const o=await H.call('open',{url:new URL('../../examples/',import.meta.url).href+(process.argv[2]||'lymph')+'.lum'});
await H.call('graph',{method:'radius',k:6,radius:140}); const t=Date.now(); const r=await H.call('novae',{kind:'human',raw:true,full:process.argv[3]==='full'}); console.log('ms',Date.now()-t,r.known,r.of);
fs.writeFileSync('/tmp/js_z.bin',Buffer.from(r.z.buffer)); fs.writeFileSync('/tmp/js_lab.json',JSON.stringify([...r.sets['Novae domain'].codes])); fs.writeFileSync('/tmp/js_genes.json',JSON.stringify(o.genes)); process.exit(0);
