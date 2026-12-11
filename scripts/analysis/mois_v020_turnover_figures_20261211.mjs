// Reproduce the two reconstructed SVGs from the archived summary data; Node.js, no packages.
import {readFileSync,writeFileSync} from "node:fs";
const dir=new URL("../../figures/mois_v020_turnover_20261211/",import.meta.url);
const source=JSON.parse(readFileSync(new URL("source_data.json",dir),"utf8"));
function renderFigures(source){
 const W=1100,H=455,blue="#305A88",teal="#16836A",orange="#A26C2F",grey="#696D75",ink="#23272D",grid="#E0E4E8";
 const esc=s=>String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;");
 const start=(title,desc)=>[`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-labelledby="t d">`,`<title id="t">${esc(title)}</title><desc id="d">${esc(desc)}</desc>`,`<rect width="${W}" height="${H}" fill="white"/><g font-family="Arial,Helvetica,sans-serif" font-size="15" fill="${ink}">`];
 const finish=o=>o.concat(["</g></svg>",""]).join("\n");
 const line=(x1,y1,x2,y2,stroke=grid,sw=1,style="")=>`<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${stroke}" stroke-width="${sw}" ${style}/>`;
 const label=(x,y,s,opts="")=>`<text x="${x}" y="${y}" ${opts}>${esc(s)}</text>`;
 const dot=(x,y,col,j=0)=>j%2?`<rect x="${x-4}" y="${y-4}" width="8" height="8" fill="${col}"/>`:`<circle cx="${x}" cy="${y}" r="4.5" fill="${col}"/>`;
 const legend=(o,items,x,y)=>{for(let i=0;i<items.length;i++){let [s,c]=items[i];o.push(line(x,y,x+22,y,c,2),dot(x+11,y,c,i),label(x+28,y+5,s,'font-size="13"'));x+=28+s.length*7.7+22;}};
 const a=start("Species replacement and colour contrast","Two panels show recorded full9 species and colour total variation, and full9/fixed7 squared contrast ratios relative to the strict expected value, for five projected lags. All-pair point estimates; no uncertainty bars.");
 let r=source.turnover;const panels=[{x0:80,x1:515,min:0,max:1,ticks:[0,.2,.4,.6,.8,1],title:"a  Species and colour turnover",ytitle:"Mean total variation",keys:["speciesTV","colourTV"],labels:["Species","Full9 colour"],cols:[blue,teal]},{x0:640,x1:1070,min:.98,max:1.16,ticks:[1,1.04,1.08,1.12,1.16],title:"b  Contrast relative to strict expectation",ytitle:"Observed / strict expected Q",keys:["fullQ","fixedQ"],labels:["Full9","Fixed7"],cols:[blue,orange]}];
 for(const p of panels){
   let X=x=>p.x0+(Math.log(x/100)/Math.log(20))*(p.x1-p.x0),Y=y=>350-(y-p.min)/(p.max-p.min)*235;
   a.push(label(p.x0,34,p.title,'font-size="17" font-weight="bold"'),label(p.x0,58,p.ytitle,'font-size="13"'));
   legend(a,p.labels.map((v,i)=>[v,p.cols[i]]),p.x0,86);
   for(const y of p.ticks){let yy=Y(y);a.push(line(p.x0,yy,p.x1,yy,y===1&&p.min>.9?grey:grid,y===1&&p.min>.9?1.4:1,y===1&&p.min>.9?'stroke-dasharray="5 4"':""),label(p.x0-10,yy+5,y.toFixed(p.min>.9?2:1),'text-anchor="end" font-size="13"'));}
   a.push(line(p.x0,115,p.x0,350,ink),line(p.x0,350,p.x1,350,ink));
   for(const z of r){a.push(line(X(z.lag),350,X(z.lag),356,ink),label(X(z.lag),374,String(z.lag),'font-size="13" text-anchor="middle"'));}
   for(let j=0;j<2;j++){let k=p.keys[j],c=p.cols[j];a.push(`<polyline points="${r.map(z=>`${X(z.lag)},${Y(z[k])}`).join(" ")}" fill="none" stroke="${c}" stroke-width="2.2" ${j?'stroke-dasharray="7 4"':""}/>`);
     for(const z of r)a.push(dot(X(z.lag),Y(z[k]),c,j));}
   a.push(label((p.x0+p.x1)/2,400,"Projected lag (km, log scale)",'text-anchor="middle" font-size="14"'));
 }
 a.push(label(80,436,"All-pair point estimates at archived table precision. Pair support varies with lag; no uncertainty bands reconstructed.",'font-size="13" fill="#515963"'));
 const b=start("Absolute contrast growth and between-genus share","Observed, global, genus and strict fixed-count expected changes in pair-mean squared contrast and between-genus shares, on all-pair and common-anchor supports. Point summaries only.");
 const p2=[{x0:220,x1:595,min:0,max:18,ticks:[0,4,8,12,16],title:"a  Absolute contrast growth",label:"Change in mean Q × 1,000",keys:["observed","global","genus","strict"]},{x0:680,x1:1070,min:75,max:100,ticks:[75,80,85,90,95,100],title:"b  Between-genus share of growth",label:"Between-genus share (%)",keys:["B_observed","B_global","B_genus","B_strict"]}];
 const mods=["Observed","Global","Genus","Strict"],cols=[blue,grey,teal,orange];legend(b,mods.map((s,i)=>[s,cols[i]]),220,78);
 source.groups.forEach((z,i)=>{b.push(label(12,132+i*67,z.group,'font-size="14"'));});
 for(const p of p2){let X=v=>p.x0+(v-p.min)/(p.max-p.min)*(p.x1-p.x0);b.push(label(p.x0,34,p.title,'font-size="17" font-weight="bold"'));
 for(const t of p.ticks)b.push(line(X(t),100,X(t),357),label(X(t),377,t,'font-size="13" text-anchor="middle"'));
 for(let i=0;i<source.groups.length;i++){let z=source.groups[i],base=128+i*67;if(i===2)b.push(line(p.x0,base-32,p.x1,base-32,"#C0C5CC"));
  for(let j=0;j<4;j++){let v=z[p.keys[j]],y=base-18+j*12;if(v<p.min||v>p.max)throw Error("out of panel");b.push(`<g><title>${esc(z.group+" "+mods[j]+": "+v)}</title>${dot(X(v),y,cols[j],j)}</g>`);}}
 b.push(line(p.x0,357,p.x1,357,ink),label((p.x0+p.x1)/2,402,p.label,'font-size="14" text-anchor="middle"'));}
 b.push(label(12,436,"Point summaries from the archived tables. High between-genus shares also occur under global exchangeability.",'font-size="13" fill="#515963"'));
 return [finish(a),finish(b)];
}
const [a,b]=renderFigures(source);
writeFileSync(new URL("Fig1_turnover.svg",dir),a);
writeFileSync(new URL("Fig2_taxonomic_null_context.svg",dir),b);
