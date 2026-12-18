// Reproduce Fig3 from the full-precision source table (Node.js, no packages).
import {readFileSync,writeFileSync} from "node:fs";
const dir=new URL("../../figures/mois_moisture_partition_20261211/",import.meta.url);
const lines=readFileSync(new URL("Fig3_source_data.csv",dir),"utf8").trim().split(/\r?\n/);
const cols=lines.shift().split(",");
const rows=lines.map(line=>Object.fromEntries(line.split(",").map((v,i)=>[cols[i],i<3?v:Number(v)])));
function plotSvg(rows){
 const palette={total:"#305A88",genus_mass:"#16836A",range_affinity_within_genus:"#A26C2F",strict_residual:"#626872"};
 const esc=x=>String(x).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;");
 const groups=[["BHL","photo","BHL — photographs"],["BHL","external","BHL — botanical text"],["Baseflor","photo","Baseflor — photographs"],["Baseflor","external","Baseflor — botanical text"]];
 const panels=[{left:232,right:639,min:-1,max:6,ticks:[-1,0,1,2,3,4,5,6],title:"a  Observed and genus-composition slopes",comps:["total","genus_mass"],labels:["Observed","Genus composition"]},{left:710,right:1110,min:-2,max:2.5,ticks:[-2,-1,0,1,2],title:"b  Within-genus components",comps:["range_affinity_within_genus","strict_residual"],labels:["Range breadth and affinity","Strict residual"]}];
 const out=['<svg xmlns="http://www.w3.org/2000/svg" width="1140" height="460" viewBox="0 0 1140 460" role="img" aria-labelledby="title desc">','<title id="title">Rainfall-associated white-flower composition partition</title>','<desc id="desc">Four matched cohort-source rows, points and conditional 95% cluster intervals, in percentage points per doubling of one plus annual rainfall. The Baseflor photograph row has zero-inclusive observed and genus intervals.</desc>','<rect width="1140" height="460" fill="white"/>','<g font-family="Arial,Helvetica,sans-serif" font-size="16" fill="#242424">'];
 for(const [i,[c,s,label]] of groups.entries()){let y=136+i*65;out.push(`<text x="16" y="${y+5}" font-size="15">${esc(label)}</text>`);}
 for(const p of panels){
  const x=v=>p.left+(v-p.min)/(p.max-p.min)*(p.right-p.left);
  out.push(`<text x="${p.left}" y="35" font-weight="bold" font-size="17">${esc(p.title)}</text>`);
  for(let i=0;i<2;i++){let lx=p.left+i*(p.right-p.left)/2;out.push(`<line x1="${lx}" x2="${lx+20}" y1="76" y2="76" stroke="${palette[p.comps[i]]}" stroke-width="2"/>`);
  if(i===0)out.push(`<circle cx="${lx+10}" cy="76" r="4.4" fill="${palette[p.comps[i]]}"/>`);else out.push(`<rect x="${lx+6}" y="72" width="8" height="8" fill="${palette[p.comps[i]]}"/>`);
  out.push(`<text x="${lx+25}" y="81" font-size="13">${esc(p.labels[i])}</text>`);}
  for(const t of p.ticks){out.push(`<line x1="${x(t)}" x2="${x(t)}" y1="103" y2="365" stroke="${t===0?"#6C727A":"#E5E7EA"}" stroke-width="${t===0?1.5:1}" ${t===0?'stroke-dasharray="5 4"':""}/>`,`<text x="${x(t)}" y="388" text-anchor="middle" font-size="14">${t}</text>`);}
  for(let i=0;i<groups.length;i++){let [c,s]=groups[i];if(i===2)out.push(`<line x1="${p.left}" x2="${p.right}" y1="${136+i*65-32.5}" y2="${136+i*65-32.5}" stroke="#CDD2D7"/>`);
    for(let j=0;j<2;j++){let co=p.comps[j],d=rows.find(r=>r.cohort===c&&r.source===s&&r.component===co);
     if(!d||d.low_doubling<p.min||d.high_doubling>p.max)throw Error("Plot CI outside panel");
     const y=136+i*65+(j===0?-9:9),xl=x(d.low_doubling),xh=x(d.high_doubling),xx=x(d.beta_doubling),col=palette[co];
     out.push(`<g><title>${esc(c+" "+s+" "+co+" "+d.beta_doubling.toFixed(4)+" ["+d.low_doubling.toFixed(4)+", "+d.high_doubling.toFixed(4)+"]")}</title><line x1="${xl}" x2="${xh}" y1="${y}" y2="${y}" stroke="${col}" stroke-width="2.1"/><line x1="${xl}" x2="${xl}" y1="${y-4}" y2="${y+4}" stroke="${col}" stroke-width="1.5"/><line x1="${xh}" x2="${xh}" y1="${y-4}" y2="${y+4}" stroke="${col}" stroke-width="1.5"/>${j===0?`<circle cx="${xx}" cy="${y}" r="4.7" fill="${col}"/>`:`<rect x="${xx-4.4}" y="${y-4.4}" width="8.8" height="8.8" fill="${col}"/>`}</g>`);
    }
  }
  out.push(`<text x="${(p.left+p.right)/2}" y="414" text-anchor="middle" font-size="15">Change in white-species proportion (percentage points)</text>`);
 }
 out.push('<text x="232" y="441" font-size="13" fill="#5B6066">Per doubling of (1 + annual precipitation in mm); conditional cluster-robust 95% intervals. Panel scales differ.</text>','</g></svg>');
 return out.join("\n")+"\n";
}
writeFileSync(new URL("Fig3_moisture_genus_partition.svg",dir),plotSvg(rows));
