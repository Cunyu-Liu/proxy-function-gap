import fs from "node:fs/promises";
import {createRequire} from "node:module";
import path from "node:path";
const require = createRequire(import.meta.url);
const {Presentation, PresentationFile} = require("@oai/artifact-tool");
const [evidence, destination] = process.argv.slice(2);
const load = async (...parts) => JSON.parse(await fs.readFile(path.join(evidence,...parts),"utf8"));
const source = await load("results.json");
const genes = ["amacGFP","cgreGFP","ppluGFP2"];
const external = await Promise.all(genes.map(g => load(g,"results.json")));
const pilots = await Promise.all(genes.map(g => load(g,"pilot_summary.json")));
const fixed = await Promise.all(genes.map(g => load(g,"matched_alpha.json")));
const p = Presentation.create({slideSize:{width:1280,height:720}});
const navy="#17374A", teal="#007B72", ink="#253742", muted="#405C69", white="#FFFFFF";
const pct = x => (100*x).toFixed(2)+"%";
const selected = (data,name) => { const a=data.panels[name]; return a.arms[a.selected]; };
function text(s,name,words,x,y,w,h,pt,bold=false,color=ink) {
  const t=s.shapes.add({name,geometry:"textbox",position:{left:x,top:y,width:w,height:h},fill:"none",line:{fill:"none",width:0}});
  t.text=words;
  t.text.style={typeface:"Microsoft YaHei",fontSize:pt+"pt",bold,color,lineSpacing:1.5,verticalAlignment:"middle",insets:0,wrap:"square"};
  return t;
}
function slide(title,sub,notes,sources) {
  const s=p.slides.add();s.background.fill=white;
  text(s,"Title",title,65,35,1150,75,32,true,navy);
  text(s,"Subtitle",sub,66,120,1150,63,18,false,muted);
  s.speakerNotes.text=notes+"\n\n来源\n"+sources;
  return s;
}
function table(s, values, widths, top=210, height=290) {
  const t=s.tables.add({rows:values.length,columns:values[0].length,left:66,top,width:1148,height,columnWidths:widths,values});
  for(let i=0;i<values.length;i++) for(let j=0;j<values[i].length;j++){
    const c=t.getCell(i,j); c.fill=i===0?navy:(i%2?"#EDF4F4":white);
    c.text.style={typeface:"Microsoft YaHei",fontSize:i===0?"17pt":"20pt",bold:i===0,color:i===0?white:ink,lineSpacing:1.5,
                  verticalAlignment:"middle",alignment:j===0?"left":"center"};
  }
  return t;
}
function foot(s,str) {text(s,"Takeaway",str,66,560,1148,96,18,true,teal);}
const a=p.slides.add();a.background.fill=navy;
text(a,"Title","荧光筛查需要测多少个候选？",65,149,1170,110,42,true,white);
text(a,"Subtitle","RGS 的 CTC-Gate 校准实验",68,290,1125,85,29,false,"#93DECA");
text(a,"Context","两项公开研究，四种绿色荧光蛋白",68,400,1110,65,21,false,white);
a.speakerNotes.text="比较同批已测亮度的候选，研究如果先按分数筛选，需要实际测其中多少个。\n\n来源\nSarkisyan et al., Nature 2016. Gonzalez Somermeyer et al., eLife 2022.";
let s=slide("目标是少测候选，同时留下高亮变体","在每个候选池内，将实际亮度排在前 10% 的变体定义为高亮变体。","排名靠前不等于已经找到足够多的高亮样本。两项指标必须一起看。","协议 1e6e658、7079f0a。");
table(s,[["任务","校准用的数据","评价用的数据"],["来源实验","avGFP，一至四阶","16,000 个五阶及以上变体"],["外部复验","三种新骨架，二至四阶","各骨架全部五阶及以上变体"]],[220,430,498],220,240);
foot(s,"验收要求同时满足两项条件：少测至少 10 个百分点，保留至少 90% 的高亮变体。");
s=slide("两个模型各给出一个筛查范围","CTC-Gate 根据校准集中高亮变体的排名，选取较短的筛查前缀。","外部 CNN 完全冻结。岭回归只使用该骨架的野生型和单替换亮度。评分尺度不同不妨碍本研究的秩比较。","main.tex，Methods；scripts/gfp_calibration_order/score.py。");
table(s,[["模型","学习信号","校准时固定的量"],["冻结 CNN","五个模型以标准化亮度的平方误差训练","检查点和集成权重"],["岭回归","位置独热特征，平方损失加 L2 惩罚","正则系数 0.1"]],[225,550,373],205,260);
foot(s,"每组取 1,410 个校准样本。部署池与校准池的突变阶数不同，覆盖率须用实测亮度检验。");
s=slide("avGFP 少测 3,791 个，多漏 19 个高亮变体","同一批 16,000 个测试变体，同一组模型，只改变校准样本的突变阶数。","低阶校准曾用于源 CNN 选模；三阶和四阶来自独立于训练和选模的原排除清单。全量四阶校准改选岭回归。","Sarkisyan et al., Nature 2016；results.json。");
const levels=["original_dev","order3_matched","order4_matched"].map(k=>selected(source,k));
const chartFont={typeface:"Microsoft YaHei",fontSize:21};
s.charts.add("bar",{position:{left:72,top:184,width:1124,height:363},categories:["一至二阶","三阶","四阶"],
  series:[{name:"需测候选占比",values:levels.map(v=>v.prefix/source.n_test),fill:teal},{name:"高亮变体回收率",values:levels.map(v=>v.hits/1600),fill:navy}],
  hasLegend:true,legend:{position:"bottom",textStyle:chartFont},barOptions:{direction:"column",grouping:"clustered",gapWidth:85},
  xAxis:{textStyle:chartFont},yAxis:{min:0,max:1.08,majorUnit:0.25,numberFormatCode:"0%",textStyle:chartFont},
  dataLabels:{showValue:true,position:"outEnd",numberFormatCode:"0.0%",textStyle:{typeface:"Microsoft YaHei",fontSize:18}}});
foot(s,"四阶校准需测 9,305 / 16,000 个候选，回收 1,577 / 1,600 个高亮变体。");
s=slide("三种外部骨架均未同时达到两项门槛","每个骨架比较二阶和四阶校准。测试亮度、模型和样本量在骨架内固定。","amacGFP 的一条高阶序列也出现于来源 CNN 训练集；移除它后仍未达标。三种骨架来自同一项外部研究。","Gonzalez Somermeyer et al., eLife 2022；三份外部 results.json。");
table(s,[["骨架","节省测量（百分点）","四阶校准回收率"],...external.map((r,i)=>{let v=selected(r,"order4_matched");return [genes[i],(r.primary_saving_fraction*100).toFixed(2),pct(v.hits/r.elite)];})],[300,450,398],197,312);
foot(s,"cgreGFP 省下了足够的测量，但漏掉了 347 个高亮变体中的 60 个。其余两种骨架节省不足。");
s=slide("先测目标池的 400 个样本，两种骨架达标","200 次配对抽样。门槛为至少 180 次达到 90% 覆盖，中位总测量比例不超过 80%。","三个骨架的中位总成本均计入 400 次先导测量。相同样本被反复抽到，200 次只说明本库存内的抽样波动。","协议 d6ec7ce；pilot_summary.json 与 matched_alpha.json。");
table(s,[["骨架","门控达标次数","同误差预算的岭回归","门控中位总成本"],...pilots.map((r,i)=>[genes[i],String(r.gate.pass_coverage)+" / 200",String(fixed[i].fixed05_ridge.coverage_count)+" / 200",pct(r.gate.median_total_cost)])],[235,295,350,268],198,310);
foot(s,"事后将岭回归的误差预算对齐至 0.05，三个骨架的中位总成本均与门控相同。");
s=slide("校准能省多少，取决于要筛的是哪一批候选","四种蛋白都测亮度；同一个门槛跨骨架时，节省与漏失的权衡发生变化。","下一项可区分现有解释的证据，是在新批次揭盲前锁定门控和固定岭回归，并记录每一次测量的成本。","来源结果、外部复验及目标池先导对照。");
table(s,[["证据","可支持的结论"],["同一 avGFP 库","四阶校准减少 23.69 个百分点的筛查量，覆盖 98.56%。"],["独立研究的三个骨架","按突变阶数接近目标池来校准，未稳定复现联合收益。"],["计入先导测量后","两个骨架达标；固定岭回归在相同误差预算下也达标。"]],[325,823],200,300);
foot(s,"待讨论的问题：在全新的荧光批次，先测 400 个样本的成本能否由节省的测量抵消？");
await (await PresentationFile.exportPptx(p)).save(destination);
