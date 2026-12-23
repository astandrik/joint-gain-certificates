"""Static, offline Russian reading companion. Includes aggregate counts only."""
from pathlib import Path
import csv,json,sys
from fractions import Fraction as F

root=Path(__file__).resolve().parents[1]
def rows(name):
    with (root/'results'/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def make():
    groups={}
    for r in rows('segments'):
        group=groups.setdefault(r['trial'],{})
        v=[int(r[k]) for k in ('start_L','start_H','end_L','end_H','test_above','test_n','control_below','control_n')]
        group.setdefault(r['N'],[]).append(v)
    sizes=rows('sizes')
    slopes={}
    for r in rows('slopes'):
        slopes.setdefault(r['cost']+r['trial'],[]).append([int(r['slope']),float(F(r['weight']))])
    roots={r['omit']:float(F(r['first_nonpositive_signed'])) for r in rows('sensitivity') if r['delay']==r['tol']=='3'}
    for i in range(1,len(sizes)+1):
        for t in [4,5,6]:
            g=groups[str(t)]
            obj=g[str(min(i,max(map(int,g))))]
            gain=sum((c-a)*(F(ax,x)+F(by,y)-1) for a,b,c,d,ax,x,by,y in obj)
            assert gain==F(sizes[i-1]['trial'+str(t)])
    return dict(censor=rows("prefix"),groups=groups,rates=roots,costs=slopes,sizes=[[float(F(r[k])) for k in ('trial4','trial5','trial6','mean')] for r in sizes])


template="""<!doctype html>
<html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Совместный выигрыш в сроке жизни и движении</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f4f5f2;color:#163448;font:16px/1.52 system-ui,-apple-system,sans-serif}main{max-width:1040px;margin:auto;padding:30px 30px 60px}header{border-top:3px solid #006d68;padding:14px 0 8px}.kicker{font-size:12px;letter-spacing:.08em;text-transform:uppercase;font-weight:670;color:#006a64}h1,h2{font-family:Georgia,serif;letter-spacing:-.035em;font-weight:500;line-height:1.13}h1{font-size:clamp(32px,4vw,47px);max-width:880px;margin:18px 0}h2{font-size:27px;margin:0 0 12px}p{margin:8px 0 15px}small,.muted{color:#506674;font-size:.9rem}.intro{max-width:82ch}.biggrid{display:grid;grid-template-columns:1fr 1fr;gap:18px;margin:15px 0}.box{background:white;padding:22px 25px;border:1px solid #d6e1df;border-radius:10px;margin-bottom:16px;min-width:0}.biggrid .box{margin-bottom:0}.label{display:flex;justify-content:space-between;align-items:center;gap:10px;flex-wrap:wrap;font-weight:550}.num,td,output{font-variant-numeric:tabular-nums}.num{font-size:29px;font-weight:560;line-height:1.22;margin-top:7px}output{font-weight:710;color:#00665f}.good{color:#006961}.warm{color:#ac4017}select,button{font:inherit;font-size:.89rem;background:white;border:1px solid #a7bfbe;color:inherit;border-radius:6px;padding:6px 11px}button{cursor:pointer}button:hover{background:#eaf7f2}input[type=range]{width:100%;accent-color:#007b72;margin:19px 0;height:20px}table{width:100%;font-size:15px;border-collapse:collapse;text-align:right;white-space:nowrap}td,th{padding:9px 10px;border-bottom:1px solid #dde4e6}th{font-size:13px;font-weight:600;color:#3c5564}th:first-child,td:first-child{padding-left:1px;text-align:left}tfoot{font-weight:650}.scroll{overflow:auto;margin-top:15px}.equation{background:#f0f6f6;padding:13px 17px;border-radius:5px;font-size:16px;margin:16px 0;overflow-wrap:anywhere}svg{width:100%;display:block;overflow:visible}svg text{font:11px system-ui;fill:#526979}.reading{display:grid;grid-template-columns:1fr 1fr;gap:10px;margin:12px 0}.notice{border-left:3px solid #006c62;margin:10px 0 0;padding:1px 0 1px 14px}.notice p{margin:0 0 4px}.nav{display:flex;gap:8px;flex-wrap:wrap}footer{padding:5px 0}button:focus-visible,input:focus-visible,select:focus-visible{outline:3px solid #bc5c22;outline-offset:3px}@media(max-width:740px){main{padding:18px 12px 36px}.biggrid{grid-template-columns:1fr} .box{padding:16px}input{max-width:100%}.num{font-size:24px}th,td{padding:8px 6px}.reading{gap:14px}}
</style></head>
<body><main><header><div class="kicker">Частный черновик &nbsp; / &nbsp; Приложение к статье &nbsp; / &nbsp; 23 декабря 2026</div>
<h1>Какой выигрыш возможен сразу по сроку жизни и движению?</h1>
<p class="intro">В каждой паре сравниваем срок жизни и число дней нормального движения. Меньшая из двух разностей показывает, сколько дней прибавилось сразу по обоим показателям. Сопоставление между группами неизвестно. Граница учитывает самый неблагоприятный вариант. У двух прибавок могут быть разные календарные даты.</p>
<div class="muted">C. elegans · daf-2(e1370) и N2 · 25 °C · без карбенициллина · 223 записи · опыты 4–6</div><p class="notice">Это самый сильный из 30 изученных примеров по основным показателям. При расчёте каждая из трёх серий имеет одинаковый вес. Показатели относятся к этой выборке и заданным допускам.</p></header>
<div class="biggrid">
<section class="box"><h2>Сколько нужно отрезков?</h2><p>В этой части отрицательные разности обнуляются. Каждый отрезок позволяет проверить часть общей оценки по двум подсчётам.</p>
<label for="n" class="label">Лимит на один опыт <output id="nLabel"></output></label>
<input id="n" type="range" min="1" max="22" value="3">
<div class="nav"><button data-n="1">1</button><button data-n="3">3</button><button data-n="11">11</button><button data-n="22">22</button></div>
<div class="reading"><div><div id="ave" class="num good"></div><small>дней подтверждено</small></div><div><div id="pct" class="num"></div><small>от полной границы</small></div></div>
<p class="muted">Среднее по трём опытам с равными весами. Полная граница после округления равна 11,35 дня.</p>
</section>
<section class="box"><h2>Как растёт граница</h2><div id="plot"></div><div id="comment" class="muted"></div></section></div>
<section class="box"><div class="label"><h2>Проверка по двум подсчётам</h2>
<label>Показать <select id="trial"><option value="4">Опыт 4</option><option value="5">Опыт 5</option><option value="6">Опыт 6</option></select></label></div>
<p>В каждой точке сначала указан срок жизни, затем длительность движения. В группе daf-2 считаем записи, где оба показателя не ниже конца отрезка. В контроле считаем записи, где оба показателя не выше начала.</p>
<div id="example" class="equation"></div>
<div class="scroll"><table><thead><tr><th>Начало → конец</th><th>Длина, дни</th><th>daf-2</th><th>N2</th><th>Вклад, дни</th></tr></thead><tbody id="cert"></tbody><tfoot><tr><td id="count" colspan="4"></td><td id="sum"></td></tr></tfoot></table></div>
<p class="muted">Отрезки идут по возрастанию обеих координат. Поэтому их вклады можно сложить для любого сопоставления. Сумма рассчитана до округления.</p></section>
<section class="box"><div class="label"><h2>Что меняет исключение наблюдений</h2><select id="omit" aria-label="Состав опытов"><option value="0">Все три опыта</option><option value="4">Без опыта 4</option><option value="5">Без опыта 5</option><option value="6">Без опыта 6</option></select></div>
<p>В этом расчёте мы не используем накопленную длительность движения у выбывших. Лимита на число отрезков нет. Из обеих групп в каждом опыте исключается одна и та же доля статистического веса. Выбор исключаемых записей для каждой оценки наиболее неблагоприятный.</p>
<label for="r" class="label">Исключаемая доля <output id="rLabel"></output></label>
<input id="r" type="range" min="0" max="50" step="0.1" value="0">
<div class="reading"><div><div id="gain" class="num good"></div><small>дней при обнулении проигрышей</small></div><div><div id="net" class="num warm"></div><small>дней с учётом проигрышей</small></div></div>
<div class="notice"><p id="root"></p><small>Значения приведены на исходную массу. Дробная доля веса и удаление целой строки с перерасчётом среднего дают разные задачи.</small></div></section>
<section class="box"><h2>Что известно о движении до выбытия?</h2>
<p>У 17 из 223 животных наблюдение прекратилось. К этому моменту исследователи записали от 4 до 25 дней движения. Здесь сравниваются две модели заполнения. В первой мы отбрасываем эти сведения. Во второй предполагаем, что в таблице действительно указаны накопленные дни к последней встрече, с погрешностью до трёх дней.</p>
<p class="muted">Значения в днях рассчитаны до исключений. В последней колонке указана наименьшая доля пропуска, при которой оценка с учётом проигрышей становится неположительной. Ни один из двух ползунков не меняет эту таблицу.</p>
<div class="scroll"><table><thead><tr><th>Опыты</th><th>Учёт движения</th><th>Без потерь, дни</th><th>С потерями, дни</th><th>Порог</th></tr></thead><tbody id="condition"></tbody></table></div>
<p>Учёт предыдущих измерений повышает оценку. При обоих подходах исключение опыта 4 делает её уязвимее. Эти доли относятся к статистическому весу, который можно делить. Сам факт выбытия ещё не означает смерть.</p></section>
<footer class="muted">Поисковый пересчёт данных Zhang и Gems, Nature Communications (2026), DOI 10.1038/s41467-026-71780-7. Горизонт 120 дней, допуск задержки регистрации смерти 3 дня и отклонения длительности движения ±3 дня. Для выбывших допускается широкий диапазон. Это детерминированные границы на заданных данных. Они не оценивают долю животных с причинным эффектом, ускорение восстановления или эффект у людей. Страница работает локально без сетевых запросов.</footer>
</main>
<script id="data" type="application/json">__VALUES__</script>
<script>
const by=id=>document.getElementById(id), data=JSON.parse(by("data").textContent);
const f=(n,d=2)=>n.toLocaleString("ru-RU",{minimumFractionDigits:d,maximumFractionDigits:d});
const ctr=(x,y)=>"("+x+", "+y+")";
function series(){
 const n=+by('n').value,t=by('trial').value,chart=data.sizes, last=chart[chart.length-1][3];
 by('nLabel').textContent=n; by('ave').textContent=f(chart[n-1][3]); by('pct').textContent=f(chart[n-1][3]/last*100)+"%";
 const g=data.groups[t],items=g[Math.min(n,Math.max(...Object.keys(g).map(Number)))];
 let sum=0,html='';
 items.forEach(([u,v,i,j,a,x,b,y],idx)=>{
 const val=(i-u)*(a/x+b/y-1);sum+=val;
 if(!idx) by('example').textContent="Первый вклад равен "+(i-u)+" × ("+a+"/"+x+" + "+b+"/"+y+" − 1) = "+f(val,4)+" дня.";
 html+='<tr><td>'+ctr(u,v)+' → '+ctr(i,j)+'</td><td>'+(i-u)+'</td><td>'+a+'/'+x+'</td><td>'+b+'/'+y+'</td><td>'+f(val,4)+'</td></tr>';
 });
 if(Math.abs(sum-chart[n-1][+t-4])>1e-8)throw Error("Invalid sum");
 by('cert').innerHTML=html;by('sum').textContent=f(sum,4);
 by('count').textContent="Итого за опыт "+t+" · использовано отрезков "+items.length;
 const X=i=>35+i*15.6,Y=y=>190-13.5*y;
 const pts=chart.map((row,i)=>X(i)+','+Y(row[3])).join(' ');
 let svg='<svg role="img" aria-label="Подтверждённые дни по числу отрезков" viewBox="0 0 390 227"><text x="5" y="13">Дни</text>';
 for(let y=0;y<=12;y+=3)svg+='<text x="22" y="'+(Y(y)+4)+'" text-anchor="end">'+y+'</text><path d="M31 '+Y(y)+'H370" stroke="#dbe6e5"/>';
 for(const i of [0,4,10,15,21])svg+='<text x="'+X(i)+'" y="207" text-anchor="middle">'+(i+1)+'</text>';
 svg+='<polyline points="'+pts+'" fill="none" stroke="#006a69" stroke-width="2.6"/>';
 chart.forEach((row,i)=>{svg+='<circle fill="'+(i==n-1?'#b5481d':'#006a69')+'" cx="'+X(i)+'" cy="'+Y(row[3])+'" r="'+(i==n-1?5.8:2.4)+'"/>'});
 svg+='<text text-anchor="middle" x="196" y="224">Число отрезков</text></svg>';by('plot').innerHTML=svg;
 by('comment').textContent='Чтобы получить 95% полной оценки, достаточно 11 отрезков на опыт. Разница с полной оценкой при текущем лимите составляет '+f(last-chart[n-1][3])+' дн.';
}
function sensitivity(){
 const r=+by('r').value/100,omt=by('omit').value;
 by('rLabel').textContent=f(100*r,1)+'%';
 const calc=type=>{
 let total=0,nt=0;
 for(let i=4;i<=6;i++)if(i!==+omt){
   let left=1-r;
   for(const [s,weight] of data.costs[type+i]){
     const amt=Math.min(left,weight);
     total+=s*amt;left-=amt;
   }
   nt++;
 }
 return total/nt;
 };
 by('gain').textContent=f(calc('gain')); by('net').textContent=f(calc('signed'));
 by('root').textContent='Граница с учётом проигрышей впервые достигает нуля при исключении '+f(100*data.rates[omt],3)+'% веса.';
}
for(const el of [by('trial'),by('n')])el.addEventListener('input',series);
for(const el of [by('r'),by('omit')])el.addEventListener('input',sensitivity);
for(const el of document.querySelectorAll('button[data-n]'))el.onclick=()=>{by('n').value=el.dataset.n;series()};
const fraction=txt=>String(txt).split('/').map(Number).reduce((x,y)=>x/y);
by('condition').innerHTML=['0','4'].map(om=>data.censor.filter(row=>row.omit===om).map(row=>
'<tr><td>'+(om==='0'?'4–6':'5–6')+'</td><td>'+(row.model==='broad'?'Без прежних данных':'С прежними данными')+'</td><td>'+f(fraction(row.positive))+'</td><td>'+f(fraction(row.signed))+'</td><td>'+f(100*fraction(row.first_nonpositive_signed),3)+'%</td></tr>').join('')).join('');
series();sensitivity();
</script></body></html>
"""
if __name__=='__main__':
    p=Path(sys.argv[1])
    with p.open('x',encoding='utf-8') as out:
        out.write(template.replace('__VALUES__',json.dumps(make(),separators=(',',':'))))

