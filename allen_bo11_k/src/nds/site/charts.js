// shared SVG chart helpers for the plan pages (all marks coloured from theme tokens)
var NS='http://www.w3.org/2000/svg';
// mini-LaTeX for SVG text: x_a, x_{ab}, x^T, x^{2} -> real sub/superscripts (tspans); everything else is literal
function texInto(e,txt,fs){
  var re=/([_^])(\{[^}]*\}|[^\s{])/g,pos=0,m,sh=0;
  function add(t,dy,small){if(!t)return;var ts=document.createElementNS(NS,'tspan');ts.textContent=t;if(small)ts.setAttribute('font-size',(fs*0.72).toFixed(1));ts.setAttribute('dy',dy.toFixed(1));e.appendChild(ts);}
  while((m=re.exec(txt))){
    add(txt.slice(pos,m.index),-sh,false);sh=0;
    var body=m[2].charAt(0)==='{'?m[2].slice(1,-1):m[2],d=m[1]==='_'?fs*0.26:-fs*0.36;
    add(body,d,true);sh=d;pos=re.lastIndex;
  }
  add(txt.slice(pos),-sh,false);
}
function el(tag,attrs,txt){var e=document.createElementNS(NS,tag);for(var k in attrs)e.setAttribute(k,attrs[k]);
  if(txt!=null){if(tag==='text'&&typeof txt==='string'&&/[_^]/.test(txt))texInto(e,txt,parseFloat(attrs['font-size'])||12);else e.textContent=txt;}return e;}
function nice(v){var p=Math.pow(10,Math.floor(Math.log10(v)));var m=v/p;return (m<=1?1:m<=2?2:m<=5?5:10)*p;}
function fmt(v){return Math.abs(v)<1e-9?'0':(Math.abs(v)<0.01?v.toFixed(3):v.toFixed(2));}
function median(a){a=a.filter(function(v){return v!=null;}).slice().sort(function(x,y){return x-y;});var n=a.length;return n?(n%2?a[(n-1)/2]:(a[n/2-1]+a[n/2])/2):null;}
function fmtp(p){return p<0.001?'< 0.001':p.toFixed(3);}

// paired dot-lines: labels = column names, rows = per-subject arrays (null = missing)
function paired(host,labels,rows,o){
  var W=o.W||420,H=290,L=54,R=W-14,T=16,B=240,lo=o.lo,hi=o.hi,nc=labels.length,col=o.col||'var(--v1)';
  var X=function(i){return L+46+(nc>1?i/(nc-1):0)*(R-L-92);};
  var Y=function(v){return B-(Math.max(lo,Math.min(hi,v))-lo)/(hi-lo)*(B-T);};
  var s=el('svg',{'class':'plot',viewBox:'0 0 '+W+' '+H,role:'img','aria-label':o.aria||''});
  o.ticks.forEach(function(t){s.appendChild(el('line',{x1:L,x2:R,y1:Y(t),y2:Y(t),'class':t===0?'ax':'gr'}));s.appendChild(el('text',{x:L-7,y:Y(t)+4,'text-anchor':'end','font-size':12,'class':'mu'},t));});
  s.appendChild(el('line',{x1:L,x2:L,y1:T,y2:B,'class':'ax'}));
  s.appendChild(el('text',{transform:'translate(14 '+((T+B)/2)+') rotate(-90)','text-anchor':'middle','font-size':13,'class':'mu'},o.ylab));
  rows.forEach(function(r){
    for(var i=1;i<nc;i++){if(r[i-1]!=null&&r[i]!=null)s.appendChild(el('line',{x1:X(i-1),y1:Y(r[i-1]),x2:X(i),y2:Y(r[i]),stroke:col,'stroke-width':1,'stroke-opacity':.3}));}
    r.forEach(function(v,i){if(v==null)return;var clip=v<lo||v>hi;s.appendChild(el('circle',{cx:X(i),cy:Y(v),r:clip?3.6:2.6,fill:clip?'var(--surface)':col,stroke:col,'stroke-width':clip?1.4:0,'fill-opacity':clip?1:.55}));});
  });
  var med=labels.map(function(_,i){return median(rows.map(function(r){return r[i];}));});
  s.appendChild(el('path',{d:med.map(function(v,i){return (i?'L':'M')+X(i)+','+Y(v);}).join(''),fill:'none',stroke:'var(--ink)','stroke-width':3.5}));
  med.forEach(function(v,i){s.appendChild(el('circle',{cx:X(i),cy:Y(v),r:5,fill:'var(--ink)'}));s.appendChild(el('text',{x:X(i)+(i===nc-1?-9:9),y:Y(v)-9,'text-anchor':i===nc-1?'end':'start','font-size':13,'font-weight':600},(o.mfmt||fmt)(v)));});
  labels.forEach(function(lb,i){s.appendChild(el('text',{x:X(i),y:B+20,'text-anchor':'middle','font-size':13.5},lb));});
  if(o.sub)labels.forEach(function(lb,i){if(o.sub[i])s.appendChild(el('text',{x:X(i),y:B+38,'text-anchor':'middle','font-size':12,'class':'mu'},o.sub[i]));});
  host.appendChild(s);
}

// grouped bars: cats = x labels, series = [{name, col, vals}] ; values 0..1 shown as %
function bars(host,cats,series,o){
  var W=o.W||440,H=270,L=46,R=W-10,T=34,B=226,nc=cats.length,ns=series.length;
  var gw=(R-L)/nc,bw=Math.min(22,(gw-18)/ns);
  var Y=function(v){return B-v*(B-T);};
  var s=el('svg',{'class':'plot',viewBox:'0 0 '+W+' '+H,role:'img','aria-label':o.aria||''});
  [0,.25,.5,.75,1].forEach(function(t){s.appendChild(el('line',{x1:L,x2:R,y1:Y(t),y2:Y(t),'class':t?'gr':'ax'}));s.appendChild(el('text',{x:L-6,y:Y(t)+4,'text-anchor':'end','font-size':12,'class':'mu'},Math.round(t*100)+'%'));});
  cats.forEach(function(c,i){
    var x0=L+i*gw+(gw-ns*bw)/2;
    series.forEach(function(se,j){var v=se.vals[i];s.appendChild(el('rect',{x:x0+j*bw,y:Y(v),width:bw-2,height:B-Y(v),fill:se.col}));
      s.appendChild(el('text',{x:x0+j*bw+(bw-2)/2,y:Y(v)-4,'text-anchor':'middle','font-size':10.5,'class':'mu'},Math.round(v*100)));});
    s.appendChild(el('text',{x:L+i*gw+gw/2,y:B+19,'text-anchor':'middle','font-size':13},c));
  });
  var lx=L;series.forEach(function(se){s.appendChild(el('rect',{x:lx,y:6,width:12,height:12,fill:se.col}));s.appendChild(el('text',{x:lx+17,y:16,'font-size':12.5},se.name));lx+=se.name.length*12.5+40;});
  s.appendChild(el('text',{x:(L+R)/2,y:H-6,'text-anchor':'middle','font-size':13,'class':'mu'},o.xlab));
  host.appendChild(s);
}

// horizontal strip: rows = [{a, vals, med, note, hi}] ; hi = highlight colour row
function strip(host,rows,o){
  var W=o.W||460,rh=30,T=12,L=o.L||58,R=W-(o.RR||104),H=T+rows.length*rh+44,lo=o.lo,hi=o.hi;
  var X=function(v){return L+(Math.max(lo,Math.min(hi,v))-lo)/(hi-lo)*(R-L);};
  var s=el('svg',{'class':'plot',viewBox:'0 0 '+W+' '+H,role:'img','aria-label':o.aria||''});
  var yb=T+rows.length*rh;
  o.ticks.forEach(function(t){s.appendChild(el('line',{x1:X(t),x2:X(t),y1:T,y2:yb,'class':t===0?'ax':'gr'}));s.appendChild(el('text',{x:X(t),y:yb+17,'text-anchor':'middle','font-size':12,'class':'mu'},t));});
  s.appendChild(el('text',{x:(L+R)/2,y:H-6,'text-anchor':'middle','font-size':13,'class':'mu'},o.xlab));
  rows.forEach(function(r,i){
    var y=T+i*rh+rh/2,c=r.col||'var(--muted)';
    s.appendChild(el('text',{x:L-8,y:y+5,'text-anchor':'end','font-size':13.5,'font-weight':r.col?700:400,style:r.col?'fill:'+r.col:''},r.a));
    (r.vals||[]).forEach(function(v,k){var j=((k*37)%11)/10-0.5;var clip=v<lo||v>hi;s.appendChild(el('circle',{cx:X(v),cy:y+j*12,r:clip?3.4:2.6,fill:clip?'var(--surface)':c,stroke:c,'stroke-width':clip?1.3:0,'fill-opacity':clip?1:.5}));});
    if(r.med!=null){s.appendChild(el('line',{x1:X(r.med),x2:X(r.med),y1:y-11,y2:y+11,stroke:'var(--ink)','stroke-width':3.5}));}
    if(r.note)s.appendChild(el('text',{x:R+10,y:y+5,'font-size':12.5,'class':r.col?'':'mu','font-weight':r.col?600:400},r.note));
  });
  host.appendChild(s);
}

// ---- paper-style panels
// axis spec: {lo,hi,log,ticks,label,fmt}
function scaler(a,p0,p1){var f=a.log?function(v){return Math.log10(v);}:function(v){return v;};var l=f(a.lo),h=f(a.hi);
  return function(v){if(a.log&&v<=0)v=a.lo;var c=Math.max(l,Math.min(h,f(v)));return p0+(c-l)/(h-l)*(p1-p0);};}
function frame(o){
  var W=o.W||360,H=o.H||270,L=o.L||56,R=W-(o.R||14),T=o.T||(o.title?30:14),B=H-46;
  var X=scaler(o.x,L,R),Y=scaler(o.y,B,T);
  var s=el('svg',{'class':'plot',viewBox:'0 0 '+W+' '+H,role:'img','aria-label':o.aria||o.title||''});
  if(o.title)s.appendChild(el('text',{x:L,y:16,'font-size':14,'font-weight':700},o.title));
  if(o.panel)s.appendChild(el('text',{x:4,y:16,'font-size':15,'font-weight':700},o.panel));
  (o.y.ticks||[]).forEach(function(t){s.appendChild(el('line',{x1:L,x2:R,y1:Y(t),y2:Y(t),'class':'gr'}));s.appendChild(el('text',{x:L-6,y:Y(t)+4,'text-anchor':'end','font-size':12,'class':'mu'},o.y.fmt?o.y.fmt(t):t));});
  (o.x.ticks||[]).forEach(function(t){s.appendChild(el('line',{x1:X(t),x2:X(t),y1:B,y2:B+4,'class':'ax'}));s.appendChild(el('text',{x:X(t),y:B+17,'text-anchor':'middle','font-size':12,'class':'mu'},o.x.fmt?o.x.fmt(t):t));});
  s.appendChild(el('line',{x1:L,x2:R,y1:B,y2:B,'class':'ax'}));s.appendChild(el('line',{x1:L,x2:L,y1:T,y2:B,'class':'ax'}));
  s.appendChild(el('text',{x:(L+R)/2,y:H-8,'text-anchor':'middle','font-size':13,'class':'mu'},o.x.label));
  s.appendChild(el('text',{transform:'translate(14 '+((T+B)/2)+') rotate(-90)','text-anchor':'middle','font-size':13,'class':'mu'},o.y.label));
  return {s:s,X:X,Y:Y,L:L,R:R,T:T,B:B};
}
function line(f,xs,ys,a){var d='';xs.forEach(function(x,i){if(ys[i]==null||isNaN(ys[i]))return;d+=(d?'L':'M')+f.X(x).toFixed(1)+','+f.Y(ys[i]).toFixed(1);});
  f.s.appendChild(el('path',{d:d,fill:'none',stroke:a.col,'stroke-width':a.w||2.5,'stroke-dasharray':a.dash||'none','stroke-linecap':'round'}));}
function band(f,xs,lo,hi,col){var d='';xs.forEach(function(x,i){d+=(i?'L':'M')+f.X(x).toFixed(1)+','+f.Y(hi[i]).toFixed(1);});
  for(var i=xs.length-1;i>=0;i--)d+='L'+f.X(xs[i]).toFixed(1)+','+f.Y(lo[i]).toFixed(1);
  f.s.appendChild(el('path',{d:d+'Z',fill:col,'fill-opacity':.18,stroke:'none'}));}
function label(f,x,y,txt,a){a=a||{};f.s.appendChild(el('text',{x:f.X(x)+(a.dx||0),y:f.Y(y)+(a.dy||0),'text-anchor':a.anchor||'start','font-size':a.size||12.5,'font-weight':a.bold===false?400:600,style:'fill:'+(a.col||'var(--ink)')},txt));}
function dot(f,x,y,a){f.s.appendChild(el('circle',{cx:f.X(x),cy:f.Y(y),r:a.r||3,fill:a.fill||a.col,stroke:a.col,'stroke-width':a.sw||0,'fill-opacity':a.op==null?1:a.op}));}
function range(a,b,n){var r=[];for(var i=0;i<n;i++)r.push(a+(b-a)*i/(n-1));return r;}
function lrange(a,b,n){return range(Math.log10(a),Math.log10(b),n).map(function(v){return Math.pow(10,v);});}
