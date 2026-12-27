'use strict';

(() => {
  const $ = id=>document.getElementById(id);
  const {poses,poseAt,matmul,mul,makeModel,verify}=geometry;
  const canvas=$('model'), stage=$('stage'), proof=$('proof');
  const clamp=(x,min=0,max=1)=>Math.min(max,Math.max(min,x));
  const lerp=(a,b,t)=>a+(b-a)*t;
  const smooth=t=>t*t*(3-2*t);
  const icon=name=>'<svg class="icon" aria-hidden="true"><use href="#'+name+'"/></svg>';
  const colors=['#396ef8','#15bda4','#ffb634','#fb6354','#9064ee'];
  const expressions=['x, y, z','y, z, x','z, x, y','−x − 1, 1 − y, z','x + 1, −z, y − 1'];
  const gem=`<svg class="gem" viewBox="0 0 32 36" aria-hidden="true">
    <path fill="currentColor" d="M16 1 31 16 16 35 1 16Z"/>
    <path fill="white" opacity=".29" d="M16 1 1 16l12 5Z"/>
    <path fill="#061941" opacity=".26" d="m1 16 12 5 3 14Z"/>
    <path fill="#0b1956" opacity=".12" d="m13 21 18-5-15 19Z"/>
    <path fill="none" stroke="white" opacity=".9" stroke-width=".85" d="M16 1 13 21l3 14M1 16l12 5 18-5"/>
  </svg>`;
  const model=makeModel(prototypeCenters);
  const report=verify(prototypeCenters);
  const interior=bands.verify(interiorData.masks);
  const drawBands=makeBandRenderer($('band-model'),interior.owners,colors);
  let usingBands=true;
  let draw;
  canvas.addEventListener('webglcontextlost',event=>event.preventDefault());
  canvas.addEventListener('webglcontextrestored',()=>{
    draw=makeRenderer(canvas,model,colors);
    invalidate();
  });
  const reduced=window.matchMedia('(prefers-reduced-motion: reduce)');
  const all=31;
  const defaultYaw=.285, defaultPitch=.24, cutPitch=.525;
  let w=0,h=0,frameId=0,previous=0,animation=null,demo=null;
  let mask=all, mode='whole', spinning=false, cut=0, isTop=false, aligned=false;
  let detail=false, baseSize=1;
  let lastAngle, gestures=new Map(), pinchStart;
  const view={yaw:defaultYaw,pitch:defaultPitch,zoom:1,panX:0,panY:0,spread:0,placement:1};
  const rows=[],labels=[],shadows=[],axes=[];
  const duration=12500;

  // Populate both views from the same table of transforms.
  poses.forEach(({name},i)=>{
    const row=document.createElement('div');
    const contents=gem+'<span class="math">'+name+'</span><span class="expr">('+
      expressions[i].replace(/[xyz]/g,s=>'<i>'+s+'</i>')+')</span>';
    row.className='part';
    row.style.setProperty('--part',colors[i]);
    row.innerHTML='<button class="pick">'+contents+'</button><button class="visibility"></button>';
    const [pick,eye]=row.children;
    pick.addEventListener('click',()=>show(mask===(1<<i)?all:1<<i));
    eye.addEventListener('click',()=>show(mask^(1<<i)));
    $('parts').append(row);
    rows.push({row,pick,eye});
    const formula=document.createElement('div');
    formula.style.setProperty('--part',colors[i]);
    formula.innerHTML=contents;
    $('transforms').append(formula);
    const label=document.createElement('span');
    label.textContent=name;
    $('captions').append(label);
    labels.push(label);
    const shadow=document.createElement('i');
    $('shadows').append(shadow);
    shadows.push(shadow);
  });

  function downloadLink(id,base64,type) {
    const bytes=Uint8Array.from(atob(base64),c=>c.charCodeAt(0));
    $(id).href=URL.createObjectURL(new Blob([bytes],{type}));
  }
  downloadLink('seed-download',interiorData.seed,'application/octet-stream');
  downloadLink('checker-download',interiorData.checker,'text/x-python');
  const data=new Blob([JSON.stringify(prototypeCenters)],{type:'application/json'});
  $('proof-download').href=URL.createObjectURL(data);
  $('download-data').addEventListener('click',()=>$(usingBands?'seed-download':'proof-download').click());
  const validation=$('band-verification');
  validation.className='verification';
  validation.innerHTML=icon('check')+'<span>逐带核验通过 · '+interior.targets.toLocaleString('en-US')+' 个排名与带号组合，0 遗漏，0 重复，0 越界</span>';
  $('support-count').textContent=interior.support.toLocaleString('en-US');
  $('face-components').textContent=interior.components;
  function setEdition() {
    usingBands=$('edition').value==='inside';
    document.body.classList.toggle('legacy',!usingBands);
    if (!usingBands && (detail || view.zoom>5)) {
      finishAnimation();
      detail=false;
      Object.assign(view,{panX:0,panY:0,zoom:1});
    }
    $('download-data').title=usingBands?'下载内部连通版的原始证书 seed5.z':'下载整胞体版的双倍中心坐标（JSON）';
    $('proof-edition').textContent=$('edition').selectedOptions[0].textContent;
    $('status').textContent='当前构造为'+$('proof-edition').textContent;
    if (!usingBands && !draw) draw=makeRenderer(canvas,model,colors);
    invalidate();
  }
  $('edition').onchange=setEdition;
  for (const key of ['x','y']) {
    const slider=$('band-'+key);
    slider.oninput=()=>{
      const value=slider.valueAsNumber;
      $('band-'+key+'-value').textContent=value;
      $('cross-section').style.setProperty('--'+key,(value-1)*100/6+'%');
    };
    slider.oninput();
  }
  const verification=$('verification');
  verification.className='verification'+(report.ok?'':' error');
  verification.innerHTML=report.ok ? icon('check')+'<span>当前数据验证通过 · '+report.total.toLocaleString('en-US')+' 个中心，0 遗漏，0 重复，0 越界</span>' : '当前数据未通过验证，请检查原型清单。';
  $('components').textContent='页面用整数顶点核对，得到 '+report.components+' 个连通分量。';
  $('proof-open').onclick=()=>{
    proof.showModal();
    proof.querySelector('article').scrollTop=0;
  };
  proof.addEventListener('click',e=>{
    if (e.target!==proof) return;
    const r=proof.getBoundingClientRect();
    if (e.clientX<r.left || e.clientX>r.right || e.clientY<r.top || e.clientY>r.bottom) proof.close();
  });
  proof.onclose=()=>invalidate();

  function updateRows() {
    $('show-all').disabled=mask===all;
    rows.forEach(({row,pick,eye},i)=>{
      const name=poses[i].name;
      const on=!!(mask&(1<<i)), solo=mask===(1<<i);
      row.classList.toggle('off',!on);
      row.classList.toggle('solo',solo);
      pick.setAttribute('aria-pressed',solo);
      pick.title=solo?'恢复全部分块':'单独查看 '+name;
      pick.setAttribute('aria-label',pick.title+'，坐标变换 ('+expressions[i]+')');
      eye.setAttribute('aria-pressed',on);
      eye.disabled=solo;
      eye.title=solo?'至少保留一个分块':(on?'隐藏 ':'显示 ')+name;
      eye.setAttribute('aria-label',eye.title);
      eye.innerHTML=icon(on?'eye':'closed');
    });
  }

  function show(newMask) {
    if (!newMask) return;
    if (demo) endDemo();
    mask=newMask;
    updateRows();
    const names=poses.filter((_,i)=>mask&(1<<i)).map(x=>x.name);
    $('status').textContent=mask===all?'显示全部五个分块':'当前显示 '+names.join('、');
    if (names.length===1 && mode==='apart') setMode('whole');
    invalidate();
  }
  $('show-all').onclick=()=>show(all);

  function updateControls() {
    for (const tab of $('modes').children) tab.setAttribute('aria-pressed',!demo && mode===tab.dataset.mode);
    $('apart-bar').hidden=!!demo || mode!=='apart';
    $('cut-bar').hidden=!!demo || mode!=='slice';
    $('demo-bar').hidden=!demo;
    stage.classList.toggle('adjusting',!!demo || mode!=='whole');
    $('align-parts').setAttribute('aria-pressed',aligned);
    $('top-view').setAttribute('aria-pressed',isTop);
    $('spin').setAttribute('aria-pressed',spinning);
    $('spin').title=spinning?'停止旋转':'自动旋转';
    $('demo').innerHTML=icon(demo?'close':'play')+'<span>'+(demo?'结束演示':'播放全等演示')+'</span>';
    $('height-text').textContent='z = '+cut;
    $('distance-text').textContent=$('distance').value+'%';
  }

  function animate(values,ms=650) {
    animation={from:{...view},values,start:performance.now(),ms};
    if (reduced.matches) finishAnimation();
    invalidate();
  }
  function finishAnimation() {
    if (!animation) return;
    Object.assign(view,animation.values);
    animation=null;
  }
  function setMode(next) {
    if (demo) endDemo();
    if (next===mode) return;
    finishAnimation();
    const wasSlice=mode==='slice';
    mode=next; aligned=false; isTop=false; detail=false;
    const target={spread:mode==='apart'?1:0,placement:1,zoom:1,panX:0,panY:0};
    if (mode==='apart') {
      if (!(mask&(mask-1))) { mask=all; updateRows(); }
      $('distance').value=100;
    }
    if (mode==='slice') {
      cut=0; $('height').value=0;
      target.pitch=cutPitch;
      view.spread=0;
    } else if (wasSlice) target.pitch=defaultPitch;
    animate(target);
    updateControls();
  }
  for (const tab of $('modes').children) tab.onclick=()=>setMode(tab.dataset.mode);
  $('distance').oninput=e=>{
    finishAnimation();
    const spread=Number(e.target.value)/100;
    if (aligned && spread<1) { aligned=false; view.placement=1; }
    view.spread=spread;
    updateControls();
    invalidate();
  };
  $('align-parts').onclick=()=>{
    finishAnimation();
    aligned=!aligned;
    $('distance').value=100;
    animate({spread:1,placement:aligned?0:1},950);
    updateControls();
  };
  $('height').oninput=e=>{
    cut=Number(e.target.value);
    $('height-text').textContent='z = '+cut;
    invalidate();
  };
  $('top-view').onclick=()=>{
    finishAnimation();
    spinning=false;
    isTop=!isTop;
    if (isTop) lastAngle={yaw:view.yaw,pitch:view.pitch};
    animate(isTop?{yaw:Math.round(view.yaw/(2*Math.PI))*2*Math.PI,pitch:Math.PI/2}:lastAngle,500);
    updateControls();
  };
  $('spin').onclick=()=>{
    finishAnimation();
    if (view.zoom>5) { resetView(); finishAnimation(); }
    spinning=!spinning;
    if (spinning) isTop=false;
    updateControls();
    invalidate();
  };
  function maxZoom() {
    return usingBands && !demo && mode!=='apart' ? 256 : 5;
  }
  function zoomTo(value,pointer=null) {
    finishAnimation();
    detail=false;
    const zoom=clamp(value,.45,maxZoom());
    const ratio=zoom/view.zoom;
    const box=canvas.getBoundingClientRect();
    const x=pointer ? pointer.x-box.left-w/2+(w<=560?7:0) : 0;
    const y=pointer ? pointer.y-box.top-h/2-(mode==='whole'?3:0) : 0;
    view.panX=ratio*view.panX+(1-ratio)*x;
    view.panY=ratio*view.panY+(1-ratio)*y;
    view.zoom=zoom;
    panBy(0,0);
  }
  // In the outward flag with fractional order (2,1,3,0) the barycentric
  // point (3/8,3/8,1/4,0) lies on the boundary between bands 3 and 4.
  const detailPoint=[6.875,6.375,6.75];
  function focusDetail() {
    if (view.zoom>5 || detail) { resetView(); return; }
    finishAnimation();
    show(all);
    spinning=false;
    detail=true;
    view.yaw=Math.PI/4;
    view.pitch=Math.asin(1/Math.sqrt(3));
    view.panX=view.panY=0;
    animate({zoom:clamp(3*Math.min(w,h)/baseSize,60,220)},780);
    updateControls();
  }
  $('detail').onclick=focusDetail;
  function resetView() {
    finishAnimation();
    spinning=isTop=detail=false;
    view.yaw-=Math.round((view.yaw-defaultYaw)/(2*Math.PI))*2*Math.PI;
    animate({yaw:defaultYaw,pitch:mode==='slice' ? cutPitch : defaultPitch,zoom:1,panX:0,panY:0},440);
    updateControls();
  }
  $('zoom-in').onclick=()=>zoomTo(view.zoom*1.2);
  $('zoom-out').onclick=()=>zoomTo(view.zoom/1.2);
  $('reset-view').onclick=resetView;

  // Timeline positions the five copies side by side, then applies the inverse
  // motions. Sliding a separated copy is a visual aid, not a physical cut.
  function sampleDemo() {
    const seconds=demo.t/1000;
    const phase=(start,end)=>smooth(clamp((seconds-start)/(end-start)));
    view.spread=phase(.35,2.45)-phase(9.4,11.6);
    view.placement=1-phase(3.05,5.4)+phase(6.95,9.05);
    const text=seconds<3.05?'将五个分块移开，保留各自的朝向':
      seconds<5.4?'逆向旋转和平移，逐一对齐原型':
      seconds<6.95?'五份形状和大小完全相同':
      seconds<9.4?'分别施加五个刚体变换':
      seconds<11.6?'把五个分块放回原位':'五份恰好拼成正八面体';
    if ($('demo-caption').textContent!==text) $('demo-caption').textContent=text;
    $('time').value=Math.round(demo.t/duration*1000);
  }
  function startDemo() {
    finishAnimation();
    mode='whole';
    spinning=aligned=isTop=detail=false;
    mask=all;
    demo={t:0,paused:false};
    Object.assign(view,{zoom:1,panX:0,panY:0,yaw:defaultYaw,pitch:defaultPitch});
    updateRows();
    updateControls();
    sampleDemo();
    pauseDemo(false);
    if (window.matchMedia('(max-width: 900px)').matches) stage.scrollIntoView({block:'start',behavior:reduced.matches?'instant':'smooth'});
    invalidate();
  }
  function pauseDemo(paused) {
    demo.paused=paused;
    const btn=$('pause-demo');
    btn.setAttribute('aria-label',paused?'继续':'暂停');
    btn.innerHTML=icon(paused?'play':'pause');
    invalidate();
  }
  function endDemo() {
    demo=null;
    view.spread=0;
    view.placement=1;
    updateControls();
    invalidate();
  }
  $('demo').onclick=()=>demo?endDemo():startDemo();
  $('pause-demo').onclick=()=>pauseDemo(!demo.paused);
  $('close-demo').onclick=endDemo;
  $('time').oninput=e=>{
    pauseDemo(true);
    demo.t=duration*Number(e.target.value)/1000;
    sampleDemo();
    invalidate();
  };

  // Focus mode also works from a local file in browsers where the native
  // fullscreen API isn't provided. Keep the controls inside the same element.
  function focusMode(on) {
    stage.classList.toggle('maximized',on);
    document.body.classList.toggle('maximized',on);
    const button=$('fullscreen');
    button.innerHTML=icon(on?'shrink':'expand');
    button.title=on?'退出全屏':'全屏';
    button.setAttribute('aria-label',button.title);
    document.querySelector('.site-header').inert=on;
    document.querySelector('.panel').inert=on;
    invalidate();
  }
  $('fullscreen').onclick=async()=>{
    if (document.fullscreenElement===stage) await document.exitFullscreen();
    else if (stage.classList.contains('maximized')) focusMode(false);
    else {
      if (stage.requestFullscreen) {
        try { await stage.requestFullscreen(); return; } catch { /* use CSS focus mode */ }
      }
      focusMode(true);
    }
  };
  document.addEventListener('fullscreenchange',()=>focusMode(document.fullscreenElement===stage));
  document.addEventListener('keydown',e=>{
    if (proof.open || e.key!=='Escape') return;
    if (stage.classList.contains('maximized') && !document.fullscreenElement) focusMode(false);
    else if (demo) endDemo();
  });
  function rotate(dx,dy) {
    finishAnimation();
    if (spinning || isTop) {
      spinning=isTop=false;
      updateControls();
    }
    detail=false;
    view.yaw-=dx;
    view.pitch=clamp(view.pitch+dy,-Math.PI/2,Math.PI/2);
    invalidate();
  }
  canvas.onkeydown=e=>{
    if (e.ctrlKey || e.metaKey || e.altKey) return;
    const keyActions={
      ArrowRight:()=>rotate(.12,0),ArrowLeft:()=>rotate(-.12,0),
      ArrowUp:()=>rotate(0,-.12),ArrowDown:()=>rotate(0,.12),
      '0':resetView,'+':$('zoom-in').onclick,'=':$('zoom-in').onclick,'-':$('zoom-out').onclick,
      ' ':()=>demo?pauseDemo(!demo.paused):$('spin').click()
    };
    if (Object.hasOwn(keyActions,e.key)) { e.preventDefault(); keyActions[e.key](); }
  };
  canvas.onwheel=e=>{
    if (e.metaKey) return;
    e.preventDefault();
    const dy=e.deltaY*(e.deltaMode===1?18:e.deltaMode===2?200:1);
    zoomTo(view.zoom*Math.exp(-clamp(dy,-120,120)*.0018),e);
  };
  canvas.oncontextmenu=e=>e.preventDefault();
  const pinch=()=>{
    const [a,b]=gestures.values();
    return {d:Math.hypot(a.x-b.x,a.y-b.y),x:(a.x+b.x)/2,y:(a.y+b.y)/2};
  };
  canvas.onpointerdown=e=>{
    canvas.setPointerCapture(e.pointerId);
    gestures.set(e.pointerId,{x:e.clientX,y:e.clientY});
    if (gestures.size===2) pinchStart=pinch();
    canvas.classList.add('dragging');
  };
  function panBy(dx,dy) {
    detail=false;
    view.panX=clamp(view.panX+dx,-w*view.zoom*.46,w*view.zoom*.46);
    view.panY=clamp(view.panY+dy,-h*view.zoom*.46,h*view.zoom*.46);
    invalidate();
  }
  canvas.onpointermove=e=>{
    const p=gestures.get(e.pointerId);
    if (!p) return;
    const dx=e.clientX-p.x,dy=e.clientY-p.y;
    p.x=e.clientX; p.y=e.clientY;
    if (gestures.size===2) {
      const now=pinch();
      if (pinchStart.d>0) zoomTo(view.zoom*now.d/pinchStart.d,pinchStart);
      panBy(now.x-pinchStart.x,now.y-pinchStart.y);
      pinchStart=now;
    } else if (view.zoom>5 || e.shiftKey || (e.buttons&2)) panBy(dx,dy);
    else if (gestures.size===1) rotate(dx*.008,dy*.008);
  };
  canvas.onlostpointercapture=e=>{
    gestures.delete(e.pointerId);
    if (!gestures.size) canvas.classList.remove('dragging');
    if (gestures.size===2) pinchStart=pinch();
  };

  // The rows of this matrix are the camera's right, up and eye vectors.
  function camera(yaw,pitch) {
    const c=Math.cos(yaw),s=Math.sin(yaw),u=Math.cos(pitch),v=Math.sin(pitch);
    return [[-s,c,0],[-c*v,-s*v,u],[c*u,s*u,v]];
  }
  const palette=['#e56563','#12a782','#4577e9'];
  palette.forEach((color,i)=>{
    const g=document.createElementNS('http://www.w3.org/2000/svg','g');
    g.setAttribute('color',color);
    g.innerHTML='<path stroke="currentColor" stroke-width="1.8"/><circle r="3.2" fill="currentColor"/><text fill="currentColor">'+'XYZ'[i]+'</text>';
    $('axes').append(g);
    axes.push(g);
  });
  $('axes').insertAdjacentHTML('beforeend','<circle cx="47" cy="47" r="3.4" fill="#72819a"/>');
  function updateAxes(camera) {
    axes.forEach((group,i)=>{
      const [line,point,letter]=group.children;
      const dx=31*camera[0][i],dy=-31*camera[1][i],r=Math.hypot(dx,dy);
      group.style.visibility=r<2?'hidden':'visible';
      line.setAttribute('d','M47 47l'+dx+' '+dy);
      point.setAttribute('cx',47+dx);
      point.setAttribute('cy',47+dy);
      letter.setAttribute('x',47+dx*(1+12/(r||1)));
      letter.setAttribute('y',47+dy*(1+12/(r||1)));
    });
  }

  function render() {
    if (!w || !h) return;
    const cameraBasis=camera(view.yaw,view.pitch);
    updateAxes(cameraBasis);
    const visible=[0,1,2,3,4].filter(i=>mask&(1<<i));
    const count=visible.length;
    const small=w<=560, short=h<435, tiled=view.spread;
    const rowSize=count===5 && h<w+142 ? 3 : 2;
    const rows=Math.ceil(count/rowSize);
    const bottom=tiled>0 || mode==='slice' || demo;
    // Leave the right-hand zoom controls clear on narrow phone screens.
    const inset=small ? lerp(7,short?21:5,tiled) : 0;
    const big=Math.max(45,Math.min(h*.735,small?Math.min(w*.77,w-100):w*.83,
      h-(short ? 123 : small ? 138 : 171)));
    baseSize=big/40;
    if (detail) {
      view.panX=-geometry.dot(cameraBasis[0],detailPoint)*baseSize*view.zoom+inset;
      view.panY=geometry.dot(cameraBasis[1],detailPoint)*baseSize*view.zoom-3;
    }
    const centerX=w/2+view.panX-inset;
    const centerY=h/2+view.panY+(bottom?0:3);
    const availableWidth=w-(small && short ? 102 : 84);
    const availableHeight=h-(short ? 143 : small ? 154 : 190);
    const smallD=Math.max(14,Math.min(availableWidth/rowSize,availableHeight/rows-24));
    const diameter=lerp(big,smallD,tiled)*view.zoom;
    const outerOnly=mask===all && tiled===0 && view.placement===1;
    const items=[];
    const showLabels=tiled>.88;
    shadows.forEach((s,i)=>{
      s.hidden=true;
      labels[i].hidden=true;
    });
    visible.forEach((index,k)=>{
      const row=Math.floor(k/rowSize), cols=Math.min(rowSize,count-row*rowSize);
      const col=k%rowSize-(cols-1)/2;
      const x=centerX+col*(smallD+10)*tiled*view.zoom;
      const y=centerY+((row-(rows-1)/2)*(smallD+28)-13)*tiled*view.zoom;
      const pose=poseAt(index,view.placement);
      const basis=matmul(cameraBasis,pose.matrix), shift=mul(cameraBasis,pose.shift);
      items.push({index,basis,shift,x,y,size:diameter/40,relief:outerOnly?0:.93,
        outline:outerOnly ? .54 : clamp(diameter/1300,.045,.33)});
      if (showLabels) {
        const label=labels[index];
        label.hidden=false;
        label.style.left=x+'px';
        label.style.top=y+diameter*.48+10+'px';
        label.style.opacity=clamp((tiled-.88)/.12);
      }
      if (view.zoom<2 && mode!=='slice' && (k===0 || tiled>0)) {
        const shadow=shadows[index];
        const lowest=Math.max(...cameraBasis[1].map(Math.abs));
        shadow.hidden=false;
        shadow.style.left=x+'px';
        shadow.style.top=y+diameter*(lowest/2+.032)+'px';
        shadow.style.width=diameter*.64+'px';
        shadow.style.height=diameter*.08+'px';
        shadow.style.opacity=(1-.65*tiled)*(k===0?1:tiled);
      }
    });
    const height=mode==='slice'?cut:null;
    if (usingBands) drawBands(w,h,items,height,tiled===0 && view.placement===1,cameraBasis,mask);
    else draw(w,h,items,height,outerOnly);
    const deep=view.zoom>5;
    $('detail').hidden=!!demo || mode!=='whole';
    const action=deep || detail?'返回全貌':'放大分带';
    if ($('detail').getAttribute('aria-label')!==action) {
      $('detail').innerHTML=icon(deep || detail?'reset':'lens')+'<span>'+action+'</span>';
      $('detail').setAttribute('aria-label',action);
      $('detail').title=action;
    }
    $('guide').hidden=!!demo || mode!=='whole' || deep;
    $('zoom-guide').hidden=mode!=='whole' || !deep;
    if (deep) $('zoom-label').textContent=Math.round(view.zoom)+' ×';
    stage.classList.toggle('enlarged',view.zoom>1.6);
    $('zoom-in').disabled=view.zoom>=maxZoom();
    $('zoom-out').disabled=view.zoom<=.45;
  }

  function invalidate() {
    if (!frameId) frameId=requestAnimationFrame(tick);
  }
  function tick(now) {
    frameId=0;
    const dt=previous?clamp(now-previous,0,70):0;
    previous=now;
    if (animation) {
      const t=smooth(clamp((now-animation.start)/animation.ms));
      for (const [key,value] of Object.entries(animation.values)) view[key]=lerp(animation.from[key],value,t);
      if (t>=1) finishAnimation();
    }
    if (!proof.open) {
      if (spinning) view.yaw+=dt*.00031;
      if (demo && !demo.paused) {
        demo.t+=dt;
        if (demo.t>=duration) endDemo(); else sampleDemo();
      }
    }
    render();
    if (!proof.open && (spinning || animation || (demo && !demo.paused))) invalidate();
    else previous=0;
  }
  new ResizeObserver(([entry])=>{
    w=entry.contentRect.width;
    h=entry.contentRect.height;
    invalidate();
  }).observe(stage);
  updateRows();
  updateControls();
  setEdition();
})();
