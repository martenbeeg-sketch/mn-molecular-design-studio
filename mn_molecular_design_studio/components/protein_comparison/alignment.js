(() => {
  'use strict';
  const byId = id => document.getElementById(id);
  const {models,reference,overlay} = JSON.parse(byId('comparison-data').textContent);
  const colors = ['#177963','#426eaa','#915d27','#875e98'];
  const letters = 'ABCD';
  const create = (tag,parent,text,cls) => {
    const node = document.createElement(tag);
    if (text !== undefined) node.textContent = text;
    if (cls) node.className = cls;
    parent.append(node);
    return node;
  };
  const chainTitle = (model,i) => letters[i]+' · '+(model.chain || '—');
  const label = (model,i) => letters[i]+' · '+model.name+(i===reference ? ' (reference)' : '');
  const siteAt = (model,j) => model.sites[model.columns[j]];
  const length = models[reference].columns.length;
  const differences = [];
  const views = new Set();
  const tracks = [];
  let current = -1;

  function select(index,scroll=true) {
    if (index<0 || index>=length) return;
    if (current>=0) for (const track of tracks) track[current].classList.remove('active');
    current = index;
    const selection = byId('selection');
    selection.replaceChildren();
    create('span',selection,'Column '+(index+1)+' / '+length);
    models.forEach((model,i)=>{
      tracks[i][index].classList.add('active');
      const site = siteAt(model,index);
      const desc = !site ? 'Gap' : site.label+(site.ca===null ? ' (no Cα)' : '');
      create('b',selection,'Model '+letters[i]+' · '+desc).style.setProperty('--accent',colors[i]);
      const layer = model.layer;
      if (!layer) return;
      const {viewer,atoms} = layer;
      if (layer.marker) viewer.removeShape(layer.marker);
      layer.marker = null;
      const atom = site && atoms.get(site.ca);
      if (atom && !layer.hidden) {
        layer.marker = viewer.addSphere({center:{x:atom.x,y:atom.y,z:atom.z},radius:1.75,color:'#ffb423'});
      }
    });
    for (const view of views) view.render();
    if (scroll) {
      const strip = byId('sequence');
      const cell = tracks[reference][index];
      const width = strip.clientWidth;
      const left = cell.getBoundingClientRect().left-strip.getBoundingClientRect().left;
      if (left<95 || left+cell.offsetWidth>width) strip.scrollLeft+=left-width/2;
    }
  }

  function buildTrack(parent) {
    const article = create('article',parent);
    return {article, mount:()=>create('div',article,undefined,'viewer')};
  }
  function viewerAt(container) {
    const viewer = $3Dmol.createViewer(container,{backgroundColor:'#fbfcfd',antialias:true});
    views.add(viewer);
    return viewer;
  }
  const legend = byId('legend');
  legend.hidden = !overlay;
  document.body.classList.toggle('separate',!overlay);
  const shared = overlay ? buildTrack(byId('models')) : null;
  let joint;
  models.forEach((model,i)=>{
    const card = shared || buildTrack(byId('models'));
    const heading = overlay ? create('div',legend,undefined,'legend-row') : create('div',card.article,undefined,'model');
    heading.style.setProperty('--accent',colors[i]);
    const tag = create('label',heading);
    let box;
    if (overlay) {
      box = create('input',tag);
      box.type = 'checkbox';
      box.checked = !model.error;
      box.disabled = !!model.error;
    }
    const title = create('span',tag,label(model,i));
    title.style.color = colors[i];
    title.title = model.description;
    create('div',heading,model.description+' · Chain '+(model.chain || '—'),overlay ? 'detail' : 'subtitle');
    if (model.rmsd !== undefined) {
      create('div',heading,model.pairs+' / '+models[reference].sites.length+
        ' reference Cα · RMSD '+model.rmsd.toFixed(2)+' Å','detail');
    }
    if (model.error) {
      create('div',heading,model.error,'bad');
      return;
    }
    try {
      const viewer = overlay ? (joint ||= viewerAt(card.mount())) : viewerAt(card.mount());
      const group = viewer.addModel(model.pdb,'pdb');
      const atoms = new Map(group.selectedAtoms({}).map(atom=>[atom.serial,atom]));
      if (!atoms.size) throw Error('Empty model');
      const mapping = new Map();
      model.columns.forEach((pos,j)=>{
        if (pos!==null) for (const id of model.sites[pos].serials) mapping.set(id,j);
      });
      const trace = [...atoms.values()].every(atom=>atom.atom==='CA');
      const color = colors[i];
      for (const atom of atoms.values()) atom.inChain = mapping.has(atom.serial);
      function style() {
        const only = byId('only').checked;
        group.setStyle({},{});
        group.setStyle(only ? {predicate:a=>a.inChain} : {},trace ? {sphere:{radius:0.65,color}} :
          {cartoon:{color,thickness:0.3,opacity:overlay && i!==reference ? 0.74 : 1}});
        if (!only) group.setStyle({hetflag:true},{stick:{radius:0.14,color}});
        group.setStyle({resn:['HOH','DOD','WAT']},{});
      }
      style();
      byId('only').addEventListener('change',style);
      group.setClickable({predicate:a=>a.inChain},true,atom=>{
        if (mapping.has(atom.serial)) select(mapping.get(atom.serial));
      });
      model.layer = {viewer,atoms};
      if (box) box.addEventListener('change',()=>{
        model.layer.hidden = !box.checked;
        if (box.checked) group.show(); else group.hide();
        if (current>=0) select(current,false); else viewer.render();
      });
      heading.dataset.ready='true';
    } catch {
      if (box) box.disabled=true;
      create('div',heading,'3D view unavailable. The sequence is shown below.','bad');
    }
  });
  const reset = () => {
    for (const viewer of views) { viewer.zoomTo(byId('only').checked ? {predicate:a=>a.inChain} : {}); viewer.render(); }
  };
  reset();
  byId('reset').addEventListener('click',reset);
  byId('only').addEventListener('change',reset);

  const strip = byId('sequence');
  const ruler = create('div',strip,undefined,'track');
  create('strong',ruler,'Column');
  for (let j=0;j<length;j++) {
    create('span',ruler,j===0 || (j+1)%10===0 ? j+1 : '','tick');
    const aa = siteAt(models[reference],j)?.aa;
    if (models.some(model=>model.sites.length && siteAt(model,j)?.aa!==aa)) differences.push(j);
  }
  const changed = new Set(differences);
  models.forEach((model,i)=>{
    const line = create('div',strip,undefined,'track');
    line.style.setProperty('--accent',colors[i]);
    create('strong',line,chainTitle(model,i)).title = label(model,i);
    const cells = [];
    for (let j=0;j<length;j++) {
      const site = siteAt(model,j);
      const cell = create('button',line,site?.aa || '–',!site ? 'gap' : changed.has(j) ? 'changed' : '');
      cell.tabIndex=-1;
      cell.title=letters[i]+' · '+(site?.label || 'Gap')+' · column '+(j+1);
      cell.setAttribute('aria-label',cell.title);
      cells.push(cell);
    }
    line.addEventListener('click',e=>{
      if (e.target.tagName==='BUTTON') select(cells.indexOf(e.target));
    });
    tracks.push(cells);
  });
  strip.addEventListener('keydown',e=>{
    if (!['ArrowLeft','ArrowRight'].includes(e.key)) return;
    e.preventDefault();
    select(current<0 ? 0 : current+(e.key==='ArrowRight' ? 1 : -1));
  });
  for (const [id,direction] of [['previous',-1],['next',1]]) {
    byId(id).disabled = !differences.length;
    byId(id).addEventListener('click',()=>{
      const stops = direction===1 ? differences : [...differences].reverse();
      select(stops.find(n=>direction*(n-current)>0) ?? stops[0]);
    });
  }
  byId('selection').textContent = differences.length+' differing columns · Amber marks differences. A dash marks a gap.';
  const notes = byId('notes');
  notes.textContent = 'Observed residues only. Each chain is aligned to '+letters[reference]+'. '+
    (overlay ? 'The fit uses paired Cα positions. RMSD describes this fit only.' : '3D views use the original coordinates.');
  if (models.some(model=>model.ambiguous)) {
    create('span',notes,' Several sequence alignments tie. Showing the first.','bad');
  }
})();
