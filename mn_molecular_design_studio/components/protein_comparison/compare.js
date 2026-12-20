(() => {
  'use strict';
  const byId = id => document.getElementById(id);
  const {models,rows} = JSON.parse(byId('comparison-data').textContent);
  const palette = ['#177963','#426eaa','#915d27','#875e98'];
  const letters = 'ABCD';
  const element = (tag,className,text) => {
    const node = document.createElement(tag);
    if (className) node.className = className;
    if (text !== undefined) node.textContent = text;
    return node;
  };
  document.documentElement.style.setProperty('--count',models.length);
  const badge = index => {
    const node = element('span','badge',letters[index]);
    node.style.setProperty('--accent',palette[index]);
    return node;
  };

  // Each view has its own bounds and starting center. Applying the absolute
  // camera of a translated or differently sized model would lose its partner.
  const cameras = [];
  let applying = false;
  let leader;
  function follow(source) {
    if (applying || !byId('link').checked) return;
    applying = true;
    try {
      const current = source.viewer.getView();
      const zoom = source.viewer.getPerceivedDistance() / source.distance;
      for (const target of cameras) {
        if (target === source) continue;
        const view = current.slice();
        for (let i=0; i<3; i++) {
          view[i] = target.home[i] + (current[i]-source.home[i]) * target.distance/source.distance;
        }
        view[3] = target.home[3] + target.distance * (1-zoom);
        target.last = view;
        target.viewer.setView(view);
      }
    } finally { applying = false; }
  }
  function watch(viewer) {
    const home = viewer.getView();
    const camera = {viewer,home,last:home,distance:viewer.getPerceivedDistance()};
    cameras.push(camera);
    viewer.setViewChangeCallback(view=>{
      if (applying || view.every((v,i)=>Math.abs(v-camera.last[i]) < 1e-8)) return;
      camera.last = view;
      leader = camera;
      follow(camera);
    });
  }
  byId('link').addEventListener('change',()=>{
    if (leader) follow(leader);
  });
  byId('reset').addEventListener('click',()=>{
    applying = true;
    try {
      for (const camera of cameras) {
        camera.last = camera.home;
        camera.viewer.setView(camera.home);
      }
      leader = null;
    } finally { applying = false; }
  });

  const chains = new Map();
  function setup(view,model,index) {
    const viewer = $3Dmol.createViewer(view,{backgroundColor:'#fbfcfd',antialias:true});
    viewer.addModel(model.pdb,'pdb');
    const atoms = viewer.selectedAtoms({});
    if (!atoms.length) throw new Error('Empty structure');
    for (const {chain} of atoms) {
      if (!chains.has(chain)) chains.set(chain,palette[chains.size%palette.length]);
    }
    const trace = atoms.every(atom=>atom.atom==='CA');
    function style() {
      const colorfunc = byId('chains').checked ? atom=>chains.get(atom.chain) : ()=>palette[index];
      viewer.setStyle({},trace ? {sphere:{radius:0.65,colorfunc}} : {cartoon:{colorfunc,thickness:0.3}});
      viewer.setStyle({hetflag:true},{stick:{radius:0.15}});
      viewer.setStyle({resn:['HOH','DOD','WAT']},{});
      viewer.render();
    }
    style();
    viewer.zoomTo();
    viewer.render();
    watch(viewer);
    byId('chains').addEventListener('change',style);
    view.dataset.ready='true';
  }

  models.forEach((model,index)=>{
    const card = element('article');
    card.style.setProperty('--accent',palette[index]);
    const heading = element('div','model');
    const title = element('div','title');
    title.append(badge(index),element('span','',model.name));
    heading.append(title,element('div','subtitle',model.description));
    heading.title = model.name+' · '+model.description+' · '+model.id;
    const viewport = element('div','viewport');
    const view = element('div','viewer');
    view.setAttribute('aria-label','3D view '+letters[index]+' · '+model.name);
    viewport.append(view);
    const run = element('div','run',model.run ? 'Run · '+model.run : 'Run unavailable');
    run.title = run.textContent;
    card.append(heading,viewport,run);
    byId('views').append(card);
    const column = element('th');
    column.scope = 'col';
    column.title = heading.title;
    const siblings = models.filter(other=>other.name===model.name);
    const detail = model.description.split(' · ').slice(1).join(' · ');
    column.append(badge(index),siblings.length > 1 ? detail || model.description : model.name);
    byId('columns').append(column);
    try {
      if (!model.pdb) throw new Error('Unavailable');
      setup(view,model,index);
    } catch {
      view.replaceChildren();
      viewport.append(element('p','error',model.error || '3D rendering unavailable. Saved measurements are shown below.'));
    }
  });
  const link = byId('link');
  if (cameras.length < 2) {
    link.checked = false;
    link.disabled = true;
  }
  byId('chains').disabled = byId('reset').disabled = !cameras.length;

  const table = byId('metrics');
  const search = byId('search');
  const common = byId('common');
  function filter() {
    const query = search.value.toLowerCase().trim();
    let count = 0;
    for (const row of table.rows) {
      row.hidden = !row.dataset.search.includes(query) || (common.checked && row.dataset.shared !== 'true');
      if (!row.hidden) count++;
    }
    byId('count').textContent = count+' of '+rows.length;
    byId('empty').hidden = count > 0;
    byId('empty').textContent = rows.length ? 'No matching measurements.' : 'No measurements linked to these models.';
  }
  for (const row of rows) {
    const tr = element('tr');
    const name = element('th');
    name.scope = 'row';
    name.title = row.source+' · '+row.field;
    if (row.source !== 'Native') name.append(element('span','source',row.source));
    name.append(row.label);
    tr.append(name);
    tr.dataset.search = (row.source+' '+row.label+' '+row.field).toLowerCase();
    tr.dataset.shared = String(row.values.every(value=>value !== null));
    for (const value of row.values) {
      const cell = element('td',value === null ? 'absent' : '',value ?? '—');
      tr.append(cell);
    }
    table.append(tr);
  }
  search.addEventListener('input',filter);
  common.addEventListener('change',filter);
  filter();
})();
