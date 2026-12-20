/* ProteinScope navigation is local to one verified BinderScope document. */
function renderProteinSections({data, byId, element, lookup, bindResidues, label, rounded, finite, confidenceColor}) {
  const details = data.details || {};
  const recorded = new Set(details.recorded || []);
  const overview = byId('section-overview');
  const properties = byId('section-properties');
  const context = byId('section-context');
  const binder = data.residues.B;
  const summary = details.hotspot_summary || {};
  const known = value => value !== null && value !== undefined && value !== '';
  const join = parts => parts.filter(known).join(' · ');
  const status = value => String(value || 'Not recorded').replaceAll('_',' ');
  const metric = (value, unit='', precision=1) => finite(value) ? rounded(value,precision) + unit : null;
  const count = (n,word,plural=word+'s') => n+' '+(n===1 ? word : plural);
  const mappedName = id => lookup.has(id) ? label(id) + ' (' + lookup.get(id).author + ')' : 'Unmapped';
  const note = (node,text) => node.append(element('p','muted',text));

  function changeSection(name) {
    for (const button of document.querySelectorAll('[data-section]')) {
      const active = name === button.dataset.section;
      button.setAttribute('aria-selected',String(active));
      button.tabIndex = active ? 0 : -1;
      byId(button.getAttribute('aria-controls')).hidden = !active;
    }
  }
  const buttons = [...document.querySelectorAll('[data-section]')];
  buttons.forEach((button,index)=>{
    button.addEventListener('click',()=>changeSection(button.dataset.section));
    button.addEventListener('keydown',event=>{
      const next = {ArrowRight:index+1,ArrowLeft:index-1,Home:0,End:buttons.length-1}[event.key];
      if (next === undefined) return;
      event.preventDefault();
      const destination = buttons[(next+buttons.length)%buttons.length];
      destination.focus();
      destination.click();
    });
  });
  changeSection('overview');

  // Never guess a chain, residue offset or a subset of a partially mapped finding.
  function finding(parent,title,description,ids=[]) {
    const linked = ids.length && ids.every(id=>lookup.has(id));
    const node = element(linked ? 'button' : 'div','reading');
    node.append(element('strong','',title));
    if (description) node.append(element('span','',description));
    if (linked) {
      if (ids.length === 1) node.dataset.residue = ids[0];
      else node.dataset.members = ids.join(' ');
      bindResidues(node,ids,join([title,description]));
    } else if (ids.length) {
      node.append(element('small','','3D mapping unavailable'));
    }
    parent.append(node);
  }
  function group(parent,title,count,open=false) {
    const box = element('details','report-group');
    const heading = element('summary','',title);
    if (known(count)) heading.append(element('span','count',String(count)));
    box.append(heading);
    box.open = open;
    parent.append(box);
    return box;
  }
  function facts(parent,entries) {
    const list = element('dl','facts');
    for (const [name,value] of entries) {
      if (known(value)) list.append(element('dt','',name),element('dd','',value));
    }
    if (list.childElementCount) parent.append(list);
    else note(parent,'Not recorded in this report.');
  }
  function summaryLink(name,title,description) {
    const link = element('button','summary-link');
    link.append(element('strong','',title),element('span','',description));
    link.addEventListener('click',()=>{
      const tab = byId('nav-'+name);
      tab.click();
      tab.focus();
    });
    overview.append(link);
  }

  const chains = element('div','chain-summary');
  for (const side of ['A','B']) {
    const residues = data.residues[side];
    const role = side === 'A' ? 'Target' : 'Binder';
    chains.append(element('span','',join([role + ' ' + (residues[0]?.chain || ''),residues.length + ' aa'])));
  }
  overview.append(chains);
  const mean = data.confidence_confirmed && binder.length && binder.every(row=>finite(row.confidence))
    ? binder.reduce((total,row)=>total+row.confidence,0)/binder.length : null;
  const hotspots = finite(summary.requested_count) && summary.requested_count > 0 && finite(summary.contacted_count)
    && ['assessed','partial'].includes(data.hotspot_status)
    ? summary.contacted_count + ' of ' + count(summary.requested_count,'hotspot') + ' contacted'
    : 'Hotspots ' + status(data.hotspot_status).toLowerCase();
  const reference = data.reference || {};
  const rmsd = reference.status === 'assessed' ? metric(reference.target_ca_rmsd_angstrom,' Å',3) : null;
  summaryLink('interface','Interface',data.contacts_recorded
    ? count(data.contacts.length,'residue pair') + ' · Map, burial and sequence' : 'Contact list unavailable · Browse sequence');
  summaryLink('confidence','Confidence',finite(mean)
    ? 'Mean binder pLDDT ' + rounded(mean) + ' · Residue profile' : 'Binder pLDDT unavailable');
  const propertyCounts = [['patches',data.patches,'patch','patches'],['buns',data.polar,'unpaired polar atom'],
                          ['liab',data.liabilities,'sequence flag']];
  summaryLink('properties','Properties',join(propertyCounts.map(([key,rows,name,plural])=>
    recorded.has(key) ? count(rows.length,name,plural) : null)) || 'Browse saved properties');
  summaryLink('context','Context',join([hotspots,rmsd && 'Target RMSD '+rmsd]));
  const burial = binder.filter(row=>finite(row.burial));
  if (burial.length || finite(mean)) {
    const maximum = Math.max(...burial.map(row=>row.burial),1);
    const onlyZeros = burial.length > 0 && burial.every(row=>row.burial === 0);
    const strip = element('div','binder-strip');
    overview.append(element('h2','','Binder profile'),strip);
    for (const row of binder) {
      const cell = element('button','profile-cell');
      cell.dataset.residue=row.id;
      const description = join([mappedName(row.id),finite(row.burial) ? rounded(row.burial)+' Å² buried' : null,
        finite(mean) ? 'pLDDT '+rounded(row.confidence) : null]);
      cell.setAttribute('aria-label',description);
      cell.title=description;
      if (burial.length) {
        const bar = element('span','profile-bar');
        if (finite(row.burial)) bar.style.height = Math.max(0,44*row.burial/maximum)+'px';
        else bar.classList.add('missing');
        cell.append(bar);
      }
      if (finite(mean)) {
        const shade = element('span','profile-shade');
        shade.style.backgroundColor = confidenceColor(row.confidence);
        cell.append(shade);
      }
      bindResidues(cell,[row.id],description);
      strip.append(cell);
    }
    const legend = element('div','profile-key');
    const areaLegend = onlyZeros ? 'All recorded areas are 0 Å²' : 'Bars show buried area (Å²)';
    legend.append(element('span','',binder[0].label),
      element('span','',join([burial.length ? areaLegend : null, finite(mean) ? 'Color shows pLDDT' : null])),
      element('span','',binder.at(-1).label));
    overview.append(legend);
  }
  if (data.extra_chains) note(overview,'Additional chains are shown in grey. Measurements cover the saved target and binder.');

  const confidence = byId('section-confidence');
  if (data.confidence_confirmed) {
    const profile = group(confidence,'Residue measurements',binder.length);
    for (const row of binder) {
      finding(profile, mappedName(row.id), join(['pLDDT '+rounded(row.confidence),
        finite(row.burial) ? rounded(row.burial)+' Å² buried' : null,
        row.ss ? 'Secondary structure '+row.ss : null,finite(row.rsa) ? 'Relative SASA '+rounded(row.rsa,2) : null,
        finite(row.targetContacts) ? count(row.targetContacts,'target residue') : null]), [row.id]);
    }
  }
  if (details.assessment?.confidence_basis) note(confidence,details.assessment.confidence_basis);

  function collection(title,key,rows,render,open=false) {
    const available = recorded.has(key);
    const box = group(properties,title,available ? rows.length : 'Unavailable',open && available && rows.length>0);
    if (!available) note(box,'This measurement was not saved.');
    else if (!rows.length) note(box,'None recorded for this model.');
    else rows.forEach((row,index)=>render(box,row,index));
  }
  collection('Hydrophobic patches','patches',data.patches,(box,patch,index)=>{
    const ids = patch.res.map(number=>'B:'+number);
    finding(box,join(['Patch '+(index+1),metric(patch.area,' Å² exposed')]),ids.map(label).join(', '),ids);
  },true);
  collection('Buried unpaired polar atoms','buns',data.polar,(box,row)=>{
    finding(box,join([mappedName(row.id),row.atom]),{t:'Target',b:'Binder'}[row.side],[row.id]);
  });
  collection('Sequence liabilities','liab',data.liabilities,(box,row)=>{
    const id = row.pos ? 'B:'+row.pos : null;
    finding(box,join([row.kind,id && mappedName(id)]),join([row.motif,row.reason]),id ? [id] : []);
  });
  collection('Global flags','global_flags',details.flags || [],(box,row)=>{
    finding(box,row.kind,join([row.motif,row.reason]));
  });
  for (const [key,title] of [['hbonds','Hydrogen bonds'],['salt','Salt bridges']]) {
    collection(title,key,details.chemistry?.[key] || [],(box,row,index)=>{
      if (!index && key==='hbonds') note(box,'Hydrogen basis · '+data.hbond_basis);
      const ids = ['A:'+row.t,'B:'+row.b];
      const direction = {'D>A':'Target donates','A<D':'Target accepts'}[row.k];
      finding(box,ids.map(mappedName).join(' ↔ '),join([row.ta && row.ba && row.ta+' ↔ '+row.ba,
        metric(row.d,' Å',2),direction]),ids);
    });
  }
  const props = details.properties || {};
  facts(group(properties,'Sequence properties'),[['Length',props.length],['Charge',props.charge],['pI',props.pI],
    ['GRAVY',props.gravy],['Cys',props.n_cys],['Lys',props.n_lys],['Met',props.n_met],['Trp',props.n_trp]]);

  context.append(element('h2','','Hotspots'));
  note(context,join([hotspots,summary.unmapped_count ? summary.unmapped_count + ' unmapped' : null]));
  for (const row of data.hotspots) {
    const mapped = row.status !== 'unmapped' && lookup.has(row.id);
    finding(context,join([row.requested || row.saved_residue || 'Hotspot',status(row.status)]),
      join([mapped ? mappedName(row.id) : 'Unmapped',metric(row.minimum_distance_angstrom,' Å',2),row.reason]),
      mapped ? [row.id] : []);
  }
  if (summary.interpretation) note(context,summary.interpretation);
  context.append(element('h2','','Target reference'));
  if (rmsd) {
    facts(context,[['Cα RMSD',rmsd],['Mapped residues',reference.mapped_residues],['Scope',reference.scope]]);
    if (reference.interpretation) note(context,reference.interpretation);
  } else note(context,reference.reason || (reference.status === 'assessed' ? 'RMSD not recorded' : status(reference.status)));

  const ends = details.termini || {};
  context.append(element('h2','','Termini and tags'));
  const inapplicable = ends.applies === false || ends.applies === 0;
  if (inapplicable || ends.status === 'unavailable' || (!ends.n && !ends.c)) {
    note(context,ends.reason || ends.why || (inapplicable ? 'Not applicable to this topology.' : 'No terminal assessment recorded.'));
  } else {
    const names = {his6:'His6',strep:'Twin-Strep',domain:'GFP / SNAP / mCherry',large:'Fc / MBP'};
    for (const [end,residue] of [['n',binder[0]],['c',binder.at(-1)]]) {
      const entry = ends[end];
      const title = end.toUpperCase()+' terminus';
      if (!entry || entry.conf === 'off') {note(context,title+' unavailable');continue;}
      finding(context,title+' · '+mappedName(residue.id),join([metric(entry.d,' Å to target'),
        data.confidence_confirmed && finite(entry.plddt) ? 'pLDDT '+rounded(entry.plddt) : null,
        entry.conf && 'Confidence '+entry.conf,entry.via_tail ? 'Anchored through tail' : null]),[residue.id]);
      const tags = Object.entries(entry.tags || {});
      facts(context,tags.map(([name,item])=>[names[name] || name,join([status(item.s),metric(item.l,' aa',0)])]));
    }
    note(context,'Tag accessibility is a geometric assessment of this saved model.');
  }
  const evidence = group(context,'Parameters and evidence');
  const source = details.assessment || {};
  const assignment = details.assignment || {};
  const extra = details.evidence || {};
  facts(evidence,[['Format',source.component_format],['Topology basis',source.topology_basis],
    ['Confidence basis',source.confidence_basis],['B-factor encoding',source.b_factor_interpretation],
    ['Binding mode',join([assignment.mode,assignment.site,assignment.status || extra.binding_modes?.status])],
    ['Specificity',extra.specificity?.status],['Scaffold / paratope',extra.paratope?.status],
    ['Source SHA-256',data.source_sha256]]);
  note(evidence,'Open Full report for the saved settings and exports.');
}
