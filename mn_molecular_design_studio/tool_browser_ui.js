// The server sends only the visible catalog. Searching and filtering stay local.
const families = ["Design", "Prediction", "Ligands", "Sites", "Docking", "Dynamics", "Analysis"];
const paths = {
  Design: "M5 3c0 11 14 7 14 18M19 3c0 11-14 7-14 18M7 6h10M7 18h10M10 9h4M10 15h4",
  Prediction: "M12 2 3 7l9 5 9-5-9-5zM3 12l9 5 9-5M3 17l9 5 9-5",
  Ligands: "M12 2 3.5 7v10l8.5 5 8.5-5V7L12 2zM12 6l5 3M7 9v6M12 18l5-3",
  Sites: "M3 5h4l3 9h4l3-9h4M3 19h18M10 6a2 2 0 1 0 4 0 2 2 0 1 0-4 0",
  Docking: "M12 2v5m0 10v5M2 12h5m10 0h5M4 12a8 8 0 1 1 16 0 8 8 0 1 1-16 0M11 12a1 1 0 1 0 2 0 1 1 0 1 0-2 0",
  Dynamics: "M2 12h5l3-9 4 18 3-9h5",
  Analysis: "M4 4v16h17M8 16v-4m5 4V6m5 10V9",
  search: "M17 17l4 4M3 10.5a7.5 7.5 0 1 1 15 0 7.5 7.5 0 1 1-15 0",
  filters: "M3 7h3m5 0h10M3 17h10m5 0h3M6 7a2.5 2.5 0 1 0 5 0 2.5 2.5 0 1 0-5 0M13 17a2.5 2.5 0 1 0 5 0 2.5 2.5 0 1 0-5 0",
  arrow: "M4 12h16m-7-7 7 7-7 7",
  close: "m6 6 12 12M6 18 18 6",
  input: "M4 12h11m-5-5 5 5-5 5M16 4h4v16h-4",
  more: "m6 9 6 6 6-6",
};
const facets = {inputs:"Input type", modalities:"Modality", category:"Category", functions:"Function", update:"Catalog updates"};
const compactInputs = {
  "Structure (PDB)":"Structure", "Structure (mmCIF)":"Structure", "Protein Structure (PDB)":"Protein structure",
  "Existing Results":"Results", "Protein Sequences":"Sequence", "Database Selection":"Data browser",
  "Protein–Ligand Complex (PDB)":"Complex", "Protein–Ligand Complexes (PDB/mmCIF)":"Complex",
  "Target–Design Complexes (PDB/mmCIF)":"Complex", "Bound Ligand (SDF)":"Ligand",
  "Database Compound Set":"Compound set", "Pocket Structure (PDB)":"Pocket", "Molecule Fields":"Molecular inputs",
  "Prepared fingerprint manifest":"Fingerprints", "MD Trajectory":"Trajectory", "Matching Topology":"Topology",
};
const normalize = text => text.toLowerCase().replace(/[^\p{L}\p{N}]+/gu, "");
const indexText = value => value.split(/\s+/).map(normalize).join(" ");
const words = text => text.trim().toLowerCase().split(/\s+/).map(normalize).filter(Boolean);
const tags = (item, key) => Array.isArray(item[key]) ? item[key] : [item[key]];
const unique = values => Array.from(new Set(values));
const countLabel = n => n === 1 ? "1 tool" : n + " tools";

function el(tag, cls, text) {
  const node = document.createElement(tag);
  if (cls) node.className = cls;
  if (text != null) node.textContent = text;
  return node;
}
function icon(name) {
  const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  svg.setAttribute("viewBox", "0 0 24 24");
  svg.setAttribute("aria-hidden", "true");
  const path = document.createElementNS(svg.namespaceURI, "path");
  path.setAttribute("d", paths[name]);
  svg.append(path);
  return svg;
}
function button(label, cls, click, glyph) {
  const btn = el("button", cls, label);
  btn.type = "button";
  if (glyph) btn.prepend(icon(glyph));
  btn.onclick = click;
  return btn;
}
function closeButton(label, click) {
  const btn = button("", "icon-button", click, "close");
  btn.setAttribute("aria-label", label);
  return btn;
}

export default function({data, parentElement, setTriggerValue}) {
  const root = parentElement.querySelector(".browser");
  const items = data.items;
  const pageSize = 12;
  // Keep the search in tab memory even if a sidebar action unmounts the catalog.
  const prior = window.studioToolView;
  const restore = Object.keys(data.restore).length ? data.restore
    : prior?.scope === data.viewKey ? prior.view : {};
  let family = restore.family || "", limit = Math.max(pageSize, restore.limit || 0);
  const selected = Object.fromEntries(Object.keys(facets).map(key => [key, new Set(restore.filters?.[key])]));
  const indexed = items.map(item => ({
    item, name: normalize(item.title),
    text: [normalize(item.title),item.id,item.family,item.summary,item.description,item.category,item.version,
           ...item.inputs,...item.functions,...item.modalities,...item.nodes,...item.modes,...item.keywords]
      .filter(Boolean).map(indexText).join(" "),
  }));
  function view() {
    const filters = Object.fromEntries(Object.entries(selected).map(([key,set]) => [key, [...set]]));
    return {query:query.value, family, limit, ...filters};
  }
  const open = item => setTriggerValue("action", {id:item.id, view:view()});
  const bar = el("div", "bar");
  const search = el("div", "search");
  const query = el("input");
  query.type = "search";
  query.value = restore.query || "";
  query.placeholder = "Search by tool, task or input";
  query.setAttribute("aria-label", "Search tools");
  query.oninput = () => refresh();
  query.maxLength = 180;
  search.append(icon("search"), query);
  const panel = el("section", "filters");
  panel.hidden = true;
  panel.setAttribute("aria-label", "Tool filters");
  function toggleFilters() {
    panel.hidden = !panel.hidden;
    filter.setAttribute("aria-expanded", String(!panel.hidden));
  }
  const filter = button("Filters", "control", toggleFilters, "filters");
  panel.onkeydown = event => {
    if (event.key === "Escape") {
      event.preventDefault();
      toggleFilters();
      filter.focus();
    }
  };
  filter.setAttribute("aria-expanded", "false");
  bar.append(search, filter);
  if (data.compare) bar.append(button("Compare capabilities", "control compare",
    () => setTriggerValue("action", {compare:true, view:view()})));
  const tabs = el("div", "tabs");
  tabs.setAttribute("role", "group");
  tabs.setAttribute("aria-label", "Browse by task");
  const chips = el("div", "chips");
  const results = el("div", "grid");
  const status = el("div", "status");
  status.setAttribute("role", "status");
  const footer = el("div", "footer");
  const dialog = el("dialog");
  dialog.setAttribute("aria-label", "Tool details");
  dialog.onclick = event => {
    if (event.target === dialog) dialog.close();
  };
  root.replaceChildren(bar, panel, tabs, chips, status, results, footer, dialog);

  const boxes = [];
  for (const [key,label] of Object.entries(facets)) {
    const choices = unique(items.flatMap(item => tags(item,key))).filter(Boolean).sort((a,b) => a.localeCompare(b));
    if (!choices.length) continue;
    const section = el("fieldset");
    section.append(el("legend", "", label));
    const options = el("div", "options");
    for (const choice of choices) {
      const row = el("label"), box = el("input");
      box.type = "checkbox";
      box.onchange = () => {
        if (box.checked) selected[key].add(choice);
        else selected[key].delete(choice);
        refresh();
      };
      row.append(box, choice);
      options.append(row);
      boxes.push({key,choice,box});
    }
    section.append(options);
    if (key === "update") section.append(el("small", "", "Last " + data.days + " days"));
    panel.append(section);
  }
  const filterActions = el("div", "filter-actions");
  function clearFilters() {
    for (const group of Object.values(selected)) group.clear();
    refresh();
  }
  const resetFilters = button("Clear filters", "link", () => {clearFilters(); filter.focus();});
  const done = button("Done", "primary", () => {
    toggleFilters();
    focusResults();
  });
  filterActions.append(resetFilters, done);
  panel.append(filterActions);

  const taskButtons = ["", ...families.filter(f => items.some(i => i.family === f))].map(task => {
    const btn = button(task === "Sites" ? "Binding sites" : task || "All", "tab", () => { family = task; refresh(); });
    const badge = el("span", "number");
    btn.append(badge);
    tabs.append(btn);
    return {task, btn, badge};
  });
  if (taskButtons.length <= 2) tabs.hidden = true;

  function details(item) {
    const paper = el("article", item.family);
    const head = el("div", "row");
    head.append(icon(item.family), el("h2","",item.title), closeButton("Close details", () => dialog.close()));
    paper.append(head,el("p","",item.description));
    const facts = el("dl");
    function fact(name, values) {
      if (values.length) facts.append(el("dt","",name), el("dd","",values.join(" · ")));
    }
    fact("Category", [item.category]);
    if (item.functions.join() !== item.category) fact("Function",item.functions);
    fact("Inputs",item.inputs);
    fact("Modality",item.modalities);
    fact("Modes",item.modes);
    fact("Pipeline",item.nodes);
    if (item.version) fact("Version", [item.version + (item.optimized ? " (optimized)" : "")]);
    paper.append(facts);
    if (item.references.length) {
      paper.append(el("h3","","References"));
      for (const ref of item.references) {
        const link = el("a","",ref.title || ref.short);
        link.href = ref.url;
        link.target = "_blank";
        link.rel = "noopener noreferrer";
        paper.append(link);
      }
    }
    const setup = button("Open setup", "primary", () => {dialog.close(); open(item);});
    setup.append(icon("arrow"));
    paper.append(setup);
    dialog.replaceChildren(paper);
    dialog.showModal();
  }
  function card(item) {
    const tile = el("article", "tile " + item.family);
    const launch = button("", "launch", () => open(item));
    launch.setAttribute("aria-label", "Open " + item.title);
    launch.dataset.id = item.id;
    const head = el("span", "row");
    head.append(icon(item.family), el("strong","",item.title), icon("arrow"));
    const purpose = el("span", "purpose", item.summary);
    launch.append(head,purpose);
    const foot = el("div", "foot");
    const inputs = el("span", "inputs", unique(item.inputs.map(x => compactInputs[x] || x)).join(" · "));
    inputs.title = item.inputs.join(" · ");
    const more = button("Details", "details", () => details(item));
    more.setAttribute("aria-label", "Details for " + item.title);
    more.setAttribute("aria-haspopup", "dialog");
    foot.append(icon("input"), inputs, more);
    tile.append(launch,foot);
    return tile;
  }
  function focusResults() {
    const target = results.querySelector(".launch") || footer.querySelector("button");
    if (target) {
      target.focus({preventScroll:true});
      target.scrollIntoView({block:"nearest"});
    }
  }
  function clear() {
    query.value = "";
    family = "";
    clearFilters();
    query.focus();
  }
  function refresh(resetLimit=true) {
    if (resetLimit) limit = pageSize;
    const {query: text, family: task, limit: size, ...filters} = view();
    window.studioToolView = {scope: data.viewKey, view: {query: text, family: task, limit: size, filters}};
    const terms = words(query.value);
    const searched = indexed.filter(({text}) => terms.every(t => text.includes(t)));
    const matchesFilters = ({item}) =>
      Object.entries(selected).every(([key,set]) => !set.size || tags(item,key).some(v => set.has(v)));
    const matches = searched.filter(matchesFilters);
    const inTask = ({item}) => !family || item.family === family;
    for (const {task,btn,badge} of taskButtons) {
      btn.setAttribute("aria-pressed", String(task === family));
      badge.textContent = task ? matches.filter(x => x.item.family === task).length : matches.length;
    }
    for (const {box,key,choice} of boxes) box.checked = selected[key].has(choice);
    chips.replaceChildren();
    for (const [key,set] of Object.entries(selected)) {
      for (const value of set) {
        const chip = button(value,"chip", () => {set.delete(value); refresh(); filter.focus();});
        chip.setAttribute("aria-label","Remove " + facets[key] + " filter " + value);
        chip.append(icon("close"));
        chips.append(chip);
      }
    }
    resetFilters.hidden = !chips.childElementCount;
    if (chips.childElementCount)
      chips.append(button("Clear all","link",clear));
    const rows = matches.filter(inTask);
    done.textContent = rows.length ? "Show " + countLabel(rows.length) : "Review search";
    if (terms.length) {
      const score = row => row.name === terms.join("") ? 0 : row.name.startsWith(terms[0]) ? 1 :
        terms.every(term => row.name.includes(term)) ? 2 : 3;
      rows.sort((a,b) => score(a)-score(b));
    }
    status.textContent = countLabel(rows.length) + " in this view";
    results.replaceChildren(...rows.slice(0,limit).map(x => card(x.item)));
    footer.replaceChildren();
    if (!rows.length) {
      const empty = el("div","empty");
      empty.append(el("strong","","No matching tools"));
      // Relax only the scope blocking matches. Never look beyond the supplied menu.
      if (matches.length) {
        empty.append(el("p","","Your search matches tools in other tasks."),
          button("Show " + countLabel(matches.length) + " across tasks", "control", () => {
            family = "";
            refresh();
            focusResults();
          }));
      } else if (searched.some(inTask)) {
        empty.append(el("p","","The selected filters hide all matches."),
          button("Clear filters only", "control", () => {
            clearFilters();
            focusResults();
          }));
      } else if (terms.length && indexed.some(row => inTask(row) && matchesFilters(row))) {
        empty.append(el("p","",data.compact ? "Try a shorter search or switch to Full for more options." :
          "Try a shorter search or browse this view."),
          button("Clear search only", "control", () => {query.value = ""; refresh(); query.focus();}));
      } else {
        empty.append(el("p","",data.compact ? "Try another search or switch to Full for more options." :
          "Try a different search or preset."), button("Clear search and filters","control", clear));
      }
      footer.append(empty);
    } else if (limit < rows.length) {
      const more = button("Show more", "control", () => {
        const next = limit;
        limit += pageSize;
        refresh(false);
        results.children[next].querySelector(".launch").focus({preventScroll:true});
      });
      more.append(icon("more"));
      footer.append(el("span","",limit + " of " + countLabel(rows.length)), more);
    }
  }
  refresh(false);
  if (restore.anchor) {
    const target = Array.from(results.querySelectorAll(".launch")).find(btn => btn.dataset.id === restore.anchor);
    if (target) requestAnimationFrame(() => {
      if (!target.isConnected) return;
      target.focus({preventScroll:true});
      const rect = target.getBoundingClientRect();
      if (rect.top < 60 || rect.bottom > window.innerHeight)
        target.closest(".tile").scrollIntoView({block:"center"});
    });
  }
}
