// Search and sort the authorized summaries locally. Indices always refer to the original page.
const paths = {
  results: "M4 4v16h17M8 16v-4m5 4V6m5 10V9",
  database: "M4 6a8 3 0 1 0 16 0 8 3 0 1 0-16 0v12a8 3 0 0 0 16 0V6M4 12a8 3 0 0 0 16 0",
  datasets: "M4 6v14h14M8 3h12v13H8zM11 7h6m-6 4h6",
  tools: "M4 4h6v6H4zM14 4h6v6h-6zM4 14h6v6H4zM14 14h6v6h-6z",
  pipelines: "M3 3h7v7H3zM14 4h7v6h-7zM14 15h7v6h-7zM10 7h4M7 10v8h7",
  folder: "M3 19V5a1 1 0 0 1 1-1h5l3 3h8a1 1 0 0 1 1 1v11a1 1 0 0 1-1 1H4a1 1 0 0 1-1-1ZM3 10h18",
  search: "M17 17l4 4M3 10.5a7.5 7.5 0 1 1 15 0 7.5 7.5 0 1 1-15 0",
  arrow: "M4 12h16m-7-7 7 7-7 7",
  sort: "M5 5h14M5 12h10M5 19h6",
  clock: "M3 12a9 9 0 1 0 18 0 9 9 0 1 0-18 0M12 7v5l3 2",
};

function node(tag, cls, text) {
  const el = document.createElement(tag);
  if (cls) el.className = cls;
  if (text != null) el.textContent = text;
  return el;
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

function button(label, cls, click) {
  const el = node("button", cls, label);
  el.type = "button";
  el.onclick = click;
  return el;
}

const normalize = text => text.normalize("NFKD").toLowerCase().replace(/\p{M}/gu, "");
const quantity = (n, unit) => n.toLocaleString() + " " + unit + (n === 1 ? "" : "s");
const active = c => (c.Running || 0) + (c.Waiting || 0) + (c.Cancelling || 0);
const filters = {
  current: ["Current projects", p => !p.archived],
  active: ["In progress", p => !p.archived && active(p.counts)],
  attention: ["Needs attention", p => !p.archived && p.counts["Needs attention"]],
  paused: ["Paused jobs", p => !p.archived && p.counts.Paused],
  empty: ["No current runs", p => !p.archived && !p.runs],
  archived: ["Archived", p => p.archived],
  all: ["All incl. archived", () => true],
};
const byName = (a,b) => a.name.localeCompare(b.name, undefined, {numeric:true, sensitivity:"base"});
const orders = {
  recent: ["Recent activity", (a,b) => b.timestamp - a.timestamp || byName(a,b)],
  name: ["Project name", byName],
  runs: ["Most runs", (a,b) => b.runs - a.runs || byName(a,b)],
};

function dateLabel(value, detailed = false) {
  const label = node("time", "date");
  if (value) {
    const date = new Date(value);
    label.dateTime = value;
    label.title = date.toLocaleString();
    label.textContent = date.toLocaleDateString("en-GB", {day:"numeric", month:"short", year:"numeric", timeZone:"UTC"});
    if (detailed) label.textContent += " · " + date.toLocaleTimeString("en-GB", {hour:"2-digit", minute:"2-digit", timeZone:"UTC"}) + " UTC";
    else label.prepend(icon("clock"));
  }
  return label;
}

function attention(count) {
  return count === 1 ? "1 job needs attention" : count + " jobs need attention";
}

function status(p) {
  const c = p.counts;
  if (p.archived) return ["muted", "Archived"];
  if (!p.jobs) return ["muted", "No current runs"];
  if (c.Running) return ["active", c.Running + " running"];
  if (c.Cancelling) return ["active", c.Cancelling + " cancelling"];
  if (c.Waiting) return ["active", c.Waiting + " waiting"];
  if (c.Paused) return ["paused", c.Paused + " paused"];
  if (c["Needs attention"]) return ["attention", attention(c["Needs attention"])];
  if (c.Completed === p.jobs) return ["done", "Completed"];
  if (c.Cancelled === p.jobs) return ["muted", "Cancelled"];
  return ["muted", c.Other ? "Mixed status" : "Finished"];
}

const destinations = {results:"Results", database:"Data browser", datasets:"Datasets", tools:"Tools", pipelines:"Pipelines"};

function projectCard(p, choose) {
  const card = node("article", "card");
  const top = node("div", "top");
  const folder = node("span", "folder");
  if (p.color) folder.style.setProperty("--folder", p.color);
  folder.append(icon("folder"));
  const [tone, label] = status(p);
  function review() {
    const text = attention(p.counts["Needs attention"]);
    const link = button(text, "tag attention", () => choose("attention", p.index));
    link.setAttribute("aria-label", "Review " + p.name + " · " + text);
    link.append(icon("arrow"));
    return link;
  }
  top.append(folder, tone === "attention" ? review() : node("span", "tag " + tone, label));
  const title = node("h3");
  const open = button(p.name, "open", () => choose("open", p.index));
  open.setAttribute("aria-label", "Open project " + p.name);
  open.append(icon("arrow"));
  title.append(open);
  const text = node("p", "description", p.description);
  text.title = p.description;
  const stats = node("div", "stats");
  stats.append(node("strong", "", quantity(p.runs,"run")), node("span", "", quantity(p.jobs,"job")));
  if (p.counts["Needs attention"] && (tone === "active" || tone === "paused"))
    stats.append(review());
  stats.append(dateLabel(p.updated));
  const foot = node("div", "foot");
  foot.setAttribute("role", "group");
  foot.setAttribute("aria-label", "Continue in " + p.name);
  for (const kind of p.shortcuts) {
    const link = button(destinations[kind], "shortcut", () => choose(kind, p.index));
    link.dataset.action = kind;
    link.setAttribute("aria-label", destinations[kind] + " for " + p.name);
    link.prepend(icon(kind));
    foot.append(link);
  }
  card.append(top, title);
  if (p.description) card.append(text);
  if (p.tags) {
    const tags = node("p", "tags", p.tags);
    tags.title = p.tags;
    card.append(tags);
  }
  card.append(stats, foot);
  return card;
}

function drawActivity(section, matches, limit, choose) {
  section.replaceChildren();
  if (!matches.length) return;
  const recent = matches.flatMap(project => project.recent.map(run => ({project, run})))
    .sort((a,b) => Date.parse(b.run.updated) - Date.parse(a.run.updated)).slice(0,limit);
  const title = node("h2", "", "Recent activity");
  section.append(title);
  if (!recent.length) {
    section.append(node("p", "description", "No recent run updates for these projects."));
    return;
  }
  const list = node("div", "activity-list");
  for (const {project,run} of recent) {
    const row = node("div", "update");
    const detail = node("div", "detail");
    const name = node("strong", "", run.name);
    name.title = run.name;
    const subtitle = [project.name, quantity(run.jobs,"job"), run.code ? "#" + run.code : "", run.workstation].filter(Boolean);
    const projectName = node("span", "", subtitle.join(" · "));
    projectName.title = projectName.textContent;
    detail.append(name, projectName);
    const tone = {Completed:"done", Running:"active", Waiting:"active", Paused:"paused",
      Failed:"attention", Partial:"attention", "Needs attention":"attention"}[run.status] || "muted";
    const tag = node("span", "tag " + tone, run.status);
    const label = run.latestJob ? "Latest job" : "Open run";
    const open = button(label, "open", () => choose("recent", project.index, run.key));
    open.setAttribute("aria-label", [label, run.name, project.name, run.code, run.updated].join(" "));
    open.append(icon("arrow"));
    row.append(detail,tag,dateLabel(run.updated,true),open);
    list.append(row);
  }
  section.append(list);
}

export default function({data, parentElement, setTriggerValue}) {
  const root = parentElement.querySelector(".projects");
  const remembered = window.studioProjectView;
  const view = remembered?.scope === data.scope ? remembered.view : {...data.restore};
  if (!data.recentOnly) window.studioProjectView = {scope: data.scope, view};
  const choose = (kind, index, key) => setTriggerValue("action", {kind, index, key, scope:data.scope, view:{...view}});
  const cards = data.cards.map((p,index) => ({...p, index, timestamp:Date.parse(p.updated) || 0,
    search:normalize([p.name,p.description,p.tags,...p.aliases].join(" "))}));
  if (data.recentOnly) {
    const section = node("section","activity");
    root.replaceChildren(section);
    drawActivity(section, cards, data.recentLimit, choose);
    return;
  }
  const toolbar = node("div", "controls");
  const field = node("label", "search");
  const input = node("input");
  input.type = "search";
  input.placeholder = "Search by name, tags or description";
  input.setAttribute("aria-label", "Find a project");
  input.maxLength = 180;
  input.value = view.query;
  input.oninput = () => { view.query = input.value; view.page = 0; draw(); };
  input.onkeydown = event => {
    if (event.key === "Enter" && !event.isComposing && grid.querySelectorAll(".open").length === 1)
      grid.querySelector(".open").click();
  };
  field.append(icon("search"), input);
  function menu(label, key, values) {
    const select = node("select");
    select.setAttribute("aria-label", label);
    for (const [value,[title]] of Object.entries(values)) select.add(new Option(title,value));
    select.value = view[key];
    select.onchange = () => { view[key] = select.value; view.page = 0; draw(); };
    return select;
  }
  const filter = menu("Filter projects", "filter", filters);
  const order = menu("Sort projects by", "order", orders);
  const sort = node("label", "order");
  sort.append(icon("sort"),order);
  toolbar.append(field, filter, sort);
  const summary = node("div", "summary");
  const total = node("span");
  total.setAttribute("role","status");
  const pages = node("div", "pages");
  summary.append(total,pages);
  const grid = node("div", "grid");
  const activity = node("section", "activity");
  activity.setAttribute("aria-label","Recent activity");
  root.replaceChildren(toolbar,summary,grid,activity);

  function draw() {
    const terms = normalize(view.query).trim().split(/\s+/);
    const matches = cards.filter(p => filters[view.filter][1](p) && terms.every(t => p.search.includes(t)));
    matches.sort(orders[view.order][1]);
    const size = 6, last = Math.max(0, Math.ceil(matches.length/size)-1);
    view.page = Math.min(view.page,last);
    total.textContent = quantity(matches.length,"project");
    pages.replaceChildren();
    function pageButton(text, offset) {
      const btn = button(text,"page",() => { view.page += offset; draw(); });
      btn.disabled = view.page + offset < 0 || view.page + offset > last;
      return btn;
    }
    if (last) pages.append(pageButton("Previous",-1), node("span","",(view.page+1)+" of "+(last+1)),pageButton("Next",1));
    grid.replaceChildren();
    drawActivity(activity,matches,data.recentLimit,choose);
    if (!matches.length) {
      const empty = node("div","empty");
      empty.append(node("strong","",view.query ? "No matching projects" : "No projects in this view"),
        button("Show all projects","reset",() => {
          view.query = input.value = "";
          view.filter = filter.value = "all";
          draw();
          input.focus();
        }));
      grid.append(empty);
    }
    for (const p of matches.slice(view.page*size,(view.page+1)*size)) grid.append(projectCard(p,choose));
  }
  draw();
}
