const monthTitle = document.getElementById("month");
const weeks = document.getElementById("weeks");
const runs = document.getElementById("runs");
const jump = document.getElementById("jump");
const dayHeading = document.getElementById("day-heading");
const dayFormatter = new Intl.DateTimeFormat("en", {dateStyle: "long", timeZone: "UTC"});
let data = {};
let sequence = 0;
let showDetailsFor = "";

function send(type, fields = {}) {
    parent.postMessage({isStreamlitMessage: true, type, ...fields}, "*");
}

function action(kind, day, reference) {
    send("streamlit:setComponentValue", {
        dataType: "json",
        value: {action: kind, day, reference, token: `${Date.now()}-${++sequence}`},
    });
}

function node(tag, className, text) {
    const element = document.createElement(tag);
    if (className) element.className = className;
    if (text) element.textContent = text;
    return element;
}

function statusDot(status) {
    const dot = node("span", "dot");
    dot.classList.add(status.toLowerCase().replace(/[^a-z]+/g, "-") || "unknown");
    dot.setAttribute("aria-hidden", "true");
    return dot;
}

function runButton(run, date, compact) {
    const button = node("button", compact ? "event" : "run");
    button.type = "button";
    const title = node("span", "title", run.name);
    const description = node("span", "description");
    const detail = [run.time, run.project, run.status].filter(Boolean).join(" · ");
    description.append(title, node("span", "meta", detail));
    button.append(statusDot(run.status), compact ? title : description);
    button.title = [run.name, detail].join(" · ");
    button.setAttribute("aria-label", `Open ${button.title}`);
    button.addEventListener("click", () => action("open", date, run.reference));
    return button;
}

function showDetails(day) {
    if (day === data.selected) {
        dayHeading.scrollIntoView({block: "nearest"});
    } else {
        showDetailsFor = day;
        action("select", day);
    }
}

function render() {
    monthTitle.textContent = data.month;
    document.getElementById("count").textContent = `${data.total} ${data.total === 1 ? "run" : "runs"} by submission date`;
    jump.value = data.selected;
    const weekRows = [];
    let selectedRuns = [];
    for (const week of data.weeks) {
        const row = node("tr");
        for (const day of week) {
            const cell = node("td", day.inMonth ? "" : "outside");
            if (day.date === data.selected) {
                cell.classList.add("selected");
                selectedRuns = day.runs;
            }
            const dayButton = node("button", "date", day.number);
            dayButton.type = "button";
            dayButton.setAttribute("aria-label", `${dayFormatter.format(new Date(day.date))}, ${day.runs.length} runs`);
            dayButton.setAttribute("aria-pressed", String(day.date === data.selected));
            if (day.date === data.today) dayButton.setAttribute("aria-current", "date");
            dayButton.addEventListener("click", () => action("select", day.date));
            cell.append(dayButton);
            day.runs.slice(0, 2).forEach(run => cell.append(runButton(run, day.date, true)));
            if (day.runs.length) {
                const remaining = day.runs.length - 2;
                const more = node("button", "more", remaining > 0 ? `+${remaining} more` : "");
                more.type = "button";
                more.append(node("span", "mobile-count", String(day.runs.length)));
                if (remaining <= 0) more.classList.add("mobile-only");
                more.setAttribute("aria-label", `Show all ${day.runs.length} runs on ${dayFormatter.format(new Date(day.date))}`);
                more.addEventListener("click", () => showDetails(day.date));
                cell.append(more);
            }
            row.append(cell);
        }
        weekRows.push(row);
    }
    weeks.replaceChildren(...weekRows);
    dayHeading.textContent = dayFormatter.format(new Date(data.selected));
    document.getElementById("empty").hidden = selectedRuns.length !== 0;
    runs.replaceChildren(...selectedRuns.map(run => {
        const item = node("li");
        item.append(runButton(run, data.selected, false));
        return item;
    }));
    if (showDetailsFor === data.selected) {
        showDetailsFor = "";
        requestAnimationFrame(() => dayHeading.scrollIntoView({block: "nearest"}));
    }
}

function stepMonth(offset) {
    const target = new Date(data.selected);
    target.setUTCDate(1);
    target.setUTCMonth(target.getUTCMonth() + offset);
    action("select", target.toISOString().slice(0, 10));
}

for (const day of ["Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"]) {
    const heading = node("th", "", day);
    heading.scope = "col";
    document.getElementById("weekdays").append(heading);
}
document.getElementById("previous").addEventListener("click", () => stepMonth(-1));
document.getElementById("next").addEventListener("click", () => stepMonth(1));
document.getElementById("today").addEventListener("click", () => action("select", data.today));
jump.addEventListener("change", () => {
    if (jump.value && jump.checkValidity()) action("select", jump.value);
});
window.addEventListener("message", event => {
    if (event.source !== parent || event.data?.type !== "streamlit:render") return;
    data = event.data.args;
    document.documentElement.classList.toggle("dark", event.data.theme?.base === "dark");
    render();
});
new ResizeObserver(() => send("streamlit:setFrameHeight", {height: document.body.scrollHeight + 2})).observe(document.body);
send("streamlit:componentReady", {apiVersion: 1});
