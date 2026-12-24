// End-to-end acceptance through the real Streamlit/HTTP boundary. No production URL override.
const assert = require("node:assert/strict");
const { chromium } = require("playwright-core");
if (process.env.STUDIO_JOURNEY_STAGE !== "isolated" || !process.env.JOURNEY_PASSWORD) {
    throw Error("Run with tests/journeys/run.sh");
}

const elapsed = start => Math.round(performance.now() - start);
let page;
const main = () => page.getByTestId("stMain");
const dialog = () => page.getByRole("dialog", { name: "Use selected data" });
const key = k => page.locator(`[class*="st-key-${k}"] button`).first();
const folder = () => page.frameLocator('iframe[src*="folder"]').first();
const canvas = () => page.frameLocator('iframe[src*="pipeli"]').first();
const text = (value, within = main()) => within.getByText(value, { exact: false }).first();
const exact = (value, within = page) => within.getByText(value, { exact: true }).first();
const button = name => page.getByRole("button", { name, exact: true }).first();
const review = value => text(value, dialog()).waitFor();

async function ready() {
    // Let Streamlit commit its rerun before clicking a control that may be replaced.
    await page.waitForTimeout(300);
    await page.getByTestId("stStatusWidget").waitFor({ state: "hidden" });
    assert.equal(await page.getByTestId("stException").count(), 0);
}

async function click(k) {
    await key(k).click();
    await ready();
}

async function choose(label, name) {
    await page.getByRole("combobox", { name: label, exact: true }).last().click();
    await page.getByRole("option", { name, exact: true }).first().click();
    await ready();
}

async function login(browser, username) {
    if (page) await page.close();
    page = await browser.newPage({ viewport: { width: 1370, height: 910 } });
    page.setDefaultTimeout(15000);
    await page.goto("http://127.0.0.2:8503/");
    await page.getByLabel("Username or email").fill(username);
    await page.locator('input[type="password"]').first().fill(process.env.JOURNEY_PASSWORD);
    await button("Sign in").click();
    await key("nav-projects").waitFor();
    await ready();
}

async function navigate(route, title) {
    const start = performance.now();
    await click("nav-" + route);
    await main().getByRole("heading", { name: title, exact: true, level: 1 }).waitFor();
    console.log(`  ${title} ready in ${elapsed(start)} ms`);
}

async function openResult(name = "class-exercise") {
    await navigate("my-results", "My Results");
    await page.getByRole("button", { name: new RegExp("^Open · " + name) }).click();
    await ready();
}

async function checkResult() {
    await text("In My Results").waitFor();
    await text("Example").waitFor();
    assert.match(await main().innerText(), /Alpha/);
    await ready();
}

async function layout(browser) {
    await login(browser, "anita");
    // Anita chose Full during reuse. The instructor's last switch to Compact is independent.
    assert.match(await main().ariaSnapshot(), /combobox "View": Full/);
    await choose("View", "Compact");
    for (const [route, name] of [["projects", "Projects"], ["all-tools", "Tools"], ["datasets", "Datasets"],
        ["pipelines", "Pipelines"], ["my-results", "My Results"], ["data-browser", "Data Browser"]]) {
        await navigate(route, name);
        assert.match(await main().ariaSnapshot(), /combobox "View": Compact/);
        await page.setViewportSize({ width: 390, height: 850 });
        await ready();
        const clipped = await main().evaluate(root => {
            const controls = 'h1, [class*="header"] button, [class*="directory-controls"] button, [class*="browser-heading"] button';
            return [...root.querySelectorAll(controls)].filter(el => {
                const b = el.getBoundingClientRect();
                return b.width && (b.left < 0 || b.right > innerWidth + 1);
            }).map(el => el.innerText);
        });
        assert.deepEqual(clipped, [], name + " header at 390px");
        await page.setViewportSize({ width: 1370, height: 910 });
        await ready();
    }
    await choose("View", "Full");
    await navigate("pipelines", "Pipelines");
    await text("Row cleanup").waitFor();
    assert.doesNotMatch(await main().innerText(), /Capabilities/);
    await exact("Runs", main()).click();
    await ready();
    async function checkCampaign() {
        await exact("Campaign progress", main()).waitFor();
        const summary = await main().innerText();
        assert.match(summary, /Goal reached/);
        assert.match(summary, /Generated\s+20 \/ 20/);
        assert.match(summary, /Evaluated 18 · Passed 12 · Rejected 5 · Unresolved 1/);
        assert.match(summary, /Attempts authorized 24 \/ 30/);
    }
    await checkCampaign();
    // Click through the read-only React Flow pane using normal browser hit testing.
    const prediction = canvas().getByRole("button", { name: /Predictions · Completed · 4 sequence–compound pairs · 20 outputs/ });
    await prediction.click();
    const inspector = page.getByRole("dialog", { name: "Step details" });
    await text("First + sample_A", inspector).waitFor();
    await text("Second + sample_B", inspector).waitFor();
    await page.keyboard.press("Escape");
    await inspector.waitFor({ state: "hidden" });
    await button("Open results").click();
    await text("Back to pipeline runs").waitFor();
    await exact("Steps", main()).click();
    await ready();
    await checkCampaign();
    console.log("PASS campaign status and counts match in Runs and My Results");
    console.log("PASS student run monitor, recorded pairs and Results handoff");
    console.log("PASS Compact student layout and Full student permissions");
    await navigate("projects", "Projects");
    // Drop desktop hover help before simulating a phone with a collapsed sidebar.
    await page.mouse.move(600, 150);
    await page.keyboard.press("Escape");
    await page.setViewportSize({ width: 390, height: 850 });
    await ready();
    const expand = page.getByTestId("stExpandSidebarButton");
    if (await expand.isVisible()) await expand.click();
    await click("studio-guide");
    const guide = page.getByTestId("stPopoverBody").filter({ hasText: "Find your class" });
    await text("Try an example without running a job", guide).click();
    await ready();
    const tip = await text("Preview example data", guide).boundingBox();
    assert(tip && tip.x >= 0 && tip.x + tip.width <= 390 && tip.y >= 0 && tip.y + tip.height <= 850);
    await page.keyboard.press("Escape");
    await guide.waitFor({ state: "hidden" });
    console.log("PASS student guide on a narrow screen");
}

async function firstRun(browser) {
    await login(browser, "anita");
    assert.equal(await key("nav-settings").count(), 0);
    assert.match(await main().ariaSnapshot(), /combobox "View": Compact/);
    await navigate("datasets", "Datasets");
    await text("Course library", folder()).waitFor();
    await text("Original", folder()).click();
    await ready();
    await choose("Saved structure", "Second file");
    await click("dataset-use-");
    await text("Review 2 structure versions", dialog()).click();
    await review("First file");
    await review("Second file");
    await page.getByRole("radio", { name: "Analyse", exact: true }).click();
    await ready();
    await button("Review analysis").click();
    await text("1 selected record").waitFor();
    await button("Run workflow").click();
    await text("Job SIMULATED-1").waitFor();
    await click("tool-results-");
    await checkResult();
    console.log("PASS student sign-in, version review, validation and completed fixture job");
}

async function pipeline(browser) {
    await login(browser, "anita");
    await navigate("datasets", "Datasets");
    await text("Chemistry", folder()).click();
    await ready();
    await click("datasets-select-page");
    await click("studio-guide");
    const guide = page.getByTestId("stPopoverBody").filter({ hasText: "Choose your inputs" });
    await text("Missing a project or dataset?", guide).click();
    await text("A project link alone", guide).waitFor();
    await page.keyboard.press("Escape");
    await guide.waitFor({ state: "hidden" });
    await click("data-browser-selection-actions");
    await review("2 molecules");
    await page.getByRole("radio", { name: "Build a pipeline" }).click();
    await ready();
    await click("reuse-pipeline");
    await text("2 compounds", canvas()).waitFor();
    await canvas().getByRole("button", { name: "Run", exact: true }).click();
    await text("Choose your next step").waitFor();
    assert(await button("Run pipeline").isDisabled());
    await openResult("check-inputs");
    await text("This run stopped").waitFor();
    await click("failure-logs-");
    await text("Example input problem").waitFor();
    await click("failure-details-");
    await click("failure-tool-");
    await text("RosettaLigand").waitFor();
    await ready();
    assert.match(await main().ariaSnapshot(), /combobox "Project .*Alpha/);
    console.log("PASS compound collection, incomplete draft, job log and correction route");
}

async function reuse(browser) {
    await login(browser, "anita");
    await choose("View", "Full");
    await openResult();
    await click("cofolding-class-exercise-model-0-continue");
    await exact("Save shortlist").click();
    await page.getByRole("textbox", { name: "Shortlist name" }).fill("One record");
    await button("Save private shortlist").click();
    await text("Saved privately", page.getByTestId("stPopoverBody")).waitFor();
    // A new sign-in must reload the saved shortlist and recheck the original access.
    await login(browser, "anita");
    await openResult();
    await exact("Use results").click();
    await click("saved-records-");
    await exact("Open shortlist").click();
    await review("Private shortlist");
    await review("1 record · 1 distinct molecule · 1 saved structure");
    await button("Review analysis").click();
    await button("Queue analysis").click();
    await text("Job SIMULATED-2").waitFor();
    await click("followup-open-analysis-job");
    await checkResult();
    console.log("PASS private shortlist across sign-ins and new analysis receipt");
}

async function saveResults(browser) {
    await login(browser, "anita");
    await openResult();
    await text("No saved collection found").waitFor();
    await click("cofolding-class-exercise-model-0-collect");
    const save = page.getByRole("dialog", { name: "Save to Data Browser" });
    await text("1 record · 1 molecule · 1 structure", save).waitFor();
    await text("Project members can see it", save).waitFor();
    await save.getByRole("button", { name: "Save to Data Browser", exact: true }).click();
    await text("Saved in Data Browser · 1 record").waitFor();
    await text("case-1").waitFor();
    assert.doesNotMatch(await main().innerText(), /case-2/);
    await click("result-origin-back");
    await text("Saved in Data Browser").waitFor();
    await click("cofolding-class-exercise-model-0-continue");
    await page.getByRole("radio", { name: "Save as dataset" }).click();
    await button("Save dataset").click();
    await review("Private dataset · class-exercise");
    await exact("View dataset", dialog()).click();
    const start = performance.now();
    await click("dataset-source-job-");
    await text("1 dataset").waitFor();
    await text("Saved in Data Browser").waitFor();
    console.log(`PASS model → Data Browser → source → dataset → source (${elapsed(start)} ms on return)`);
}

async function access(browser) {
    await login(browser, "ben");
    await navigate("datasets", "Datasets");
    await text("Lab samples", folder()).waitFor();
    const visible = await folder().locator("body").innerText();
    assert.doesNotMatch(visible, /Course library|Original|Chemistry|class-exercise/);
    await navigate("my-results", "My Results");
    await text("No jobs yet").waitFor();
    await navigate("data-browser", "Data Browser");
    assert.doesNotMatch(await main().innerText(), /class-exercise/);
    await login(browser, "instructor");
    await key("nav-settings").waitFor();
    await navigate("settings", "Settings");
    await text("Workstation health").waitFor();
    await click("settings-check-queues");
    await text("No scheduler report").waitFor();
    await click("studio-guide");
    const guide = page.getByTestId("stPopoverBody").filter({ hasText: "Check a workstation" });
    await guide.waitFor();
    await page.keyboard.press("Escape");
    await guide.waitFor({ state: "hidden" });
    await openResult();
    await text("No linked dataset").waitFor();
    await click("job-collection-");
    await text("Saved in Data Browser · 1 record").waitFor();
    await exact("Select page").click();
    await ready();
    await click("data-browser-selection-actions");
    await review("1 molecule · 1 structure");
    await review("class-exercise · Alpha");
    await navigateAfterClose();
    console.log("PASS private, project and lab visibility, administrator reuse and narrow layout");
}

async function navigateAfterClose() {
    await button("Close").click();
    await ready();
    await navigate("pipelines", "Pipelines");
    await text("Capabilities").waitFor();
    await ready();
    await choose("View", "Compact");
    assert.doesNotMatch(await main().innerText(), /Row cleanup|Capabilities/);
    await page.setViewportSize({ width: 390, height: 850 });
    await ready();
    assert(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
}

(async () => {
    const browser = await chromium.launch({ executablePath: process.env.CHROME_BIN,
        args: ["--disable-dev-shm-usage", "--no-proxy-server"] });
    try {
        for (const journey of [firstRun, pipeline, reuse, saveResults, access, layout]) {
            console.log("Checking", journey.name);
            await journey(browser);
            await ready();
        }
    } catch (error) {
        if (page && !page.isClosed()) {
            console.error((await main().innerText()).slice(-680));
            console.error((await page.getByRole("dialog").allInnerTexts()).join(" ").slice(-390));
        }
        throw error;
    } finally {
        await browser.close();
    }
})().catch(error => { console.error(error); process.exitCode = 1; });
