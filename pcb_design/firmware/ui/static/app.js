// app.js — frontend mínimo para NLTL_Lite firmware
// Requiere uPlot.iife.min.js cargado antes (CDN o copia local).

const $ = (sel) => document.querySelector(sel);
const API = (path, opts = {}) =>
  fetch("/api" + path, opts).then((r) => {
    if (!r.ok) throw new Error(r.status);
    return r.headers.get("content-type")?.includes("json") ? r.json() : r.text();
  });

let currentExp = null;
let currentMeta = null;
let chart = null;

// ---- bootstrap ------------------------------------------------------
async function boot() {
  await refreshStatus();
  setInterval(refreshStatus, 5000);
  await populateExperiments();
  await populateBias();
  await refreshRuns();
  bindBiasPresets();
  $("#run-btn").addEventListener("click", runExperiment);
}
boot().catch(console.error);

// ---- status --------------------------------------------------------
async function refreshStatus() {
  try {
    const s = await API("/status");
    $("#status").textContent =
      `up ${s.uptime_s}s · ${s.free_mem_kb} KB · ` +
      `${s.runs_stored} runs · ${s.temp_C ?? "?"}°C`;
    $("#pcb").textContent = `${s.pcb} · fw ${s.firmware}`;
  } catch (e) {
    $("#status").textContent = "offline";
  }
}

// ---- experiments ---------------------------------------------------
async function populateExperiments() {
  const list = await API("/experiments");
  const sel = $("#exp-select");
  sel.innerHTML = "";
  list.forEach((e) => {
    const opt = document.createElement("option");
    opt.value = e.id;
    opt.textContent = `${e.id} — ${e.name}`;
    sel.appendChild(opt);
  });
  sel.addEventListener("change", () => loadExperiment(sel.value));
  if (list.length) loadExperiment(list[0].id);
}

async function loadExperiment(id) {
  currentExp = id;
  currentMeta = await API("/experiments/" + id);
  $("#exp-desc").textContent = currentMeta.description;
  const form = $("#params-form");
  form.innerHTML = "";
  Object.entries(currentMeta.params).forEach(([k, spec]) => {
    const row = document.createElement("div");
    row.innerHTML =
      `<label>${k} <small>(${spec.unit})</small></label>
       <input name="${k}" value="${spec.default}"
              min="${spec.min}" max="${spec.max}" step="any" type="number">`;
    form.appendChild(row);
  });
}

async function runExperiment() {
  if (!currentExp) return;
  const data = {};
  $("#params-form").querySelectorAll("input").forEach((i) => {
    const v = parseFloat(i.value);
    data[i.name] = isNaN(v) ? i.value : v;
  });
  $("#run-btn").disabled = true;
  $("#run-status").textContent = "ejecutando…";
  try {
    const r = await API("/experiments/" + currentExp + "/run", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(data),
    });
    showResult(r);
    refreshRuns();
  } catch (e) {
    $("#run-status").textContent = "error: " + e.message;
  } finally {
    $("#run-btn").disabled = false;
    setTimeout(() => ($("#run-status").textContent = ""), 3000);
  }
}

function showResult(r) {
  const sum = $("#result-summary");
  sum.textContent = r.summary || "";
  sum.className = r.metrics?.ok ? "ok" : "fail";
  $("#metrics-json").textContent = JSON.stringify(r.metrics, null, 2);
  drawPlots(r.plots || []);
}

function drawPlots(plots) {
  if (!plots.length) return;
  const xs = plots[0].x;
  const series = [{}].concat(
    plots.map((p, i) => ({
      label: p.label,
      stroke: ["#58a6ff", "#3fb950", "#f0883e", "#a371f7",
               "#f85149", "#56d4dd", "#bf8700"][i % 7],
    }))
  );
  const data = [xs].concat(plots.map((p) => p.y));
  const opts = {
    width: $("#plot").clientWidth,
    height: 380,
    series,
    scales: { y: { auto: true } },
    axes: [{ label: "t" }, { label: "V" }],
  };
  if (chart) chart.destroy();
  chart = new uPlot(opts, data, $("#plot"));
}

// ---- bias ----------------------------------------------------------
async function populateBias() {
  const s = await API("/bias");
  const div = $("#bias-controls");
  div.innerHTML = "";
  Object.entries(s).forEach(([k, v]) => {
    const row = document.createElement("div");
    row.className = "bias-row";
    row.innerHTML =
      `<label>${k}</label>
       <input data-bus="${k}" type="number" step="0.1" min="0" max="10" value="${v}">
       <span>V</span>`;
    div.appendChild(row);
    row.querySelector("input").addEventListener("change", (e) => {
      const body = {};
      body[e.target.dataset.bus] = parseFloat(e.target.value);
      API("/bias", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(body),
      });
    });
  });
}

function bindBiasPresets() {
  document.querySelectorAll("[data-preset]").forEach((b) => {
    b.addEventListener("click", async () => {
      await API("/bias", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ preset: b.dataset.preset }),
      });
      populateBias();
    });
  });
}

// ---- runs ----------------------------------------------------------
async function refreshRuns() {
  const r = await API("/runs");
  const ul = $("#runs-list");
  ul.innerHTML = "";
  r.runs.slice().reverse().forEach((f) => {
    const li = document.createElement("li");
    li.innerHTML =
      `<a href="/api/runs/${f}" download>${f}</a>
       <button data-del="${f}">×</button>`;
    li.querySelector("button").addEventListener("click", async () => {
      await API("/runs/" + f, { method: "DELETE" });
      refreshRuns();
    });
    ul.appendChild(li);
  });
}
