const $ = (id) => document.getElementById(id);
let allRows = [],
  charts = {};
const bandNames = { 1: "0–5 km", 2: "5–10 km", 3: "10–25 km", 4: "25–50 km" };
const DO_MIN = 5; // mg/L, minimum dissolved oxygen used in the notebook
const NEAR_KM = 10; // near stations: within 10 km of a data center
const FAR_KM = 25; // far stations: more than 25 km (up to 50 km)
const MIN_GROUP = 5; // smallest group size a test is run on

function mean(a) {
  const x = a.filter((v) => v !== null && Number.isFinite(v));
  return x.length ? x.reduce((s, v) => s + v, 0) / x.length : null;
}
function median(a) {
  const x = a
    .filter((v) => v !== null && Number.isFinite(v))
    .sort((p, q) => p - q);
  return x.length
    ? x.length % 2
      ? x[(x.length - 1) / 2]
      : (x[x.length / 2 - 1] + x[x.length / 2]) / 2
    : null;
}
function erfc(x) {
  const z = Math.abs(x),
    t = 1 / (1 + 0.5 * z),
    r =
      t *
      Math.exp(
        -z * z -
          1.26551223 +
          t *
            (1.00002368 +
              t *
                (0.37409196 +
                  t *
                    (0.09678418 +
                      t *
                        (-0.18628806 +
                          t *
                            (0.27886807 +
                              t *
                                (-1.13520398 +
                                  t *
                                    (1.48851587 +
                                      t * (-0.82215223 + t * 0.17087277)))))))),
      );
  return x >= 0 ? r : 2 - r;
}
function lgamma(x) {
  const c = [
    76.18009172947146, -86.50532032941677, 24.01409824083091,
    -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5,
  ];
  let y = x,
    t = x + 5.5,
    s = 1.000000000190015;
  t -= (x + 0.5) * Math.log(t);
  for (let j = 0; j < 6; j++) {
    y += 1;
    s += c[j] / y;
  }
  return -t + Math.log((2.5066282746310005 * s) / x);
}
function betacf(a, b, x) {
  const FPMIN = 1e-300,
    qab = a + b,
    qap = a + 1,
    qam = a - 1;
  let c = 1,
    d = 1 - (qab * x) / qap;
  if (Math.abs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  let h = d;
  for (let m = 1; m <= 300; m++) {
    const m2 = 2 * m;
    let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    h *= d * c;
    aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < 3e-14) break;
  }
  return h;
}
function betai(a, b, x) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(
    lgamma(a + b) -
      lgamma(a) -
      lgamma(b) +
      a * Math.log(x) +
      b * Math.log(1 - x),
  );
  return x < (a + 1) / (a + b + 2)
    ? (bt * betacf(a, b, x)) / a
    : 1 - (bt * betacf(b, a, 1 - x)) / b;
}
function rankData(a) {
  const idx = a.map((v, i) => [v, i]).sort((p, q) => p[0] - q[0]),
    ranks = new Array(a.length),
    ties = [];
  let i = 0;
  while (i < idx.length) {
    let j = i;
    while (j + 1 < idx.length && idx[j + 1][0] === idx[i][0]) j++;
    const r = (i + j) / 2 + 1;
    for (let k = i; k <= j; k++) ranks[idx[k][1]] = r;
    ties.push(j - i + 1);
    i = j + 1;
  }
  return { ranks, ties };
}
// Two-sided Mann-Whitney U (normal approximation, tie and continuity corrected)
function mannWhitney(x, y) {
  const n1 = x.length,
    n2 = y.length,
    N = n1 + n2,
    { ranks, ties } = rankData([...x, ...y]);
  let r1 = 0;
  for (let i = 0; i < n1; i++) r1 += ranks[i];
  const u1 = r1 - (n1 * (n1 + 1)) / 2,
    u = Math.max(u1, n1 * n2 - u1),
    mu = (n1 * n2) / 2,
    tieTerm = ties.reduce((s, t) => s + (t ** 3 - t), 0) / (N * (N - 1)),
    sigma = Math.sqrt(((n1 * n2) / 12) * (N + 1 - tieTerm));
  if (!sigma) return { u: u1, p: 1 };
  const z = (u - mu - 0.5) / sigma;
  return { u: u1, p: Math.min(1, erfc(z / Math.SQRT2)) };
}
// Spearman rank correlation with a t-distribution p-value
function spearman(x, y) {
  const n = x.length;
  if (n < 3) return null;
  const rx = rankData(x).ranks,
    ry = rankData(y).ranks,
    mx = mean(rx),
    my = mean(ry);
  let sxy = 0,
    sxx = 0,
    syy = 0;
  for (let i = 0; i < n; i++) {
    sxy += (rx[i] - mx) * (ry[i] - my);
    sxx += (rx[i] - mx) ** 2;
    syy += (ry[i] - my) ** 2;
  }
  if (!sxx || !syy) return null;
  const rho = sxy / Math.sqrt(sxx * syy);
  if (Math.abs(rho) >= 1) return { rho, p: 0, n };
  const t = rho * Math.sqrt((n - 2) / (1 - rho * rho)),
    df = n - 2;
  return { rho, p: betai(df / 2, 0.5, df / (df + t * t)), n };
}
function linreg(x, y) {
  const n = x.length;
  if (n < 3) return null;
  const mx = mean(x),
    my = mean(y);
  let sxy = 0,
    sxx = 0,
    syy = 0;
  for (let i = 0; i < n; i++) {
    sxy += (x[i] - mx) * (y[i] - my);
    sxx += (x[i] - mx) ** 2;
    syy += (y[i] - my) ** 2;
  }
  if (!sxx) return null;
  return { slope: sxy / sxx, r2: syy ? (sxy * sxy) / (sxx * syy) : 0 };
}

function log(message) {
  const li = document.createElement("li"),
    time = document.createElement("time");
  time.textContent = new Date().toLocaleTimeString();
  li.append(time, document.createTextNode(message));
  $("logList").prepend(li);
}
function num(v) {
  if (v === null || v === undefined || v === "") return null;
  const n = Number(v);
  return Number.isFinite(n) ? n : null;
}
function val(row, ...keys) {
  for (const k of keys) if (row[k] !== undefined) return row[k];
  return null;
}
function normalize(row) {
  return {
    station: val(row, "Station", "station"),
    region: val(row, "Region", "Region (nearest DC; else Outside)"),
    date: val(row, "Date", "Sample_Date"),
    ph: num(val(row, "pH")),
    do: num(val(row, "DO", "DO (mg/L)")), // blank stays blank: never filled in
    tds: num(val(row, "TDS", "TDS (mg/L)")),
    ammonia: num(val(row, "Ammonia", "Ammonia-N (mg/L)")),
    distance: num(val(row, "Distance_km", "Min distance to DC (km)")),
    band: num(val(row, "Band", "Distance band")),
  };
}
function fmt(v, d = 2) {
  return v === null || v === undefined || !Number.isFinite(v)
    ? "—"
    : v.toFixed(d);
}
function fmtP(p) {
  if (p === null || p === undefined || !Number.isFinite(p)) return "—";
  return p < 0.0001 ? "< 0.0001" : p.toFixed(4);
}
function pct(v) {
  return v === null || !Number.isFinite(v) ? "—" : v.toFixed(1) + "%";
}
function setText(id, text) {
  $(id).textContent = text;
}
function filtered() {
  return allRows.filter(
    (r) =>
      ($("region").value === "all" || r.region === $("region").value) &&
      ($("band").value === "all" || r.band === Number($("band").value)),
  );
}
function chart(id, type, labels, data, label, color = "#34765e") {
  if (charts[id]) charts[id].destroy();
  charts[id] = new Chart($(id), {
    type,
    data: {
      labels,
      datasets: [
        {
          label,
          data,
          backgroundColor: color,
          borderColor: color,
          borderWidth: 2,
          tension: 0.3,
          fill: false,
          spanGaps: true,
        },
      ],
    },
    options: {
      responsive: true,
      maintainAspectRatio: true,
      plugins: { legend: { display: false } },
      scales: {
        y: { beginAtZero: false, grid: { color: "#edf1ee" } },
        x: { grid: { display: false } },
      },
    },
  });
}
// One row per station, using the station's average reading (as in the notebook)
function stationTable(rows) {
  const map = new Map();
  rows.forEach((r) => {
    let s = map.get(r.station);
    if (!s) {
      s = {
        station: r.station,
        region: r.region,
        distance: null,
        dos: [],
        phs: [],
      };
      map.set(r.station, s);
    }
    if (s.distance === null && r.distance !== null) s.distance = r.distance;
    if (r.do !== null) s.dos.push(r.do);
    if (r.ph !== null) s.phs.push(r.ph);
  });
  return [...map.values()].map((s) => ({
    ...s,
    doMean: mean(s.dos),
    phMean: mean(s.phs),
  }));
}
function nearFar(stations, key) {
  const pick = (test) =>
      stations
        .filter(
          (s) => s.distance !== null && test(s.distance) && s[key] !== null,
        )
        .map((s) => s[key]),
    near = pick((d) => d <= NEAR_KM),
    far = pick((d) => d > FAR_KM);
  return {
    near,
    far,
    test:
      near.length >= MIN_GROUP && far.length >= MIN_GROUP
        ? mannWhitney(near, far)
        : null,
  };
}
function groupRows(rows, keyFn, keys, labelFn) {
  return keys
    .map((k) => {
      const g = rows.filter((r) => keyFn(r) === k),
        d = g.filter((r) => r.do !== null);
      return {
        label: labelFn(k),
        stations: new Set(g.map((r) => r.station)).size,
        stationsDo: new Set(d.map((r) => r.station)).size,
        readings: g.length,
        doReadings: d.length,
        meanPh: mean(g.map((r) => r.ph)),
        meanDo: mean(d.map((r) => r.do)),
        pctOk: d.length
          ? (d.filter((r) => r.do >= DO_MIN).length / d.length) * 100
          : null,
      };
    })
    .filter((x) => x.readings > 0);
}
function groupHtml(list) {
  return (
    list
      .map(
        (g) =>
          `<tr><td>${esc(g.label)}</td><td>${g.stations}</td><td>${g.stationsDo}</td><td>${g.readings.toLocaleString()}</td><td>${g.doReadings.toLocaleString()}</td><td>${fmt(g.meanPh)}</td><td>${fmt(g.meanDo)}</td><td>${pct(g.pctOk)}</td></tr>`,
      )
      .join("") ||
    '<tr><td colspan="8" class="empty">No data for the current filters.</td></tr>'
  );
}
function renderCards(rows, valid) {
  setText("total", rows.length.toLocaleString());
  setText(
    "stations",
    new Set(rows.map((r) => r.station)).size.toLocaleString(),
  );
  setText("avgdo", fmt(mean(valid.map((r) => r.do))));
  setText(
    "avgdoNote",
    valid.length
      ? "mg/L · " + valid.length.toLocaleString() + " readings"
      : "mg/L",
  );
  setText(
    "below",
    valid.length
      ? pct((valid.filter((r) => r.do < DO_MIN).length / valid.length) * 100)
      : "—",
  );
  setText("shown", rows.length + " rows");
  $("rows").innerHTML =
    rows
      .slice(0, 250)
      .map(
        (r) =>
          `<tr><td>${esc(r.station)}</td><td>${esc(r.region)}</td><td>${esc(dateText(r.date))}</td><td>${fmt(r.ph)}</td><td>${fmt(r.do)}</td><td>${fmt(r.tds)}</td><td>${fmt(r.ammonia)}</td><td>${r.distance === null ? "—" : fmt(r.distance, 1) + " km"}</td><td>${bandNames[r.band] || "—"}</td></tr>`,
      )
      .join("") ||
    '<tr><td colspan="9" class="empty">No rows match these filters.</td></tr>';
}
function renderCharts(rows) {
  const bands = [1, 2, 3, 4],
    regions = [...new Set(allRows.map((r) => r.region).filter(Boolean))].sort();
  chart(
    "doChart",
    "bar",
    bands.map((b) => bandNames[b]),
    bands.map((b) => mean(rows.filter((r) => r.band === b).map((r) => r.do))),
    "Average DO",
  );
  chart(
    "regionChart",
    "bar",
    regions,
    regions.map((g) =>
      mean(rows.filter((r) => r.region === g).map((r) => r.do)),
    ),
    "Average DO",
    "#679b7b",
  );
  const bins = Array.from({ length: 10 }, (_, i) => ({
    label: (5 + i * 0.5).toFixed(1),
    count: 0,
  }));
  rows
    .filter((r) => r.ph !== null)
    .forEach((r) => {
      bins[Math.max(0, Math.min(9, Math.floor((r.ph - 5) / 0.5)))].count++;
    });
  chart(
    "phChart",
    "bar",
    bins.map((b) => b.label),
    bins.map((b) => b.count),
    "pH readings",
    "#d39a4a",
  );
  const months = Array.from({ length: 12 }, (_, i) => i + 1),
    monthOf = (r) => {
      const d = r.date instanceof Date ? r.date : new Date(r.date);
      return d.getMonth() + 1;
    };
  chart(
    "monthChart",
    "line",
    months.map(String),
    months.map((m) =>
      mean(rows.filter((r) => monthOf(r) === m).map((r) => r.do)),
    ),
    "Average DO",
  );
}
function renderStats(rows, valid) {
  const st = stationTable(rows),
    doCmp = nearFar(st, "doMean"),
    phCmp = nearFar(st, "phMean"),
    pairs = st.filter((s) => s.distance !== null && s.doMean !== null),
    sp =
      pairs.length >= MIN_GROUP
        ? spearman(
            pairs.map((s) => s.distance),
            pairs.map((s) => s.doMean),
          )
        : null,
    reg =
      pairs.length >= MIN_GROUP
        ? linreg(
            pairs.map((s) => s.distance),
            pairs.map((s) => s.doMean),
          )
        : null,
    nearDo = median(doCmp.near),
    farDo = median(doCmp.far);
  setText("nearN", doCmp.near.length);
  setText("farN", doCmp.far.length);
  setText(
    "missing",
    rows.length ? pct(((rows.length - valid.length) / rows.length) * 100) : "—",
  );
  setText("nearDO", fmt(nearDo));
  setText("farDO", fmt(farDo));
  setText(
    "nearLow",
    doCmp.near.length
      ? pct(
          (doCmp.near.filter((v) => v < DO_MIN).length / doCmp.near.length) *
            100,
        )
      : "—",
  );
  setText("mwp", doCmp.test ? fmtP(doCmp.test.p) : "—");
  setText(
    "rho",
    sp
      ? fmt(sp.rho, 3) +
          " (p " +
          (sp.p < 0.0001 ? "< 0.0001" : "= " + fmtP(sp.p)) +
          ")"
      : "—",
  );
  setText(
    "slope",
    reg ? (reg.slope >= 0 ? "+" : "") + fmt(reg.slope, 3) + " mg/L" : "—",
  );
  setText("phNear", fmt(median(phCmp.near)));
  setText("phFar", fmt(median(phCmp.far)));
  setText("phP", phCmp.test ? fmtP(phCmp.test.p) : "—");

  const bands = groupRows(
      rows,
      (r) => r.band,
      [1, 2, 3, 4],
      (b) => bandNames[b],
    ),
    regions = [...new Set(rows.map((r) => r.region).filter(Boolean))].sort();
  $("bandBody").innerHTML = groupHtml(bands);
  $("regionBody").innerHTML = groupHtml(
    groupRows(
      rows,
      (r) => r.region,
      regions,
      (g) => g,
    ),
  );

  const stationsDo = st.filter((s) => s.doMean !== null).length;
  $("coverage").textContent = rows.length
    ? `DO was measured in ${valid.length.toLocaleString()} of ${rows.length.toLocaleString()} readings (${pct((valid.length / rows.length) * 100)}) and at ${stationsDo} of ${st.length} stations in this view. Missing values stay missing: nothing is estimated or filled in, and readings without DO are left out of every DO figure.`
    : "Upload the dataset to see how complete the data is.";

  const sig = (t) => t && t.p < 0.05;
  $("conclusion").textContent = doCmp.test
    ? `Near stations (within ${NEAR_KM} km, n = ${doCmp.near.length}) have a median DO of ${fmt(nearDo)} mg/L, compared with ${fmt(farDo)} mg/L at far stations (${FAR_KM}–50 km, n = ${doCmp.far.length}). ${sig(doCmp.test) ? "This difference is statistically significant" : "This difference is not statistically significant"} (Mann–Whitney p ${doCmp.test.p < 0.0001 ? "< 0.0001" : "= " + fmtP(doCmp.test.p)})${sp ? `, and DO tends to rise with distance (Spearman ρ = ${fmt(sp.rho, 2)})` : ""}. pH shows ${sig(phCmp.test) ? "a significant" : "no significant"} near/far difference. This is an association, not proof that data centers caused it: near stations sit in dense urban areas where sewage also lowers DO.`
    : "Not enough near and far stations with DO values in this view to run the comparison. Reset the filters to see the full study area.";
}
function render() {
  const rows = filtered(),
    valid = rows.filter((r) => r.do !== null);
  renderCards(rows, valid);
  renderCharts(rows);
  renderStats(rows, valid);
}
function esc(x) {
  return String(x ?? "—").replace(
    /[&<>"']/g,
    (c) =>
      ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[
        c
      ],
  );
}
function dateText(d) {
  if (!d) return "—";
  if (d instanceof Date) return d.toLocaleDateString();
  if (typeof d === "number" && window.XLSX)
    return XLSX.SSF.format("yyyy-mm-dd", d);
  return String(d).slice(0, 10);
}
function showPage(name) {
  document
    .querySelectorAll(".page")
    .forEach((p) => p.classList.toggle("active", p.id === "page-" + name));
  document
    .querySelectorAll(".nav-link")
    .forEach((b) => b.classList.toggle("active", b.dataset.page === name));
  if (name === "analysis") Object.values(charts).forEach((c) => c.resize());
  window.scrollTo({ top: 0, behavior: "smooth" });
}
document
  .querySelectorAll(".nav-link")
  .forEach((b) => b.addEventListener("click", () => showPage(b.dataset.page)));
$("clearLogs").addEventListener("click", () => {
  $("logList").innerHTML = "";
  log("Activity log cleared by user.");
});
$("file").addEventListener("change", async (e) => {
  const file = e.target.files[0];
  if (!file) return;
  try {
    let wb;
    if (file.name.toLowerCase().endsWith(".csv"))
      wb = XLSX.read(await file.text(), { type: "string" });
    else
      wb = XLSX.read(await file.arrayBuffer(), {
        type: "array",
        cellDates: true,
      });
    const sheet = wb.Sheets["Analysis_Data"] || wb.Sheets[wb.SheetNames[0]],
      parsed = XLSX.utils
        .sheet_to_json(sheet, { defval: null })
        .map(normalize)
        .filter((r) => r.station);
    // Study area = Bands 1-4 (within 50 km of a data-center site)
    allRows = parsed.filter((r) => r.band === null || r.band <= 4);
    const regions = [
      ...new Set(allRows.map((r) => r.region).filter(Boolean)),
    ].sort();
    $("region").innerHTML =
      '<option value="all">All regions</option>' +
      regions.map((r) => `<option>${esc(r)}</option>`).join("");
    $("region").value = "all";
    $("band").value = "all";
    $("status").textContent =
      file.name +
      " · " +
      allRows.length.toLocaleString() +
      " study-area readings";
    render();
    log(
      `Loaded ${file.name}: ${parsed.length.toLocaleString()} readings, ${allRows.length.toLocaleString()} within 50 km of a data center (study area). ${(parsed.length - allRows.length).toLocaleString()} readings beyond 50 km were left out.`,
    );
    if (!wb.Sheets["Analysis_Data"])
      log("Analysis_Data sheet not found; used the first worksheet instead.");
  } catch (err) {
    $("status").textContent = "Could not read file";
    log("Upload error: " + err.message);
    alert(
      "Could not read this file. Please use the project .xlsx workbook or a CSV file.",
    );
  }
});
$("region").addEventListener("change", () => {
  render();
  log("Region filter changed to " + $("region").value + ".");
});
$("band").addEventListener("change", () => {
  render();
  log(
    "Distance band filter changed to " +
      $("band").selectedOptions[0].text +
      ".",
  );
});
$("reset").addEventListener("click", () => {
  $("region").value = "all";
  $("band").value = "all";
  render();
  log("Filters reset.");
});
