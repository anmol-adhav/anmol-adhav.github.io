/* BioFit · Enzyme kinetics lab (sample)
   Three linked modules:
     A. Michaelis–Menten — initial-velocity fit (Vmax, Km, kcat), with the
        classic linearisations (Lineweaver–Burk, Eadie–Hofstee, Hanes–Woolf)
        shown to bias the estimates, plus a substrate-inhibition scenario.
     B. Inhibition modes — competitive / uncompetitive / mixed / non-competitive
        velocity families and their diagnostic double-reciprocal patterns.
     C. IC50 vs Ki — dose–response inhibition, how IC50 shifts with [S], and the
        Cheng–Prusoff correction to the intrinsic Ki.
   Concentrations in µM, velocities in µM/s. Reuses BF.fit and BF.Plot.
   Mount with BF.Enzyme.mount(el, {module: "mm"}). */
(function () {
  "use strict";
  var BF = window.BF, h = BF.h;

  /* ── Rate laws ───────────────────────────────────────────────── */
  function mm(S, Vmax, Km) { return Vmax * S / (Km + S); }
  function subInhib(S, Vmax, Km, Kis) { return Vmax * S / (Km + S + S * S / Kis); }
  // inhibition: a = 1 + I/Ki (binds free E), b = 1 + I/Kii (binds ES)
  function vInhib(S, I, p) {
    var a = 1 + I / p.Ki, b = 1 + I / p.Kii;
    return p.Vmax * S / (p.Km * a + S * b);
  }

  /* ── Module A: Michaelis–Menten ──────────────────────────────── */
  function fitMM(S, v) {
    var g = { Vmax: Math.max.apply(null, v) * 1.1, Km: S[Math.floor(S.length / 2)] || 1 };
    var r = BF.fit({
      params: [{ name: "Vmax", value: g.Vmax, log: true }, { name: "Km", value: g.Km, log: true }],
      residuals: function (pr) { return S.map(function (s, i) { return mm(s, pr[0], pr[1]) - v[i]; }); },
      y: v, maxIter: 120
    });
    return r && r.ok ? r : null;
  }
  // Lineweaver–Burk: linear regression of 1/v on 1/S (the biased estimator)
  function fitLB(S, v) {
    var xs = [], ys = [];
    for (var i = 0; i < S.length; i++) if (S[i] > 0 && v[i] > 0) { xs.push(1 / S[i]); ys.push(1 / v[i]); }
    var n = xs.length, mx = xs.reduce(function (a, b) { return a + b; }, 0) / n, my = ys.reduce(function (a, b) { return a + b; }, 0) / n;
    var sxy = 0, sxx = 0;
    for (i = 0; i < n; i++) { sxy += (xs[i] - mx) * (ys[i] - my); sxx += (xs[i] - mx) * (xs[i] - mx); }
    var slope = sxy / sxx, intercept = my - slope * mx;
    var Vmax = 1 / intercept, Km = slope * Vmax;
    return { Vmax: Vmax, Km: Km };
  }

  var MM_BASE = { Vmax: 100, Km: 50, E: 0.01, top: 500, npts: 10, noise: 3, sub: false, Kis: 200, plot: "none", seed: 1 };
  var MM_SCEN = [
    { id: "textbook", name: "Textbook Michaelis–Menten", set: {},
      note: "A clean substrate titration: ten points from 0 to 10× Km. The hyperbola levels off at Vmax and passes half-maximal at Km. The non-linear fit recovers both; note how the Lineweaver–Burk line (switch the linearisation on) leans on the noisy low-[S] points." },
    { id: "lowS", name: "Substrate never reaches Km", set: { top: 40, npts: 8 },
      note: "Solubility or cost caps the titration below Km, so the curve barely bends. Vmax and Km become correlated and poorly defined — the fit extrapolates a plateau it never saw. Extend [S] above Km, or report kcat/Km (the low-[S] slope), which is still defined." },
    { id: "lbtrap", name: "Lineweaver–Burk distorts the fit", set: { noise: 6, plot: "lb" },
      note: "The double-reciprocal plot turns constant measurement noise into huge scatter at low [S] (large 1/S, large 1/v) and squashes the high-[S] points near the origin. A straight-line fit is then dominated by the least reliable data, biasing Vmax and Km. Compare the Lineweaver–Burk numbers with the non-linear fit." },
    { id: "subinhib", name: "Substrate inhibition", set: { sub: true, Kis: 150, Km: 40, top: 500, npts: 16 },
      note: "Some enzymes are slowed by excess substrate: the velocity rises, peaks, then falls. A plain Michaelis–Menten fit then underestimates Vmax and misreads Km, while the substrate-inhibition model, v = Vmax·S/(Km + S + S²/Ksi), captures the turnover. To characterise it you must sample the rising phase, below the peak at √(Km·Ksi)." }
  ];

  function moduleMM(root) {
    var st = Object.assign({}, MM_BASE);
    var chips = h("div", { class: "scenario-row", role: "group", "aria-label": "Scenarios" });
    var note = h("div", { class: "scenario-note" });
    var controls = h("div", { class: "panel" });
    var statRow = h("div", { class: "stat-row" });
    var plotEl = h("div"), linEl = h("div");
    var plot = new BF.Plot(plotEl, { height: 300 }), linPlot = new BF.Plot(linEl, { height: 240 });
    var linWrap = h("div", null, [h("p", { class: "plot-title", style: "margin-top:1rem", text: "Linearised plot" }), h("p", { class: "plot-sub", id: "lin-sub" }), linEl]);
    var qcEl = h("div");
    var sliders = [], timer = null;

    function simulate() {
      var rnd = BF.rng(st.seed * 131 + 7), S = [], v = [];
      for (var i = 0; i < st.npts; i++) {
        var s = st.top * (i + 1) / st.npts;
        var vt = st.sub ? subInhib(s, st.Vmax, st.Km, st.Kis) : mm(s, st.Vmax, st.Km);
        S.push(s); v.push(Math.max(vt + st.noise * rnd.gauss(), 0.01));
      }
      return { S: S, v: v };
    }
    function render() {
      if (timer) clearTimeout(timer);
      timer = setTimeout(function () {
        var d = simulate(), fit = fitMM(d.S, d.v), lb = fitLB(d.S, d.v);
        var sf = st.sub ? fitSub(d.S, d.v) : null;
        var grid = [];
        for (var i = 0; i <= 120; i++) grid.push(st.top * 1.02 * i / 120);
        var series = [{ kind: "points", data: d.S.map(function (s, i) { return [s, d.v[i]]; }), color: "--viz-ink", r: 4, label: "Data" }];
        if (fit) series.push({ kind: "line", data: grid.map(function (s) { return [s, mm(s, fit.values.Vmax, fit.values.Km)]; }), color: "--viz-1", width: 2, label: st.sub ? "plain MM fit (wrong)" : "MM fit", hover: false });
        if (sf && sf.ok) series.push({ kind: "line", data: grid.map(function (s) { return [s, subInhib(s, sf.values.Vmax, sf.values.Km, sf.values.Kis)]; }), color: "--viz-3", width: 2, dash: "5 3", label: "Substrate-inhibition fit", hover: false });
        plot.set({ xLabel: "[Substrate] (µM)", yLabel: "Initial velocity (µM/s)", series: series, forceLegend: true, yIncludeZero: true,
          vlines: fit ? [{ x: fit.values.Km, color: "--viz-2", label: "Km " + BF.sig(fit.values.Km, 3) }] : [],
          tipX: function (x) { return BF.sig(x, 3) + " µM"; }, tipY: function (y) { return BF.sig(y, 3) + " µM/s"; } });
        // linearisation
        var subEl = linWrap.querySelector("#lin-sub");
        if (st.plot === "none") { linWrap.style.display = "none"; }
        else {
          linWrap.style.display = "";
          var pts = [], xl = "", yl = "";
          d.S.forEach(function (s, i) {
            var vv = d.v[i];
            if (st.plot === "lb") { pts.push([1 / s, 1 / vv]); xl = "1 / [S] (µM⁻¹)"; yl = "1 / v (s/µM)"; }
            else if (st.plot === "eh") { pts.push([vv / s, vv]); xl = "v / [S]"; yl = "v (µM/s)"; }
            else { pts.push([s, s / vv]); xl = "[S] (µM)"; yl = "[S] / v (s)"; }
          });
          pts.sort(function (a, b) { return a[0] - b[0]; });
          linPlot.set({ xLabel: xl, yLabel: yl, series: [{ kind: "points", data: pts, color: "--viz-2", r: 3.5, label: "transformed" }], tipX: function (x) { return BF.sig(x, 3); }, tipY: function (y) { return BF.sig(y, 3); } });
          subEl.textContent = st.plot === "lb" ? "Double-reciprocal (Lineweaver–Burk): straight in theory, but it magnifies low-[S] noise." : st.plot === "eh" ? "Eadie–Hofstee: slope = −Km, y-intercept = Vmax." : "Hanes–Woolf: the best-behaved linear plot, but non-linear fitting is still preferred.";
        }
        statRow.innerHTML = "";
        var use = sf && sf.ok ? sf.values : (fit ? fit.values : null);
        if (use) {
          var rows = [["Vmax", BF.sig(use.Vmax, 3) + " µM/s", sf && sf.ok ? "substrate-inhib. fit" : "non-linear fit"],
            ["Km", BF.sig(use.Km, 3) + " µM", "half-saturation"],
            ["kcat", BF.sig(use.Vmax / st.E, 3) + " s⁻¹", "Vmax / [E]"]];
          if (sf && sf.ok) rows.push(["Ksi", BF.sig(use.Kis, 3) + " µM", "substrate inhibition"]);
          else rows.push(["kcat/Km", BF.sci(use.Vmax / st.E / use.Km * 1e6, 2) + " M⁻¹s⁻¹", "specificity"]);
          rows.forEach(function (s) {
            statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
          });
        }
        // QC
        var items = [];
        var kmRef = sf && sf.ok ? sf.values.Km : fit.values.Km;
        var reach = st.top / kmRef;
        items.push({ level: reach >= 5 ? "good" : reach >= 2 ? "warning" : "critical", label: reach >= 5 ? "Substrate spans past Km" : "Substrate range too low", tag: "top [S] ≈ " + BF.sig(reach, 2) + "× Km", detail: reach >= 5 ? "The titration reaches well above Km, so the plateau (Vmax) and the midpoint (Km) are both defined." : "Without data well above Km the plateau is extrapolated and Vmax/Km are correlated. Report kcat/Km if you cannot extend the range." });
        if (st.sub && sf && sf.ok) {
          items.push({ level: "critical", label: "Plain Michaelis–Menten fails here", tag: "velocity turns over", detail: "The downturn at high [S] is substrate inhibition. A plain MM fit (solid line) flattens to a wrong Vmax; the substrate-inhibition model v = Vmax·S/(Km + S + S²/Ksi) (dashed) captures it. Ksi ≈ " + BF.sig(sf.values.Kis, 3) + " µM. Its parameters are correlated, so sample the rising phase below the peak at √(Km·Ksi)." });
        } else if (fit && lb && isFinite(lb.Vmax) && lb.Vmax > 0) {
          var dev = Math.abs(lb.Km - fit.values.Km) / fit.values.Km;
          items.push({ level: dev < 0.15 ? "good" : "warning", label: "Non-linear vs Lineweaver–Burk", tag: "Km: fit " + BF.sig(fit.values.Km, 2) + " vs LB " + BF.sig(lb.Km, 2), detail: dev < 0.15 ? "The two agree here, but that breaks down as noise grows." : "The double-reciprocal estimate departs from the non-linear fit because it over-weights the noisy low-[S] points. Always quote the non-linear fit; use linear plots only to eyeball the mechanism." });
        }
        BF.renderQC(qcEl, items);
      }, 30);
    }
    function fitSub(S, v) {
      return BF.fit({ params: [{ name: "Vmax", value: Math.max.apply(null, v) * 1.5, log: true }, { name: "Km", value: 50, log: true }, { name: "Kis", value: 200, log: true }], residuals: function (p) { return S.map(function (s, i) { return subInhib(s, p[0], p[1], p[2]) - v[i]; }); }, y: v, maxIter: 150 });
    }
    function add(el) { sliders.push(el); controls.appendChild(el); return el; }
    controls.appendChild(h("h3", { text: "Enzyme" }));
    add(BF.slider({ label: "Vmax", min: 10, max: 300, step: 5, get: function () { return st.Vmax; }, set: function (v) { st.Vmax = v; }, fmt: function (v) { return Math.round(v) + " µM/s"; }, onChange: render }));
    add(BF.slider({ label: "Km", min: 2, max: 300, log: true, get: function () { return st.Km; }, set: function (v) { st.Km = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    add(BF.slider({ label: "[Enzyme] (for kcat)", min: 0.001, max: 0.1, log: true, get: function () { return st.E; }, set: function (v) { st.E = v; }, fmt: function (v) { return BF.sig(v, 2) + " µM"; }, onChange: render }));
    add(BF.checkbox({ label: "Substrate inhibition", get: function () { return st.sub; }, set: function (v) { st.sub = v; }, onChange: render }));
    add(BF.slider({ label: "Substrate-inhibition Ksi", min: 30, max: 1000, log: true, get: function () { return st.Kis; }, set: function (v) { st.Kis = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    controls.appendChild(h("h3", { text: "Assay" }));
    add(BF.slider({ label: "Highest [S]", min: 20, max: 1500, log: true, get: function () { return st.top; }, set: function (v) { st.top = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    add(BF.slider({ label: "Points", min: 5, max: 16, step: 1, get: function () { return st.npts; }, set: function (v) { st.npts = Math.round(v); }, fmt: function (v) { return String(Math.round(v)); }, onChange: render }));
    add(BF.slider({ label: "Noise", min: 0.5, max: 15, step: 0.5, get: function () { return st.noise; }, set: function (v) { st.noise = v; }, fmt: function (v) { return BF.sig(v, 2) + " µM/s"; }, onChange: render }));
    var plotSel = h("select", { "aria-label": "Linearisation" }, [h("option", { value: "none", text: "None" }), h("option", { value: "lb", text: "Lineweaver–Burk (1/v vs 1/S)" }), h("option", { value: "eh", text: "Eadie–Hofstee" }), h("option", { value: "hw", text: "Hanes–Woolf" })]);
    plotSel.addEventListener("change", function () { st.plot = plotSel.value; render(); });
    controls.appendChild(h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Show linearised plot" })]), plotSel]));
    controls.appendChild(h("div", { class: "btn-row" }, [h("button", { class: "btn ghost", type: "button", text: "New noise", onclick: function () { st.seed++; render(); } })]));

    function loadScenario(id) {
      var sc = MM_SCEN.filter(function (s) { return s.id === id; })[0] || MM_SCEN[0];
      st = Object.assign({}, MM_BASE, sc.set);
      sliders.forEach(function (s) { if (s.refresh) s.refresh(); });
      plotSel.value = st.plot;
      note.innerHTML = "<strong>" + BF.esc(sc.name) + "</strong>" + BF.esc(sc.note);
      chips.querySelectorAll(".chip").forEach(function (c) { c.setAttribute("aria-pressed", c.dataset.id === sc.id ? "true" : "false"); });
      render();
    }
    MM_SCEN.forEach(function (sc) { var b = h("button", { class: "chip", type: "button", "data-id": sc.id, text: sc.name, "aria-pressed": "false" }); b.addEventListener("click", function () { loadScenario(sc.id); }); chips.appendChild(b); });

    root.appendChild(chips); root.appendChild(note);
    root.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]),
      h("div", null, [h("div", { class: "panel" }, [statRow, plotEl, linWrap]), h("div", { class: "panel" }, [h("h3", { text: "Quality checks" }), qcEl])])]));
    loadScenario("textbook");
    document.addEventListener("bf-theme", render);
  }

  /* ── Module B: inhibition modes ──────────────────────────────── */
  var MODES = {
    competitive: { name: "Competitive", Ki: true, Kii: false, desc: "Inhibitor binds free enzyme and competes with substrate. Raises apparent Km, leaves Vmax unchanged. Lines cross on the 1/v axis." },
    uncompetitive: { name: "Uncompetitive", Ki: false, Kii: true, desc: "Inhibitor binds only the enzyme–substrate complex. Lowers both Km and Vmax by the same factor. Parallel Lineweaver–Burk lines." },
    noncompetitive: { name: "Non-competitive", Ki: true, Kii: true, locked: true, desc: "Inhibitor binds E and ES equally (Ki = Ki'). Lowers Vmax, leaves Km unchanged. Lines cross on the 1/[S] axis." },
    mixed: { name: "Mixed", Ki: true, Kii: true, desc: "Inhibitor binds both E and ES, but with different affinities. Changes both Km and Vmax. Lines cross off both axes." }
  };
  function moduleInhib(root) {
    var st = { mode: "competitive", Vmax: 100, Km: 50, Ki: 20, Kii: 20, Imax: 80, top: 500, lb: false };
    var controls = h("div", { class: "panel" });
    var note = h("div", { class: "scenario-note" });
    var statRow = h("div", { class: "stat-row" });
    var plotEl = h("div"), lbEl = h("div");
    var plot = new BF.Plot(plotEl, { height: 300 }), lbPlot = new BF.Plot(lbEl, { height: 240 });
    var lbWrap = h("div", null, [h("p", { class: "plot-title", style: "margin-top:1rem", text: "Lineweaver–Burk (diagnostic)" }), h("p", { class: "plot-sub", text: "The pattern of lines identifies the mechanism." }), lbEl]);
    var qcEl = h("div");

    function render() {
      var m = MODES[st.mode];
      var Is = [0, st.Imax * 0.25, st.Imax * 0.5, st.Imax], ramp = ["--ramp-1", "--ramp-2", "--ramp-3", "--ramp-5"];
      var grid = []; for (var i = 1; i <= 120; i++) grid.push(st.top * 1.02 * i / 120);
      var series = [], lbSeries = [];
      Is.forEach(function (I, idx) {
        var p = { Vmax: st.Vmax, Km: st.Km, Ki: m.Ki ? st.Ki : 1e12, Kii: m.Kii ? (m.locked ? st.Ki : st.Kii) : 1e12 };
        series.push({ kind: "line", data: grid.map(function (s) { return [s, vInhib(s, I, p)]; }), color: ramp[idx], width: 2, label: I === 0 ? "no inhibitor" : "[I] " + BF.sig(I, 2) + " µM", hover: false });
        lbSeries.push({ kind: "line", data: grid.filter(function (s) { return s >= st.top * 0.08; }).map(function (s) { return [1 / s, 1 / vInhib(s, I, p)]; }), color: ramp[idx], width: 2, label: I === 0 ? "no inhibitor" : "[I] " + BF.sig(I, 2), hover: false });
      });
      plot.set({ xLabel: "[Substrate] (µM)", yLabel: "Velocity (µM/s)", series: series, forceLegend: true, yIncludeZero: true, tipX: function (x) { return BF.sig(x, 3) + " µM"; }, tipY: function (y) { return BF.sig(y, 3); } });
      if (st.lb) { lbWrap.style.display = ""; lbPlot.set({ xLabel: "1 / [S] (µM⁻¹)", yLabel: "1 / v", series: lbSeries, forceLegend: true, xDomain: [0, 1 / (st.top * 0.08)], tipX: function (x) { return BF.sig(x, 3); }, tipY: function (y) { return BF.sig(y, 3); } }); }
      else lbWrap.style.display = "none";
      // apparent constants at top [I]
      var a = 1 + st.Imax / (m.Ki ? st.Ki : 1e12), b = 1 + st.Imax / (m.Kii ? (m.locked ? st.Ki : st.Kii) : 1e12);
      statRow.innerHTML = "";
      [["Mode", m.name, "mechanism"],
        ["App. Km", BF.sig(st.Km * a / b, 3) + " µM", "×" + BF.sig(a / b, 2) + " at top [I]"],
        ["App. Vmax", BF.sig(st.Vmax / b, 3) + " µM/s", "×" + BF.sig(1 / b, 2) + " at top [I]"]].forEach(function (s) {
        statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
      });
      note.innerHTML = "<strong>" + m.name + " inhibition.</strong> " + m.desc;
      BF.renderQC(qcEl, [
        { level: "info", label: "Apparent Km", tag: m.Ki && !(m.Kii && !m.locked) ? "rises with [I]" : m.locked ? "unchanged" : "changes", detail: "Competitive inhibitors raise apparent Km (substrate must out-compete them); uncompetitive lower it; non-competitive leave it unchanged; mixed change it either way." },
        { level: "info", label: "Apparent Vmax", tag: m.Kii ? "falls with [I]" : "unchanged", detail: "Anything that binds the ES complex (uncompetitive, non-competitive, mixed) lowers Vmax; a purely competitive inhibitor does not, because saturating substrate still reaches full rate." },
        { level: "info", label: "Reading the double-reciprocal plot", detail: "Lines crossing on the y-axis (1/v) = competitive; parallel = uncompetitive; crossing on the x-axis (1/[S]) = non-competitive; crossing elsewhere = mixed. Turn on the Lineweaver–Burk plot to see the signature." }
      ]);
    }
    function add(el) { controls.appendChild(el); }
    controls.appendChild(h("h3", { text: "Inhibition" }));
    var modeSel = h("select", { "aria-label": "Mode" }, Object.keys(MODES).map(function (k) { return h("option", { value: k, text: MODES[k].name }); }));
    modeSel.addEventListener("change", function () { st.mode = modeSel.value; render(); });
    controls.appendChild(h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Mechanism" })]), modeSel]));
    add(BF.slider({ label: "Ki (binds free E)", min: 2, max: 300, log: true, get: function () { return st.Ki; }, set: function (v) { st.Ki = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    add(BF.slider({ label: "Ki' (binds ES, mixed only)", min: 2, max: 300, log: true, get: function () { return st.Kii; }, set: function (v) { st.Kii = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    add(BF.slider({ label: "Highest [I]", min: 5, max: 300, log: true, get: function () { return st.Imax; }, set: function (v) { st.Imax = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    add(BF.slider({ label: "Km", min: 5, max: 300, log: true, get: function () { return st.Km; }, set: function (v) { st.Km = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    add(BF.checkbox({ label: "Show Lineweaver–Burk diagnostic", get: function () { return st.lb; }, set: function (v) { st.lb = v; }, onChange: render }));
    root.appendChild(note);
    root.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]), h("div", null, [h("div", { class: "panel" }, [statRow, plotEl, lbWrap]), h("div", { class: "panel" }, [h("h3", { text: "Diagnosis" }), qcEl])])]));
    render();
    document.addEventListener("bf-theme", render);
  }

  /* ── Module C: IC50 vs Ki ────────────────────────────────────── */
  function moduleIC50(root) {
    var st = { mode: "competitive", Km: 50, Ki: 5, S: 50, Vmax: 100 };
    var controls = h("div", { class: "panel" });
    var note = h("div", { class: "scenario-note" });
    var statRow = h("div", { class: "stat-row" });
    var plotEl = h("div"); var plot = new BF.Plot(plotEl, { height: 300 });
    var qcEl = h("div");

    function pFor() { var m = MODES[st.mode]; return { Vmax: st.Vmax, Km: st.Km, Ki: m.Ki ? st.Ki : 1e12, Kii: m.Kii ? (m.locked ? st.Ki : st.Ki) : 1e12 }; }
    function activity(I, S) { var p = pFor(); return vInhib(S, I, p) / vInhib(S, 0, p); }
    function ic50For(S) {
      // bisection on log I where activity = 0.5
      var lo = 1e-4, hi = 1e7;
      for (var k = 0; k < 60; k++) { var mid = Math.sqrt(lo * hi); if (activity(mid, S) > 0.5) lo = mid; else hi = mid; }
      return Math.sqrt(lo * hi);
    }
    function chengPrusoff(ic50, S) {
      var m = MODES[st.mode];
      if (st.mode === "competitive") return ic50 / (1 + S / st.Km);
      if (st.mode === "uncompetitive") return ic50 / (1 + st.Km / S);
      return ic50; // non-competitive: Ki = IC50
    }
    function render() {
      var grid = []; for (var e = -2; e <= 5; e += 0.05) grid.push(Math.pow(10, e));
      var Sset = [st.S, st.S * 5, st.S / 5], cols = ["--viz-1", "--viz-2", "--viz-3"];
      var series = [];
      Sset.forEach(function (S, i) { series.push({ kind: "line", data: grid.map(function (I) { return [I, activity(I, S) * 100]; }), color: cols[i], width: i === 0 ? 2.4 : 1.8, dash: i === 0 ? false : "5 3", label: "[S] = " + BF.sig(S, 2) + " µM (" + BF.sig(S / st.Km, 2) + "× Km)", hover: false }); });
      var ic = ic50For(st.S);
      plot.set({ xLog: true, xLabel: "[Inhibitor] (µM)", yLabel: "Residual activity (%)", series: series, forceLegend: true, yDomain: [0, 105],
        vlines: [{ x: ic, color: "--viz-1", label: "IC50 " + BF.sig(ic, 2) }], hlines: true,
        xFmt: function (x) { return BF.sig(x, 2); }, tipX: function (x) { return BF.sig(x, 3) + " µM"; }, tipY: function (y) { return BF.sig(y, 3) + "%"; } });
      var ki = chengPrusoff(ic, st.S);
      statRow.innerHTML = "";
      [["IC50 (at this [S])", BF.sig(ic, 3) + " µM", BF.sig(st.S / st.Km, 2) + "× Km"],
        ["Ki (Cheng–Prusoff)", BF.sig(ki, 3) + " µM", "intrinsic"],
        ["IC50 / Ki", BF.sig(ic / ki, 2), "shift from [S]"]].forEach(function (s) {
        statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
      });
      var cp = st.mode === "competitive" ? "Ki = IC50 / (1 + [S]/Km)" : st.mode === "uncompetitive" ? "Ki = IC50 / (1 + Km/[S])" : "Ki = IC50 (independent of [S])";
      note.innerHTML = "<strong>IC50 is not an intrinsic constant.</strong> It is the inhibitor concentration that halves activity <em>at one substrate concentration</em>. The three curves are the same inhibitor measured at different [S]; for a competitive inhibitor the IC50 slides to the right as [S] rises, because substrate out-competes it. The Cheng–Prusoff correction recovers the true Ki: <code>" + cp + "</code>.";
      BF.renderQC(qcEl, [
        { level: "info", label: "Report Ki, not IC50, for competitive inhibitors", tag: "IC50 depends on [S]", detail: "An IC50 is only comparable to another measured at the same [S] relative to Km. Convert to Ki with Cheng–Prusoff, or always state the [S] used." },
        { level: st.mode === "uncompetitive" ? "info" : (st.S / st.Km > 3 ? "warning" : "good"), label: "Substrate concentration", tag: "[S] = " + BF.sig(st.S / st.Km, 2) + "× Km", detail: st.mode === "competitive" ? "High [S] inflates the IC50 of a competitive inhibitor; screening at [S] ≈ Km keeps IC50 within ~2× of Ki." : st.mode === "uncompetitive" ? "Uncompetitive inhibitors behave oppositely: high [S] lowers their IC50." : "Non-competitive IC50 equals Ki regardless of [S]." }
      ]);
    }
    function add(el) { controls.appendChild(el); }
    controls.appendChild(h("h3", { text: "Inhibitor" }));
    var modeSel = h("select", { "aria-label": "Mode" }, ["competitive", "uncompetitive", "noncompetitive"].map(function (k) { return h("option", { value: k, text: MODES[k].name }); }));
    modeSel.addEventListener("change", function () { st.mode = modeSel.value; render(); });
    controls.appendChild(h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Mechanism" })]), modeSel]));
    add(BF.slider({ label: "True Ki", min: 0.1, max: 100, log: true, get: function () { return st.Ki; }, set: function (v) { st.Ki = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    add(BF.slider({ label: "[Substrate] in the assay", min: 2, max: 500, log: true, get: function () { return st.S; }, set: function (v) { st.S = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    add(BF.slider({ label: "Km", min: 5, max: 300, log: true, get: function () { return st.Km; }, set: function (v) { st.Km = v; }, fmt: function (v) { return BF.sig(v, 3) + " µM"; }, onChange: render }));
    root.appendChild(note);
    root.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]), h("div", null, [h("div", { class: "panel" }, [statRow, plotEl]), h("div", { class: "panel" }, [h("h3", { text: "What it means" }), qcEl])])]));
    render();
    document.addEventListener("bf-theme", render);
  }

  /* ── Tabs ────────────────────────────────────────────────────── */
  var TABS = [
    { id: "mm", name: "Michaelis–Menten", fn: moduleMM },
    { id: "inhibition", name: "Inhibition modes", fn: moduleInhib },
    { id: "ic50", name: "IC50 vs Ki", fn: moduleIC50 }
  ];
  function mount(root, opts) {
    opts = opts || {};
    root.innerHTML = ""; root.classList.add("tool");
    var tabs = h("div", { class: "tool-tabs", role: "tablist" }), body = h("div");
    function select(id) {
      TABS.forEach(function (t) { tabs.querySelector('[data-id="' + t.id + '"]').setAttribute("aria-selected", String(t.id === id)); });
      body.innerHTML = ""; var pane = h("div"); body.appendChild(pane);
      TABS.filter(function (t) { return t.id === id; })[0].fn(pane);
    }
    TABS.forEach(function (t) { var b = h("button", { type: "button", role: "tab", "data-id": t.id, "aria-selected": "false", text: t.name }); b.addEventListener("click", function () { select(t.id); }); tabs.appendChild(b); });
    root.appendChild(tabs); root.appendChild(body);
    root.appendChild(h("p", { class: "muted", style: "margin-top:1rem", html: "Teaching tool: idealised steady-state kinetics (initial rates, single substrate), fitted with BioFit's least-squares core. Real assays need genuine initial-velocity conditions and controls; this does not replace dedicated kinetics software." }));
    var want = (opts.module && TABS.some(function (t) { return t.id === opts.module; })) ? opts.module : "mm";
    select(want);
  }

  BF.Enzyme = { mount: mount, mm: mm, subInhib: subInhib, vInhib: vInhib, fitMM: fitMM, fitLB: fitLB, MODES: MODES };
})();
