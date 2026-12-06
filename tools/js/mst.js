/* BioFit · MST affinity fitting lab
   Simulates MST dose–response data (ligand titrated against a fixed,
   fluorescent target), fits 1:1 with ligand depletion (quadratic), Hill
   and naive hyperbolic models, and grades the fit with quality checks.
   Mount with BF.MST.mount(element, {scenario: "titration"}). */
(function () {
  "use strict";
  var BF = window.BF;
  var h = BF.h;

  /* ── Binding models: fraction of target bound ─────────────────── */
  function fbQuad(L, Kd, T) {
    var s = T + L + Kd;
    var disc = s * s - 4 * T * L;
    return (s - Math.sqrt(Math.max(disc, 0))) / (2 * T);
  }
  function fbHill(L, EC, n) {
    var a = Math.pow(L / EC, n);
    return a / (1 + a);
  }
  function fbHyp(L, Kd) { return L / (Kd + L); }

  var MODELS = {
    quad: { label: "1:1 Kd model (with ligand depletion)", short: "Kd model", color: "--viz-1", dash: false },
    hill: { label: "Hill model", short: "Hill", color: "--viz-2", dash: "7 4" },
    hyp: { label: "Naive hyperbola (no depletion)", short: "Naive hyperbola", color: "--viz-3", dash: "2 4" }
  };

  /* ── Fitting ───────────────────────────────────────────────────── */
  function initialGuesses(pts) {
    var s = pts.slice().sort(function (a, b) { return a.L - b.L; });
    var k = Math.min(3, Math.max(1, Math.floor(s.length / 4)));
    var lo = s.slice(0, k).reduce(function (a, p) { return a + p.y; }, 0) / k;
    var hi = s.slice(-k).reduce(function (a, p) { return a + p.y; }, 0) / k;
    var mid = (lo + hi) / 2, Lmid = Math.sqrt(s[0].L * s[s.length - 1].L);
    for (var i = 1; i < s.length; i++) {
      var a = s[i - 1].y - mid, b = s[i].y - mid;
      if ((a <= 0 && b >= 0) || (a >= 0 && b <= 0)) {
        var t = Math.abs(a) / (Math.abs(a) + Math.abs(b) || 1);
        Lmid = Math.pow(10, Math.log10(s[i - 1].L) + t * (Math.log10(s[i].L) - Math.log10(s[i - 1].L)));
        break;
      }
    }
    return { Fu: lo, Fb: hi, Lmid: Lmid, Lmin: s[0].L, Lmax: s[s.length - 1].L };
  }

  function fitModel(type, pts, T) {
    var g = initialGuesses(pts);
    var ys = pts.map(function (p) { return p.y; });
    var starts;
    if (type === "quad") starts = [Math.max(g.Lmid - T / 2, g.Lmid / 20), g.Lmid / 10, g.Lmid * 10];
    else starts = [g.Lmid, g.Lmid / 10, g.Lmid * 10];
    var best = null;
    starts.forEach(function (k0) {
      var params, f;
      if (type === "hill") {
        params = [{ name: "K", value: k0, log: true }, { name: "n", value: 1, log: true }, { name: "Fu", value: g.Fu }, { name: "Fb", value: g.Fb }];
        f = function (p) { return pts.map(function (q) { return p[2] + (p[3] - p[2]) * fbHill(q.L, p[0], p[1]) - q.y; }); };
      } else if (type === "quad") {
        params = [{ name: "K", value: k0, log: true }, { name: "Fu", value: g.Fu }, { name: "Fb", value: g.Fb }];
        f = function (p) { return pts.map(function (q) { return p[1] + (p[2] - p[1]) * fbQuad(q.L, p[0], T) - q.y; }); };
      } else {
        params = [{ name: "K", value: k0, log: true }, { name: "Fu", value: g.Fu }, { name: "Fb", value: g.Fb }];
        f = function (p) { return pts.map(function (q) { return p[1] + (p[2] - p[1]) * fbHyp(q.L, p[0]) - q.y; }); };
      }
      var r = BF.fit({ params: params, residuals: f, y: ys });
      if (r.ok && (!best || r.ssr < best.ssr - 1e-12)) best = r;
    });
    if (!best) return null;
    best.type = type;
    var v = best.values;
    best.curve = function (L) {
      if (type === "hill") return v.Fu + (v.Fb - v.Fu) * fbHill(L, v.K, v.n);
      if (type === "quad") return v.Fu + (v.Fb - v.Fu) * fbQuad(L, v.K, T);
      return v.Fu + (v.Fb - v.Fu) * fbHyp(L, v.K);
    };
    best.fb = function (L) {
      if (type === "hill") return fbHill(L, v.K, v.n);
      if (type === "quad") return fbQuad(L, v.K, T);
      return fbHyp(L, v.K);
    };
    return best;
  }

  /* ── Simulation ───────────────────────────────────────────────── */
  function simulate(st) {
    var rnd = BF.rng(st.seed * 7919 + 13);
    var F0 = 850, Fbase = 1200;
    var out = { L: [], reps: [], finit: [] };
    for (var i = st.npts - 1; i >= 0; i--) {
      var L = st.top / Math.pow(2, i);
      var fb = st.n === 1 ? fbQuad(L, st.Kd, st.T) : fbHill(L, st.Kd, st.n);
      var reps = [];
      for (var r = 0; r < st.reps; r++) {
        var y = F0 + st.amp * fb + st.noise * rnd.gauss();
        if (st.agg) {
          // Aggregates form abruptly above a critical concentration: a steep,
          // non-saturable extra signal with extra scatter (particles in the capillary).
          var a4 = Math.pow(L / st.aggThr, 4), fa = a4 / (1 + a4);
          y += st.amp * 0.9 * fa + st.noise * 3 * fa * rnd.gauss();
        }
        reps.push(y);
      }
      out.L.push(L);
      out.reps.push(reps);
      out.finit.push(Fbase * (1 + (st.fluor ? st.fluorChange * fb : 0)) * (1 + 0.015 * rnd.gauss()));
    }
    return out;
  }

  /* ── Quality assessment ───────────────────────────────────────── */
  function assess(data, fits, primary, T, truth) {
    var items = [];
    var f = fits[primary];
    if (!f) return [{ level: "critical", label: "Fit failed", detail: "The model could not be fitted to these data." }];
    var v = f.values;
    var amp = Math.abs(v.Fb - v.Fu);
    var noise = f.rmse;
    var sn = amp / noise;
    var Lmin = Math.min.apply(null, data.L), Lmax = Math.max.apply(null, data.L);
    var kName = primary === "hill" ? "EC50" : "Kd";

    // 1. Signal to noise
    items.push({
      level: sn >= 12 ? "good" : sn >= 5 ? "warning" : "critical",
      label: "Signal-to-noise " + BF.sig(sn, 2),
      detail: "Response amplitude " + BF.sig(amp, 2) + " over residual noise " + BF.sig(noise, 2) +
        ". NanoTemper's rule of thumb: S/N above ~5 is usable, above ~12 is excellent." +
        (sn < 5 ? " Below 5, the fitted " + kName + " is easily pulled by a single noisy point." : "")
    });

    // 2. Precision of K
    var ci = f.ci.K, fold = ci && ci[1] / ci[0];
    var ciOk = ci && isFinite(ci[0]) && isFinite(ci[1]) && ci[0] > 0;
    items.push({
      level: !ciOk ? "critical" : fold <= 3 ? "good" : fold <= 10 ? "warning" : "critical",
      label: kName + " precision",
      tag: ciOk ? "95% CI ×" + BF.sig(fold, 2) + " wide" : "undetermined",
      detail: ciOk
        ? "95% confidence interval " + BF.fmtConc(ci[0]) + " – " + BF.fmtConc(ci[1]) + "." + (fold > 10 ? " An interval spanning more than a decade means the data do not pin down " + kName + "." : "")
        : "The covariance matrix is singular: the data cannot separate " + kName + " from the other parameters."
    });

    // 3. Titration regime (only meaningful for the depletion model / when T known)
    if (primary !== "hill" && T > 0) {
      var ratio = T / v.K;
      items.push({
        level: ratio < 0.5 ? "good" : ratio < 5 ? "warning" : "critical",
        label: ratio >= 5 ? "Titration regime: Kd is an upper bound" : "Target concentration vs Kd",
        tag: "[target]/Kd " + (ratio < 0.01 ? "< 0.01" : "= " + BF.sig(ratio, 2)),
        detail: ratio < 0.5
          ? "[target] (" + BF.fmtConc(T) + ") is well below Kd, so the curve midpoint reports affinity."
          : ratio < 5
            ? "[target] (" + BF.fmtConc(T) + ") is comparable to Kd. The depletion-corrected model handles this, but a simple hyperbola would read the midpoint (≈ Kd + [target]/2) as Kd."
            : "[target] (" + BF.fmtConc(T) + ") is " + BF.sig(ratio, 2) + "× the fitted Kd. The curve now titrates the target stoichiometrically: its midpoint sits near [target]/2 whatever the true Kd is. Report Kd < " + BF.fmtConc(ciOk ? ci[1] : T) + " and lower [target] if your fluorescence allows."
      });
    }

    // 4. Concentration coverage
    var fLo = f.fb(Lmin), fHi = f.fb(Lmax);
    var covLevel = fHi < 0.5 || fLo > 0.5 ? "critical" : fHi < 0.8 || fLo > 0.2 ? "warning" : "good";
    var r = f.corr && f.corr.K && f.corr.K.Fb;
    items.push({
      level: covLevel,
      label: "Concentration range covers both plateaus",
      tag: Math.round(fLo * 100) + "% → " + Math.round(fHi * 100) + "% bound",
      detail: fHi < 0.8
        ? "The highest concentration reaches only " + Math.round(fHi * 100) + "% saturation, so the bound plateau is extrapolated" + (isFinite(r) ? " (" + kName + "–F<sub>bound</sub> correlation r = " + BF.sig(r, 2) + ")" : "") + ". Extend the series upward if solubility allows."
        : fLo > 0.2
          ? "The lowest concentration is already " + Math.round(fLo * 100) + "% bound: the unbound baseline is not defined. Extend the dilution series downward."
          : "Lowest point ≈ " + Math.round(fLo * 100) + "% bound, highest ≈ " + Math.round(fHi * 100) + "%: both baselines are anchored by data."
    });

    // 5. Residual randomness
    var order = data.pts.map(function (p, i) { return i; }).sort(function (a, b) { return data.pts[a].L - data.pts[b].L; });
    var mean = {};
    data.pts.forEach(function (p, i) { var key = p.L; (mean[key] = mean[key] || []).push(f.residuals[i]); });
    var meanRes = Object.keys(mean).map(Number).sort(function (a, b) { return a - b; }).map(function (k) {
      var a = mean[k]; return a.reduce(function (s, x) { return s + x; }, 0) / a.length;
    });
    var rt = BF.runsTest(meanRes);
    if (isFinite(rt.p)) {
      items.push({
        level: rt.p < 0.01 ? "critical" : rt.p < 0.05 ? "warning" : "good",
        label: "Residuals look random",
        tag: rt.runs + " runs, " + BF.sig(rt.expected, 2) + " expected",
        detail: rt.p < 0.05
          ? "Residuals cluster on one side of the curve (runs test p = " + BF.sig(rt.p, 2) + "): the model shape does not match the data. Check the residual plot."
          : "No systematic pattern in the residuals (runs test p = " + BF.sig(rt.p, 2) + ")."
      });
    }
    void order;

    // 6. Model comparison: Kd model vs Hill
    if (fits.quad && fits.hill) {
      var w = BF.akaikeWeights([fits.quad.aicc, fits.hill.aicc]);
      var nci = fits.hill.ci.n, nv = fits.hill.values.n;
      var hillWins = fits.hill.aicc < fits.quad.aicc - 2;
      var nExcl1 = nci && (nci[0] > 1 || nci[1] < 1);
      items.push({
        level: hillWins && nExcl1 ? "warning" : "good",
        label: hillWins ? "Data favour a Hill model" : "1:1 model is adequate",
        tag: "Hill n = " + BF.sig(nv, 2) + (nci && isFinite(nci[0]) ? " (" + BF.sig(nci[0], 2) + "–" + BF.sig(nci[1], 2) + ")" : ""),
        detail: (hillWins
          ? "The Hill model is better supported (Akaike weight " + Math.round(w[1] * 100) + "%). "
          : "Adding a Hill coefficient is not justified (Akaike weight for the 1:1 model " + Math.round(w[0] * 100) + "%). ") +
          (nv > 1.3 && hillWins ? "A steep curve is <em>consistent with</em> positive cooperativity but is also produced by aggregation, ligand depletion fitted with the wrong model, or multiple non-equivalent sites. Confirm with an orthogonal method (e.g. ITC) before interpreting n." :
            nv < 0.75 && hillWins ? "A shallow curve (n < 1) often points to heterogeneous binding sites, a partially inactive target, or several binding events rather than negative cooperativity." : "")
      });
    }

    // 7. Ligand-induced fluorescence change
    if (data.finit && data.finit.length) {
      var fm = data.finit.reduce(function (a, b) { return a + b; }, 0) / data.finit.length;
      var dev = Math.max.apply(null, data.finit.map(function (x) { return Math.abs(x - fm) / fm; }));
      items.push({
        level: dev <= 0.1 ? "good" : dev <= 0.2 ? "warning" : "critical",
        label: "Initial fluorescence is constant",
        tag: "max deviation " + Math.round(dev * 100) + "%",
        detail: dev <= 0.1
          ? "Fluorescence stays within ±10% of the mean across the series."
          : "Fluorescence changes by up to " + Math.round(dev * 100) + "% with ligand. Run an SD test (denature samples) to see whether the change is binding-specific. If it is, fit the fluorescence change itself; if not, suspect adsorption, aggregation or quenching by the compound."
      });
    }

    // 8. Replicates
    if (data.nrep < 3) {
      items.push({ level: "info", label: "Replicates", tag: data.nrep + "×", detail: "Report Kd from at least three independent measurements, not technical repeats of one dilution series." });
    }

    // 9. Truth (simulation only)
    if (truth) {
      var inCI = ciOk && truth.K >= ci[0] && truth.K <= ci[1];
      items.push({
        level: "info",
        label: "Simulation truth",
        tag: inCI ? "inside the 95% CI" : "outside the 95% CI",
        detail: "True " + (truth.n === 1 ? "Kd" : "EC50 (Hill n = " + truth.n + ")") + " = " + BF.fmtConc(truth.K) + "; fitted " + kName + " = " + BF.fmtConc(v.K) + "." +
          (fits.hyp && primary !== "hyp" ? " The naive hyperbola would report " + BF.fmtConc(fits.hyp.values.K) + "." : "")
      });
    }
    return items;
  }

  /* ── Scenarios ────────────────────────────────────────────────── */
  var BASE = { Kd: 5e-6, n: 1, amp: 10, T: 50e-9, top: 500e-6, npts: 16, reps: 3, noise: 0.5, agg: false, aggThr: 60e-6, fluor: false, fluorChange: 0.35, seed: 1, primary: "quad", showHyp: false };
  var SCENARIOS = [
    { id: "clean", name: "Clean small-molecule binder", set: { Kd: 5e-6, T: 50e-9, top: 500e-6, amp: 10, noise: 0.5, reps: 3 },
      note: "A well-designed experiment: [target] far below Kd, a 16-point series spanning both plateaus, three replicates. Every check passes. Use it as the reference when you change one slider at a time." },
    { id: "titration", name: "Tight binder · titration regime", set: { Kd: 1e-9, T: 100e-9, top: 2e-6, amp: -8, noise: 0.4, reps: 3, showHyp: true, seed: 3 },
      note: "Kd is 1 nM but [target] is 100 nM. The curve's midpoint sits near [target]/2 regardless of Kd, so the data only bound Kd from above. The naive hyperbola reports ~50 nM, about 50× too weak. Slide [target] down to see the true affinity re-emerge." },
    { id: "weak", name: "Weak binder · no bound plateau", set: { Kd: 300e-6, T: 20e-9, top: 250e-6, amp: 6, noise: 0.5, reps: 3, seed: 5 },
      note: "Solubility caps the series at 250 µM, below Kd. With no bound plateau, F_bound and Kd trade off against each other and the confidence interval explodes. Raise the top concentration to see it collapse." },
    { id: "noisy", name: "Low signal-to-noise", set: { Kd: 2e-6, T: 20e-9, top: 100e-6, amp: 2.2, noise: 0.8, reps: 2, seed: 9 },
      note: "The binding is real but the amplitude is barely above the noise (S/N ≈ 3). Kd is poorly defined even though the curve 'looks sigmoidal'. Increase replicates or amplitude, or reduce noise, and watch the CI narrow." },
    { id: "aggregation", name: "Aggregation masquerading as cooperativity", set: { Kd: 40e-6, T: 50e-9, top: 1e-3, amp: 6, noise: 0.5, agg: true, aggThr: 100e-6, reps: 3, seed: 4 },
      note: "A true 1:1 binder (Kd 40 µM) whose compound aggregates above ~100 µM. The aggregate signal piles onto the top of the curve: a Hill fit reports n ≈ 2 and wins on AICc, and the 1:1 Kd is pushed about 2× too weak. Tell-tales: replicate scatter that grows at high concentration. Untick aggregation to compare." },
    { id: "coop", name: "Genuine positive cooperativity", set: { Kd: 1e-6, n: 2, T: 20e-9, top: 200e-6, amp: 12, noise: 0.5, reps: 3, primary: "hill", seed: 6 },
      note: "Data generated with a Hill coefficient of 2 (e.g. a ligand that binds a dimer cooperatively). The Hill model is strongly preferred and its n interval excludes 1, but the same picture can come from artefacts. MST alone cannot prove cooperativity." },
    { id: "fluor", name: "Ligand-induced fluorescence change", set: { Kd: 3e-6, T: 50e-9, top: 300e-6, amp: 7, noise: 0.5, fluor: true, fluorChange: 0.5, reps: 3, seed: 10 },
      note: "Binding raises the label's initial fluorescence by ~50%. The MST curve still looks fine, but the fluorescence check fails: run an SD test before trusting the MST signal. If the change is binding-specific, the fluorescence change itself becomes the readout." }
  ];

  function exampleCSV() {
    var st = Object.assign({}, BASE, SCENARIOS[0].set, { seed: 21 });
    var d = simulate(st);
    var lines = ["# Example: 16-point 1:1 dilution, 3 replicates (Fnorm, ‰). Concentrations in µM.", "concentration,rep1,rep2,rep3"];
    for (var i = d.L.length - 1; i >= 0; i--) {
      lines.push([Number((d.L[i] / 1e-6).toPrecision(4))].concat(d.reps[i].map(function (y) { return y.toFixed(2); })).join(","));
    }
    return lines.join("\n");
  }

  /* ── Data preparation shared by both modes ────────────────────── */
  function toData(L, reps, finit) {
    var pts = [], summary = [];
    L.forEach(function (x, i) {
      var ys = reps[i].filter(function (y) { return isFinite(y); });
      ys.forEach(function (y) { pts.push({ L: x, y: y }); });
      if (!ys.length) return;
      var m = ys.reduce(function (a, b) { return a + b; }, 0) / ys.length;
      var sd = ys.length > 1 ? Math.sqrt(ys.reduce(function (a, b) { return a + (b - m) * (b - m); }, 0) / (ys.length - 1)) : 0;
      summary.push([x, m, sd]);
    });
    var nrep = Math.max.apply(null, reps.map(function (r) { return r.filter(isFinite).length; }));
    return { L: L, pts: pts, summary: summary, finit: finit, nrep: nrep };
  }

  function fitAll(data, T, wantHyp) {
    var fits = {};
    fits.quad = T > 0 ? fitModel("quad", data.pts, T) : null;
    fits.hill = data.pts.length >= 6 ? fitModel("hill", data.pts, T) : null;
    if (wantHyp || !(T > 0)) fits.hyp = fitModel("hyp", data.pts, T);
    return fits;
  }

  /* ── UI ───────────────────────────────────────────────────────── */
  function mount(root, opts) {
    opts = opts || {};
    var st = Object.assign({}, BASE);
    var current = opts.scenario || "clean";
    root.innerHTML = "";
    root.classList.add("tool");

    // results area (shared)
    function resultsArea() {
      var statRow = h("div", { class: "stat-row" });
      var plotEl = h("div");
      var fluorWrap = h("div", { style: "display:none" });
      var fluorPlotEl = h("div");
      fluorWrap.appendChild(h("p", { class: "plot-title", text: "Initial fluorescence across the series" }));
      fluorWrap.appendChild(h("p", { class: "plot-sub", text: "Shaded band: ±10% of the mean." }));
      fluorWrap.appendChild(fluorPlotEl);
      var qcEl = h("div");
      var paramEl = h("div", { class: "table-wrap" });
      var tableEl = h("details", { class: "data-table" }, [h("summary", { text: "Show data table" })]);
      var plotPanel = h("div", { class: "panel" }, [
        h("p", { class: "plot-title", text: "Dose–response with fits" }),
        h("p", { class: "plot-sub", text: "Points: mean ± SD of replicates. Lower panel: residuals of the selected model." }),
        statRow, plotEl, fluorWrap, tableEl
      ]);
      var qcPanel = h("div", { class: "panel" }, [h("h3", { text: "Quality checks" }), qcEl, h("h3", { text: "Fitted parameters" }), paramEl]);
      var plot = new BF.Plot(plotEl, { height: 300, residuals: true });
      var fplot = new BF.Plot(fluorPlotEl, { height: 170 });
      return { el: h("div", null, [plotPanel, qcPanel]), plot: plot, fplot: fplot, fluorWrap: fluorWrap, statRow: statRow, qcEl: qcEl, paramEl: paramEl, tableEl: tableEl };
    }

    function renderResults(R, data, fits, primary, T, truth, yLabel) {
      var f = fits[primary];
      var Lmin = Math.min.apply(null, data.L), Lmax = Math.max.apply(null, data.L);
      var grid = [];
      var lo = Math.log10(Lmin) - 0.5, hi = Math.log10(Lmax) + 0.5;
      for (var i = 0; i <= 160; i++) grid.push(Math.pow(10, lo + ((hi - lo) * i) / 160));
      var series = [{ kind: "points", data: data.summary, color: "--viz-ink", label: "Data (mean ± SD)" }];
      ["quad", "hill", "hyp"].forEach(function (k) {
        if (!fits[k]) return;
        if (k === "hyp" && primary !== "hyp" && !(truth ? st.showHyp : R.showHyp)) return;
        series.push({ kind: "line", data: grid.map(function (L) { return [L, fits[k].curve(L)]; }), color: MODELS[k].color, dash: MODELS[k].dash, label: MODELS[k].short + (k === primary ? " (selected)" : ""), hover: false, width: k === primary ? 2.5 : 2 });
      });
      var vlines = [];
      if (f) vlines.push({ x: f.values.K, label: (primary === "hill" ? "EC50 " : "Kd ") + BF.fmtConc(f.values.K), color: MODELS[primary].color });
      if (T > 0 && primary !== "hill") vlines.push({ x: T, label: "[target]", color: "--viz-axis" });
      var resid = [];
      if (f) {
        var byL = {};
        data.pts.forEach(function (p, i) { (byL[p.L] = byL[p.L] || []).push(f.residuals[i]); });
        Object.keys(byL).forEach(function (k) {
          var a = byL[k], m = a.reduce(function (s, x) { return s + x; }, 0) / a.length;
          resid.push([Number(k), -m]);
        });
      }
      R.plot.set({
        xLog: true, xLabel: "Ligand concentration", yLabel: yLabel || "Fnorm (‰)",
        xFmt: function (v) { return BF.fmtConc(v, 2); },
        series: series, vlines: vlines,
        xDomain: [Math.pow(10, lo), Math.pow(10, hi)],
        residuals: f ? { yLabel: "Residual", series: [{ kind: "points", data: resid, color: MODELS[primary].color, r: 3.5 }] } : null,
        tip: function (d) { return "<strong>" + BF.fmtConc(d[0]) + "</strong><br>mean " + BF.sig(d[1], 4) + (d[2] ? " ± " + BF.sig(d[2], 2) : "") + (f ? "<br>fit " + BF.sig(f.curve(d[0]), 4) : ""); }
      });

      // fluorescence plot
      if (data.finit && data.finit.length) {
        var fm = data.finit.reduce(function (a, b) { return a + b; }, 0) / data.finit.length;
        R.fluorWrap.style.display = "";
        R.fplot.set({
          xLog: true, xLabel: "Ligand concentration", yLabel: "Fluorescence (counts)",
          xFmt: function (v) { return BF.fmtConc(v, 2); },
          xDomain: [Math.pow(10, lo), Math.pow(10, hi)],
          hbands: [{ y0: fm * 0.9, y1: fm * 1.1 }],
          yDomain: [fm * 0.7, fm * 1.45],
          series: [{ kind: "points", data: data.L.map(function (L, i) { return [L, data.finit[i]]; }), color: "--viz-ink", label: "Initial fluorescence" }],
          tip: function (d) { return "<strong>" + BF.fmtConc(d[0]) + "</strong><br>" + Math.round(d[1]) + " counts (" + (d[1] >= fm ? "+" : "−") + Math.abs(Math.round((d[1] / fm - 1) * 100)) + "%)"; }
        });
      } else R.fluorWrap.style.display = "none";

      // headline stats
      R.statRow.innerHTML = "";
      if (f) {
        var kn = primary === "hill" ? "EC50" : "Kd";
        var ci = f.ci.K;
        var ciTxt = ci && isFinite(ci[0]) ? "95% CI " + BF.fmtConc(ci[0], 2) + " – " + BF.fmtConc(ci[1], 2) : "CI undetermined";
        var stats = [[kn, BF.fmtConc(f.values.K), ciTxt]];
        if (primary === "hill") stats.push(["Hill n", BF.sig(f.values.n, 3), f.ci.n && isFinite(f.ci.n[0]) ? "95% CI " + BF.sig(f.ci.n[0], 2) + " – " + BF.sig(f.ci.n[1], 2) : ""]);
        stats.push(["S/N", BF.sig(Math.abs(f.values.Fb - f.values.Fu) / f.rmse, 2), "amplitude / noise"]);
        stats.push(["R²", isFinite(f.r2) ? f.r2.toFixed(3) : "–", "n = " + f.n + " points"]);
        stats.forEach(function (s) {
          R.statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
        });
      }
      BF.renderQC(R.qcEl, assess(data, fits, primary, T, truth));

      // parameter table
      var rows = "";
      var w = fits.quad && fits.hill ? BF.akaikeWeights([fits.quad.aicc, fits.hill.aicc]) : null;
      ["quad", "hill", "hyp"].forEach(function (k) {
        var ft = fits[k];
        if (!ft) return;
        var ci = ft.ci.K;
        rows += "<tr><td>" + MODELS[k].short + (k === primary ? " ★" : "") + "</td><td class='num'>" + BF.fmtConc(ft.values.K) + "</td><td class='num'>" + (ci && isFinite(ci[0]) ? BF.fmtConc(ci[0], 2) + " – " + BF.fmtConc(ci[1], 2) : "–") + "</td><td class='num'>" + (k === "hill" ? BF.sig(ft.values.n, 3) : "1") + "</td><td class='num'>" + BF.sig(ft.rmse, 2) + "</td><td class='num'>" + (isFinite(ft.aicc) ? ft.aicc.toFixed(1) : "–") + (w && k !== "hyp" ? " (" + Math.round(w[k === "quad" ? 0 : 1] * 100) + "%)" : "") + "</td></tr>";
      });
      R.paramEl.innerHTML = "<table class='result-table'><thead><tr><th>Model</th><th>Kd / EC50</th><th>95% CI</th><th>n</th><th>RMSE</th><th>AICc (weight)</th></tr></thead><tbody>" + rows + "</tbody></table>";

      // data table
      var dt = "<div class='table-wrap'><table class='result-table'><thead><tr><th>[Ligand]</th><th>Mean</th><th>SD</th>" + (f ? "<th>Fit</th>" : "") + (data.finit && data.finit.length ? "<th>Fluor.</th>" : "") + "</tr></thead><tbody>";
      data.summary.forEach(function (s, i) {
        dt += "<tr><td>" + BF.fmtConc(s[0]) + "</td><td class='num'>" + s[1].toFixed(2) + "</td><td class='num'>" + s[2].toFixed(2) + "</td>" + (f ? "<td class='num'>" + f.curve(s[0]).toFixed(2) + "</td>" : "") + (data.finit && data.finit.length ? "<td class='num'>" + Math.round(data.finit[i]) + "</td>" : "") + "</tr>";
      });
      R.tableEl.innerHTML = "<summary>Show data table</summary>" + dt + "</tbody></table></div>";
      return { fits: fits, data: data };
    }

    /* ── Simulate tab ── */
    var simPane = h("div");
    var chips = h("div", { class: "scenario-row", role: "group", "aria-label": "Demo scenarios" });
    var note = h("div", { class: "scenario-note" });
    var controls = h("div", { class: "panel" });
    var R1 = resultsArea();
    simPane.appendChild(chips);
    simPane.appendChild(note);
    simPane.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]), R1.el]));

    var sliders = [];
    var raf = null;
    function update() {
      if (raf) cancelAnimationFrame(raf);
      raf = requestAnimationFrame(function () {
        var d = simulate(st);
        var data = toData(d.L, d.reps, st.fluor ? d.finit : null);
        var fits = fitAll(data, st.T, true);
        renderResults(R1, data, fits, st.primary, st.T, { K: st.Kd, n: st.n });
      });
    }
    function add(el) { sliders.push(el); controls.appendChild(el); return el; }
    function sec(t) { controls.appendChild(h("h3", { text: t })); }
    var conc = function (v) { return BF.fmtConc(v); };
    sec("Binding truth");
    add(BF.slider({ label: "True Kd (EC50 if n ≠ 1)", min: 1e-11, max: 1e-2, log: true, get: function () { return st.Kd; }, set: function (v) { st.Kd = v; }, fmt: conc, onChange: update }));
    add(BF.slider({ label: "Hill coefficient n", min: 0.5, max: 3, step: 0.05, get: function () { return st.n; }, set: function (v) { st.n = Math.abs(v - 1) < 0.026 ? 1 : v; }, fmt: function (v) { return Math.abs(v - 1) < 0.026 ? "1 (1:1)" : v.toFixed(2); }, onChange: update, hint: "n = 1 simulates 1:1 binding with ligand depletion; other values use the Hill equation." }));
    add(BF.slider({ label: "Response amplitude ΔFnorm", min: -20, max: 20, step: 0.5, get: function () { return st.amp; }, set: function (v) { st.amp = v; }, fmt: function (v) { return v.toFixed(1) + " ‰"; }, onChange: update }));
    sec("Experiment design");
    add(BF.slider({ label: "[Fluorescent target]", min: 1e-11, max: 1e-5, log: true, get: function () { return st.T; }, set: function (v) { st.T = v; }, fmt: conc, onChange: update }));
    add(BF.slider({ label: "Highest ligand concentration", min: 1e-9, max: 5e-2, log: true, get: function () { return st.top; }, set: function (v) { st.top = v; }, fmt: conc, onChange: update, hint: "Followed by a 1:1 (two-fold) dilution series." }));
    add(BF.slider({ label: "Dilution points", min: 6, max: 16, step: 1, get: function () { return st.npts; }, set: function (v) { st.npts = Math.round(v); }, fmt: function (v) { return String(Math.round(v)); }, onChange: update }));
    add(BF.slider({ label: "Replicates", min: 1, max: 5, step: 1, get: function () { return st.reps; }, set: function (v) { st.reps = Math.round(v); }, fmt: function (v) { return Math.round(v) + "×"; }, onChange: update }));
    sec("Noise & artefacts");
    add(BF.slider({ label: "Noise σ", min: 0.05, max: 3, step: 0.05, get: function () { return st.noise; }, set: function (v) { st.noise = v; }, fmt: function (v) { return v.toFixed(2) + " ‰"; }, onChange: update }));
    add(BF.checkbox({ label: "Compound aggregates above a threshold", get: function () { return st.agg; }, set: function (v) { st.agg = v; }, onChange: update }));
    add(BF.slider({ label: "Aggregation threshold", min: 1e-7, max: 1e-2, log: true, get: function () { return st.aggThr; }, set: function (v) { st.aggThr = v; }, fmt: conc, onChange: update }));
    add(BF.checkbox({ label: "Ligand changes initial fluorescence", get: function () { return st.fluor; }, set: function (v) { st.fluor = v; }, onChange: update }));
    add(BF.slider({ label: "Fluorescence change at saturation", min: 0, max: 0.6, step: 0.01, get: function () { return st.fluorChange; }, set: function (v) { st.fluorChange = v; }, fmt: function (v) { return "+" + Math.round(v * 100) + "%"; }, onChange: update }));
    sec("Fitting");
    var modelSel = h("select", { "aria-label": "Model used for quality checks" }, [
      h("option", { value: "quad", text: "1:1 Kd model (ligand depletion)" }),
      h("option", { value: "hill", text: "Hill model" }),
      h("option", { value: "hyp", text: "Naive hyperbola" })
    ]);
    modelSel.addEventListener("change", function () { st.primary = modelSel.value; update(); });
    controls.appendChild(h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Model graded by the checks" })]), modelSel]));
    var hypBox = add(BF.checkbox({ label: "Overlay the naive hyperbola (ignores depletion)", get: function () { return st.showHyp; }, set: function (v) { st.showHyp = v; }, onChange: update }));
    void hypBox;
    controls.appendChild(h("div", { class: "btn-row" }, [
      h("button", { class: "btn ghost", type: "button", text: "New noise", onclick: function () { st.seed++; update(); } })
    ]));

    function loadScenario(id) {
      var sc = SCENARIOS.filter(function (s) { return s.id === id; })[0] || SCENARIOS[0];
      current = sc.id;
      st = Object.assign({}, BASE, sc.set);
      sliders.forEach(function (s) { if (s.refresh) s.refresh(); });
      modelSel.value = st.primary;
      note.innerHTML = "<strong>" + BF.esc(sc.name) + "</strong>" + BF.esc(sc.note);
      chips.querySelectorAll(".chip").forEach(function (c) { c.setAttribute("aria-pressed", c.dataset.id === sc.id ? "true" : "false"); });
      update();
    }
    SCENARIOS.forEach(function (sc) {
      var b = h("button", { class: "chip", type: "button", "data-id": sc.id, text: sc.name, "aria-pressed": "false" });
      b.addEventListener("click", function () { loadScenario(sc.id); });
      chips.appendChild(b);
    });

    /* ── Fit-your-data tab ── */
    var fitPane = h("div", { hidden: true });
    var ta = h("textarea", { class: "data-input", spellcheck: "false", "aria-label": "Paste MST data", placeholder: "concentration, rep1, rep2, rep3\n500, 859.8, 860.1, 859.5\n250, …" });
    var unitSel = h("select", { "aria-label": "Concentration unit" }, BF.concUnits.slice(0, 5).map(function (u) { return h("option", { value: u[0], text: u[0] }); }));
    unitSel.value = "µM";
    var tVal = h("input", { type: "number", value: "50", min: "0", step: "any", "aria-label": "Target concentration" });
    var tUnit = h("select", { "aria-label": "Target concentration unit" }, BF.concUnits.slice(1, 5).map(function (u) { return h("option", { value: u[0], text: u[0] }); }));
    tUnit.value = "nM";
    var model2 = h("select", { "aria-label": "Model" }, [
      h("option", { value: "quad", text: "1:1 Kd model (ligand depletion)" }),
      h("option", { value: "hill", text: "Hill model" }),
      h("option", { value: "hyp", text: "Naive hyperbola" })
    ]);
    var yLab = h("input", { type: "text", value: "Fnorm (‰)", "aria-label": "Response label" });
    var fileIn = h("input", { type: "file", accept: ".csv,.txt,.tsv", "aria-label": "Load a CSV file" });
    var errEl = h("div", { class: "err", role: "alert" });
    var R2 = resultsArea();
    R2.el.style.display = "none";
    var last = null;
    fileIn.addEventListener("change", function () {
      var file = fileIn.files && fileIn.files[0];
      if (!file) return;
      var rd = new FileReader();
      rd.onload = function () { ta.value = String(rd.result); runFit(); };
      rd.readAsText(file);
    });
    function runFit() {
      errEl.textContent = "";
      var tbl = BF.parseTable(ta.value);
      if (!tbl.rows.length) { errEl.textContent = "No numeric rows found. Paste concentration in the first column and one or more response columns."; return; }
      var unit = BF.unitFactor(unitSel.value);
      var fluorCol = -1;
      if (tbl.header) tbl.header.forEach(function (c, i) { if (i > 0 && /fluor|f_?init|initial|counts/i.test(c)) fluorCol = i; });
      var L = [], reps = [], finit = [];
      tbl.rows.forEach(function (r) {
        if (!(r[0] > 0)) return;
        L.push(r[0] * unit);
        reps.push(r.filter(function (v, i) { return i > 0 && i !== fluorCol; }));
        if (fluorCol > 0) finit.push(r[fluorCol]);
      });
      if (L.length < 5) { errEl.textContent = "Need at least 5 concentrations with a positive value in the first column."; return; }
      var T = Number(tVal.value) * BF.unitFactor(tUnit.value);
      if (!(T >= 0)) { errEl.textContent = "Enter a valid target concentration."; return; }
      var data = toData(L, reps, fluorCol > 0 ? finit : null);
      if (data.pts.length < 5) { errEl.textContent = "Need at least 5 numeric response values."; return; }
      var primary = model2.value;
      if (primary === "quad" && !(T > 0)) { errEl.textContent = "The Kd model needs the target concentration. Enter it, or choose the Hill/hyperbola model."; return; }
      R2.el.style.display = "";
      R2.showHyp = primary === "hyp";
      last = renderResults(R2, data, fitAll(data, T, primary === "hyp"), primary, T, null, yLab.value || "Response");
      last.primary = primary; last.T = T;
    }
    function resultsCSV() {
      if (!last) return;
      var f = last.fits[last.primary], lines = ["# BioFit MST results", "model," + MODELS[last.primary].label, "target_M," + last.T];
      Object.keys(f.values).forEach(function (k) {
        var ci = f.ci[k] || [];
        lines.push(k + "," + f.values[k] + ",se," + (f.se[k] != null ? f.se[k] : "") + ",ci95_low," + (ci[0] != null ? ci[0] : "") + ",ci95_high," + (ci[1] != null ? ci[1] : ""));
      });
      lines.push("rmse," + f.rmse, "r2," + f.r2, "aicc," + f.aicc, "");
      assess(last.data, last.fits, last.primary, last.T, null).forEach(function (q) { lines.push("check," + q.level + ',"' + q.label.replace(/"/g, "'") + '"'); });
      lines.push("", "conc_M,mean,sd,fit");
      last.data.summary.forEach(function (s) { lines.push([s[0], s[1], s[2], f.curve(s[0])].join(",")); });
      BF.download("mst-fit-results.csv", lines.join("\n"));
    }
    var inputPanel = h("div", { class: "panel" }, [
      h("h3", { text: "Your data" }),
      h("p", { class: "muted", html: "One row per concentration: <code>concentration, response[, replicate 2, …]</code>. A header row is optional; a column whose header contains <em>fluorescence</em> is used for the initial-fluorescence check. Data stay in your browser." }),
      ta,
      h("div", { class: "ctrl", style: "margin-top:.5rem" }, [h("label", { class: "muted", text: "…or load a CSV/TXT file" }), fileIn]),
      h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Concentration unit (column 1)" })]), unitSel]),
      h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Fluorescent target concentration" })]), h("div", { style: "display:flex;gap:.4rem" }, [tVal, tUnit])]),
      h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Model" })]), model2]),
      h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Response axis label" })]), yLab]),
      h("div", { class: "btn-row" }, [
        h("button", { class: "btn", type: "button", text: "Fit", onclick: runFit }),
        h("button", { class: "btn ghost", type: "button", text: "Load example", onclick: function () { ta.value = exampleCSV(); unitSel.value = "µM"; tVal.value = "50"; tUnit.value = "nM"; runFit(); } }),
        h("button", { class: "btn ghost", type: "button", text: "Download results (CSV)", onclick: resultsCSV }),
        h("button", { class: "btn ghost", type: "button", text: "Download plot (SVG)", onclick: function () { if (last) BF.exportSVG(R2.plot, "mst-fit.svg"); } })
      ]),
      errEl
    ]);
    fitPane.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [inputPanel]), R2.el]));

    /* ── Tabs ── */
    var tabSim = h("button", { type: "button", role: "tab", "aria-selected": "true", text: "Simulate & learn" });
    var tabFit = h("button", { type: "button", role: "tab", "aria-selected": "false", text: "Fit your own data" });
    function select(which) {
      var sim = which === "sim";
      tabSim.setAttribute("aria-selected", String(sim));
      tabFit.setAttribute("aria-selected", String(!sim));
      simPane.hidden = !sim;
      fitPane.hidden = sim;
      if (sim) update(); else if (last) runFit();
    }
    tabSim.addEventListener("click", function () { select("sim"); });
    tabFit.addEventListener("click", function () { select("fit"); });
    root.appendChild(h("div", { class: "tool-tabs", role: "tablist" }, [tabSim, tabFit]));
    root.appendChild(simPane);
    root.appendChild(fitPane);
    root.appendChild(h("p", { class: "muted", style: "margin-top:1rem", html: "Teaching tool: fits are ordinary least squares with 95% CIs from the covariance matrix (log-space for Kd, so intervals are asymmetric). Validated against SciPy. It does not replace your instrument's analysis software." }));
    loadScenario(current);
    if (opts.tab === "fit") select("fit");
  }

  BF.MST = { mount: mount, simulate: simulate, fitModel: fitModel, assess: assess, fbQuad: fbQuad, fbHill: fbHill, SCENARIOS: SCENARIOS };
})();
