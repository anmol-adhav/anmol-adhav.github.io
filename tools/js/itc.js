/* BioFit · ITC lab (isothermal titration calorimetry)
   Simulates a single-site titration: ligand from the syringe injected into
   protein in the cell, each injection releasing heat proportional to the
   complex formed. Shows the raw thermogram (power vs time) and the integrated
   isotherm (heat per mole of injectant vs molar ratio), fits a single-site
   model for N, Kd and ΔH, and derives ΔG and −TΔS. The c-value
   (c = N·[protein]/Kd) sets the isotherm shape and is the organising idea.
   Mount with BF.ITC.mount(el, {scenario: "textbook"}). */
(function () {
  "use strict";
  var BF = window.BF, h = BF.h;
  var R = 1.987204e-3;            // kcal/mol/K
  var T0 = 298.15;

  /* bound complex concentration for a single-site system (per litre) */
  function bound(St, Xt, Kd) {
    if (St <= 0 || Xt <= 0) return 0;
    var s = St + Xt + Kd;
    var disc = s * s - 4 * St * Xt;
    return (s - Math.sqrt(Math.max(disc, 0))) / 2;
  }

  /* Forward model: per-injection normalised heat (kcal per mole of injectant).
     Well-mixed overflow dilution: Mt = M0·e^(−v/V0), Xt = Xsyr·(1−e^(−v/V0)). */
  function titration(p) {
    var V0 = p.V0, dv = p.vinj, out = [];
    var prevQ = 0;
    for (var i = 1; i <= p.ninj; i++) {
      var v = i * dv;
      var f = Math.exp(-v / V0);
      var Mt = p.M0 * f;
      var Xt = p.Xsyr * (1 - f);
      var St = p.N * Mt;
      var b = bound(St, Xt, p.Kd);
      var Q = p.dH * b * V0;                 // kcal of heat content (relative to empty)
      var dn = p.Xsyr * dv;                  // moles injectant added this injection
      var ndh = (Q - prevQ) / dn + p.qdil;   // kcal/mol injectant, plus heat of dilution
      out.push({ i: i, ratio: Mt > 0 ? Xt / Mt : 0, ndh: ndh, Mt: Mt, Xt: Xt });
      prevQ = Q;
    }
    return out;
  }

  function cValue(p) { return p.N * p.M0 / p.Kd; }

  /* ── Fitting the integrated isotherm ─────────────────────────────
     Fits N, Kd (log), ΔH and a dilution offset by matching the forward
     model's per-injection NDH to the data, given the known cell/syringe
     setup (M0, Xsyr, V0, vinj). */
  function fitIsotherm(points, setup) {
    var y = points.map(function (d) { return d.ndh; });
    if (y.length < 5) return null;
    var first = y[0], last = y[y.length - 1];
    var dH0 = first - last, span = y.length;
    // N guess from the midpoint of the transition
    var half = (first + last) / 2, mid = span / 2;
    for (var i = 1; i < y.length; i++) if ((y[i - 1] - half) * (y[i] - half) <= 0) { mid = i; break; }
    var ratioAtMid = points[Math.min(mid, points.length - 1)].ratio || 1;
    function model(pr) {
      var p = { M0: setup.M0, Xsyr: setup.Xsyr, V0: setup.V0, vinj: setup.vinj, ninj: points.length, N: pr[0], Kd: pr[1], dH: pr[2], qdil: pr[3] };
      return titration(p).map(function (d) { return d.ndh; });
    }
    var r = BF.fit({
      params: [
        { name: "N", value: Math.max(ratioAtMid, 0.3), scale: 1 },
        { name: "Kd", value: Math.max(setup.M0 / 50, 1e-9), log: true },
        { name: "dH", value: dH0 !== 0 ? dH0 : -10, scale: 10 },
        { name: "qdil", value: last, scale: 1 }
      ],
      residuals: function (pr) { var m = model(pr); return m.map(function (v, i) { return v - y[i]; }); },
      y: y, maxIter: 200
    });
    if (!r.ok) return null;
    var v = r.values;
    r.N = v.N; r.Kd = v.Kd; r.dH = v.dH; r.qdil = v.qdil;
    r.dG = R * (setup.T || T0) * Math.log(v.Kd);     // kcal/mol (1 M standard state)
    r.mTdS = r.dG - v.dH;                              // −TΔS = ΔG − ΔH
    r.c = v.N * setup.M0 / v.Kd;
    // Per-injection model at the data's injections (for the table / residuals).
    r.curve = function (n) {
      var p = { M0: setup.M0, Xsyr: setup.Xsyr, V0: setup.V0, vinj: setup.vinj, ninj: n || points.length, N: v.N, Kd: v.Kd, dH: v.dH, qdil: v.qdil };
      return titration(p);
    };
    // Smooth isotherm over the same total volume, for drawing the fit line.
    r.smooth = function (m) {
      var total = points.length * setup.vinj, dv = total / m;
      var p = { M0: setup.M0, Xsyr: setup.Xsyr, V0: setup.V0, vinj: dv, ninj: m, N: v.N, Kd: v.Kd, dH: v.dH, qdil: v.qdil };
      return titration(p);
    };
    return r;
  }

  /* ── Raw thermogram ──────────────────────────────────────────── */
  function thermogram(p, inj, noise, seed) {
    var rnd = BF.rng(seed * 2311 + 7);
    var spacing = 150, tau = 18, dt = 2, baseline = 0;
    var tEnd = spacing * (inj.length + 1);
    var out = [];
    for (var t = 0; t <= tEnd; t += dt) {
      var power = baseline;
      for (var k = 0; k < inj.length; k++) {
        var t0 = spacing * (k + 1);
        if (t >= t0) {
          // heat of this injection (kcal) = ndh × moles injectant
          var dQ = inj[k].ndh * p.Xsyr * p.vinj; // kcal
          power += (dQ / tau) * Math.exp(-(t - t0) / tau);
        }
      }
      // kcal/s → µcal/s
      out.push([t, power * 1e9 + noise * 0.4 * rnd.gauss()]);
    }
    return out;
  }

  /* ── Quality checks ──────────────────────────────────────────── */
  function assess(st, fit, truthC) {
    var items = [];
    if (!fit) return [{ level: "critical", label: "Fit failed", detail: "The isotherm could not be fitted." }];
    var c = fit.c;
    // 1. c-value window
    items.push({
      level: c >= 1 && c <= 1000 ? "good" : (c > 1000 || c >= 0.5) ? "warning" : "critical",
      label: c >= 1 && c <= 1000 ? "c-value in the measurable window" : c > 1000 ? "c-value too high: Kd not determined" : "c-value too low: shallow isotherm",
      tag: "c = N·[protein]/Kd ≈ " + BF.sig(c, 2),
      detail: c >= 1 && c <= 1000
        ? "Between about 1 and 1000 the isotherm is sigmoidal, so its midpoint fixes N and its steepness fixes Kd. This is the sweet spot."
        : c > 1000
          ? "The binding is so tight that essentially every injected molecule binds until the protein is saturated: the isotherm is a rectangular step. N and ΔH are accurate, but Kd is only a lower limit on affinity. Lower the protein concentration, or measure Kd by a competition (displacement) titration."
          : "The transition is too gradual to locate: Kd and N trade off and neither is well determined. Raise the protein (and syringe) concentration to increase c, or fix N independently and use the low-c analysis."
    });

    // 2. saturation / molar ratio range
    var maxRatio = fit.curve()[fit.curve().length - 1].ratio;
    items.push({
      level: maxRatio >= 1.8 ? "good" : maxRatio >= 1.3 ? "warning" : "critical",
      label: maxRatio >= 1.8 ? "Titration reaches saturation" : "Titration stops short of saturation",
      tag: "final molar ratio " + BF.sig(maxRatio, 2) + "×",
      detail: maxRatio >= 1.8
        ? "The final molar ratio is well past equivalence, so the post-saturation baseline (the heat of dilution) is defined."
        : "Without a flat saturated baseline the fit cannot separate the heat of dilution from binding, which biases ΔH and Kd. Inject to at least ~2× the stoichiometric ratio (more syringe ligand or more injections)."
    });

    // 3. signal vs noise
    var amp = Math.abs(fit.dH), sn = amp / Math.max(st.noise * 2, 1e-9);
    items.push({
      level: sn >= 8 ? "good" : sn >= 3 ? "warning" : "critical",
      label: sn >= 8 ? "Strong heat signal" : "Weak heat signal",
      tag: "|ΔH| " + BF.sig(amp, 2) + " kcal/mol",
      detail: sn >= 8
        ? "The per-injection heats are well above the baseline noise."
        : "Small binding enthalpy gives small peaks that the noise swamps. Nearly entropy-driven binding (|ΔH| ≈ 0) is hard for ITC; raise the concentrations, or measure ΔH at another temperature and use ΔCp."
    });

    // 4. stoichiometry sanity
    var nearInt = Math.abs(fit.N - Math.round(fit.N));
    items.push({
      level: nearInt <= 0.1 ? "good" : nearInt <= 0.25 ? "warning" : "info",
      label: nearInt <= 0.1 ? "Stoichiometry near an integer" : "Non-integer stoichiometry",
      tag: "N ≈ " + BF.sig(fit.N, 3),
      detail: nearInt <= 0.1
        ? "N close to a whole number is consistent with a defined binding stoichiometry and fully active protein."
        : "N is the moles of sites per mole of macromolecule. A value below 1 usually means part of the protein is inactive or mis-quantified rather than true partial-site binding; ITC's N is a sensitive check on your active concentration."
    });

    // 5. heat of dilution
    items.push({
      level: Math.abs(fit.qdil) < Math.abs(fit.dH) * 0.15 ? "good" : "warning",
      label: Math.abs(fit.qdil) < Math.abs(fit.dH) * 0.15 ? "Heat of dilution is small" : "Large heat of dilution",
      tag: "offset " + BF.sig(fit.qdil, 2) + " kcal/mol",
      detail: Math.abs(fit.qdil) < Math.abs(fit.dH) * 0.15
        ? "The post-saturation baseline is small relative to the binding heat and has been subtracted in the fit."
        : "A large constant offset means the syringe and cell buffers are not matched, or the ligand has a big heat of dilution. Run a buffer-into-protein and ligand-into-buffer blank and subtract it; match buffers by dialysis."
    });

    // 6. thermodynamic signature
    if (c >= 1 && c <= 1000) {
      var enthalpyDriven = Math.abs(fit.dH) > Math.abs(fit.mTdS);
      items.push({
        level: "info", label: "Thermodynamic signature",
        tag: "ΔG " + BF.sig(fit.dG, 2) + " = ΔH " + BF.sig(fit.dH, 2) + " + (−TΔS) " + BF.sig(fit.mTdS, 2) + " kcal/mol",
        detail: "ITC's unique output: it splits the binding free energy into enthalpy and entropy in one experiment. This interaction is " +
          (enthalpyDriven ? "mainly enthalpy-driven (favourable ΔH), typical of specific hydrogen bonds and electrostatics." : "mainly entropy-driven (favourable −TΔS), typical of the hydrophobic effect and desolvation.") +
          " Two ligands with the same Kd can have opposite signatures, which is invisible to every other binding method."
      });
    }

    // 7. truth (simulation)
    if (truthC != null) {
      items.push({
        level: "info", label: "Simulation truth",
        tag: "true Kd " + BF.fmtConc(st.Kd) + " · c " + BF.sig(truthC, 2),
        detail: "True N = " + BF.sig(st.N, 2) + ", Kd = " + BF.fmtConc(st.Kd) + ", ΔH = " + BF.sig(st.dH, 2) + " kcal/mol." +
          (truthC > 1000 ? " At this c the fitted Kd is meaningless even though ΔH and N are recovered." : "")
      });
    }
    return items;
  }

  /* ── Scenarios ───────────────────────────────────────────────── */
  var BASE = { Kd: 1e-6, dH: -12, N: 1, M0: 30e-6, Xsyr: 300e-6, V0: 200e-6, vinj: 2e-6, ninj: 19, qdil: 0, noise: 0.03, T: 298.15, seed: 1 };
  var SCENARIOS = [
    { id: "textbook", name: "Textbook titration (c ≈ 30)", set: {},
      note: "A 1:1 interaction with Kd 1 µM, 30 µM protein in the cell and 300 µM ligand in the syringe: c ≈ 30. The thermogram shows large exothermic peaks that shrink as the protein saturates, and the integrated isotherm is a clean sigmoid whose midpoint gives N ≈ 1 and whose steepness gives Kd. This is what you aim for." },
    { id: "tight", name: "Tight binder — step (c ≫ 1000)", set: { Kd: 2e-9, dH: -14, M0: 30e-6 },
      note: "A 2 nM binder at the same 30 µM protein pushes c past 10,000. Every injected molecule binds until equivalence, so the isotherm is a rectangular step: N and ΔH are exact, but the step has no measurable slope, so Kd is only an upper limit. The fix is a competition titration against a weaker, known competitor. Lower [protein] to pull c back into range." },
    { id: "weak", name: "Weak binder — shallow (c < 1)", set: { Kd: 300e-6, dH: -8, M0: 50e-6, Xsyr: 1.2e-3, ninj: 25 },
      note: "A 300 µM binder gives c ≈ 0.17. The isotherm barely curves, so Kd and N cannot both be pinned down. You can still get Kd and ΔH if you fix N independently (the low-c method) and inject to a high molar ratio, as here. Otherwise raise the concentrations." },
    { id: "entropy", name: "Entropy-driven binding", set: { Kd: 1e-6, dH: -2.5, M0: 40e-6 },
      note: "Same 1 µM affinity as the textbook case, but now the binding is mostly entropy-driven (small ΔH, favourable −TΔS), as for a hydrophobic ligand shedding ordered water. The peaks are small, so the signal is weaker, and the sigmoid is shallower for a given c. ITC is the only method that sees this difference; MST, SPR and TSA would report the same Kd." },
    { id: "endothermic", name: "Endothermic binding (ΔH > 0)", set: { Kd: 2e-6, dH: 6, M0: 40e-6 },
      note: "Some interactions absorb heat on binding (ΔH positive), driven entirely by entropy. The injection peaks now point upward and the isotherm rises instead of falling. The analysis is identical; only the sign changes." },
    { id: "inactive", name: "Partly inactive protein (N < 1)", set: { Kd: 1e-6, dH: -12, N: 0.6, M0: 30e-6 },
      note: "The protein is only 60% active (or over-quantified by 40%), so the isotherm's midpoint falls at a molar ratio of ~0.6 instead of 1. ITC reads this straight off as N = 0.6: a sensitive, often sobering, check on your active concentration that other methods cannot give." },
    { id: "dilution", name: "Dominated by heat of dilution", set: { Kd: 1e-6, dH: -9, qdil: -3.5, M0: 30e-6, noise: 0.03 },
      note: "The syringe and cell buffers are mismatched, so every injection carries a large constant heat of dilution (here −3.5 kcal/mol) that sits under the binding signal and never returns to zero. A blank titration (ligand into buffer) must be subtracted before fitting, or ΔH and the baseline are wrong." }
  ];

  function exampleCSV() {
    var st = Object.assign({}, BASE, { seed: 23 });
    var inj = titration(st);
    var rnd = BF.rng(99);
    var lines = ["# Example ITC: integrated heats. Cell protein 30 µM, syringe 300 µM, cell 200 µL, 2 µL injections.",
      "molar_ratio,ndh_kcal_per_mol"];
    inj.forEach(function (d) { lines.push([d.ratio.toFixed(4), (d.ndh + st.noise * rnd.gauss()).toFixed(4)].join(",")); });
    return lines.join("\n");
  }

  /* ── UI ──────────────────────────────────────────────────────── */
  function mount(root, opts) {
    opts = opts || {};
    var st = Object.assign({}, BASE);
    root.innerHTML = "";
    root.classList.add("tool");

    function resultsArea() {
      var statRow = h("div", { class: "stat-row" });
      var thermoEl = h("div"), isoEl = h("div");
      var qcEl = h("div"), paramEl = h("div", { class: "table-wrap" }), tableEl = h("details", { class: "data-table" }, [h("summary", { text: "Show data table" })]);
      var tplot = new BF.Plot(thermoEl, { height: 190 });
      var iplot = new BF.Plot(isoEl, { height: 280 });
      var panel = h("div", { class: "panel" }, [
        h("p", { class: "plot-title", text: "Raw thermogram" }),
        h("p", { class: "plot-sub", text: "Power vs time; each peak is one injection (exothermic shown downward)." }),
        thermoEl,
        h("p", { class: "plot-title", style: "margin-top:1rem", text: "Binding isotherm" }),
        h("p", { class: "plot-sub", text: "Integrated heat per mole of injectant vs molar ratio. Line: single-site fit." }),
        statRow, isoEl, tableEl
      ]);
      var qcPanel = h("div", { class: "panel" }, [h("h3", { text: "Quality checks" }), qcEl, h("h3", { text: "Fitted values" }), paramEl]);
      return { el: h("div", null, [panel, qcPanel]), tplot: tplot, iplot: iplot, statRow: statRow, qcEl: qcEl, paramEl: paramEl, tableEl: tableEl };
    }

    function render(R, inj, fit, setup, truthC, withNoise, seed) {
      // thermogram (simulation only)
      if (withNoise) {
        R.tplot.el.parentNode.style.display = "";
        R.tplot.set({
          xLabel: "Time (s)", yLabel: "µcal/s",
          series: [{ kind: "line", data: thermogram(setup, inj, st.noise, seed), color: "--viz-1", width: 1.4, label: "Power", hover: false }],
          tipX: function (x) { return BF.sig(x, 3) + " s"; }, tipY: function (y) { return BF.sig(y, 3) + " µcal/s"; }
        });
      } else R.tplot.el.parentNode.style.display = "none";
      // isotherm
      var pts = inj.map(function (d) { return [d.ratio, d.ndh]; });
      var maxRatio = pts.length ? pts[pts.length - 1][0] : 2;
      var series = [{ kind: "points", data: pts, color: "--viz-ink", r: 4, label: "Integrated heats" }];
      if (fit) series.push({ kind: "line", data: fit.smooth(160).map(function (d) { return [d.ratio, d.ndh]; }), color: "--viz-2", width: 2, hover: false, label: "Single-site fit" });
      R.iplot.set({
        xLabel: "Molar ratio ([ligand] / [protein])", yLabel: "ΔH per injection (kcal/mol)",
        series: series, forceLegend: true, yIncludeZero: true, xDomain: [0, maxRatio * 1.05],
        vlines: fit ? [{ x: fit.N, color: "--viz-2", label: "N " + BF.sig(fit.N, 3) }] : [],
        tipX: function (x) { return BF.sig(x, 3); }, tipY: function (y) { return BF.sig(y, 3) + " kcal/mol"; }
      });
      R.statRow.innerHTML = "";
      var c = fit ? fit.c : cValue(setup);
      var stats = [["c-value", BF.sig(c, 2), c > 1000 ? "Kd not determinable" : c < 1 ? "shallow" : "measurable"]];
      if (fit) {
        stats.push(["Kd", c > 1000 ? "< " + BF.fmtConc(fit.Kd * 10, 1) : BF.fmtConc(fit.Kd), c > 1000 ? "upper limit" : "N " + BF.sig(fit.N, 3)]);
        stats.push(["ΔH", BF.sig(fit.dH, 3) + " kcal/mol", fit.dH < 0 ? "exothermic" : "endothermic"]);
        stats.push(["−TΔS", BF.sig(fit.mTdS, 3) + " kcal/mol", "ΔG " + BF.sig(fit.dG, 2)]);
      }
      stats.forEach(function (s) { R.statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })])); });
      BF.renderQC(R.qcEl, assess(st, fit, truthC));
      if (fit) {
        R.paramEl.innerHTML = "<table class='result-table'><tbody>" +
          "<tr><td>Stoichiometry N</td><td class='num'>" + BF.sig(fit.N, 3) + "</td></tr>" +
          "<tr><td>Kd</td><td class='num'>" + (fit.c > 1000 ? "< " + BF.fmtConc(fit.Kd * 10, 1) + " (upper limit)" : BF.fmtConc(fit.Kd)) + "</td></tr>" +
          "<tr><td>Ka</td><td class='num'>" + BF.sci(1 / fit.Kd, 3) + " M⁻¹</td></tr>" +
          "<tr><td>ΔH</td><td class='num'>" + BF.sig(fit.dH, 3) + " kcal/mol</td></tr>" +
          "<tr><td>ΔG</td><td class='num'>" + BF.sig(fit.dG, 3) + " kcal/mol</td></tr>" +
          "<tr><td>−TΔS</td><td class='num'>" + BF.sig(fit.mTdS, 3) + " kcal/mol</td></tr>" +
          "<tr><td>c-value</td><td class='num'>" + BF.sig(fit.c, 3) + "</td></tr>" +
          "</tbody></table>";
      }
      var dt = "<div class='table-wrap'><table class='result-table'><thead><tr><th>Molar ratio</th><th>ΔH/inj (kcal/mol)</th>" + (fit ? "<th>Fit</th>" : "") + "</tr></thead><tbody>";
      var fc = fit ? fit.curve() : null;
      inj.forEach(function (d, i) { dt += "<tr><td>" + BF.sig(d.ratio, 3) + "</td><td class='num'>" + BF.sig(d.ndh, 4) + "</td>" + (fc ? "<td class='num'>" + BF.sig(fc[i].ndh, 4) + "</td>" : "") + "</tr>"; });
      R.tableEl.innerHTML = "<summary>Show data table</summary>" + dt + "</tbody></table></div>";
    }

    /* ── Simulate tab ── */
    var simPane = h("div");
    var chips = h("div", { class: "scenario-row", role: "group", "aria-label": "Demo scenarios" });
    var note = h("div", { class: "scenario-note" });
    var controls = h("div", { class: "panel" });
    var R1 = resultsArea();
    simPane.appendChild(chips); simPane.appendChild(note);
    simPane.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]), R1.el]));

    var sliders = [], timer = null;
    function update() {
      if (timer) clearTimeout(timer);
      timer = setTimeout(function () {
        var rnd = BF.rng(st.seed * 101 + 5);
        var clean = titration(st);
        var noisy = clean.map(function (d) { return { i: d.i, ratio: d.ratio, ndh: d.ndh + st.noise * rnd.gauss(), Mt: d.Mt, Xt: d.Xt }; });
        var setup = { M0: st.M0, Xsyr: st.Xsyr, V0: st.V0, vinj: st.vinj, T: st.T };
        var fit = fitIsotherm(noisy, setup);
        render(R1, noisy, fit, setup, cValue(st), true, st.seed);
      }, 30);
    }
    function add(el) { sliders.push(el); controls.appendChild(el); return el; }
    function sec(t) { controls.appendChild(h("h3", { text: t })); }
    var cLine = h("div", { class: "hint" });
    sec("Interaction");
    add(BF.slider({ label: "Kd", min: 1e-9, max: 1e-3, log: true, get: function () { return st.Kd; }, set: function (v) { st.Kd = v; }, fmt: function (v) { return BF.fmtConc(v); }, onChange: update }));
    add(BF.slider({ label: "Binding enthalpy ΔH", min: -20, max: 12, step: 0.5, get: function () { return st.dH; }, set: function (v) { st.dH = v; }, fmt: function (v) { return v.toFixed(1) + " kcal/mol"; }, onChange: update, hint: "Negative = exothermic (peaks down)." }));
    add(BF.slider({ label: "Stoichiometry N", min: 0.3, max: 3, step: 0.05, get: function () { return st.N; }, set: function (v) { st.N = v; }, fmt: function (v) { return v.toFixed(2) + " sites"; }, onChange: update }));
    sec("Experiment");
    add(BF.slider({ label: "Protein in cell", min: 1e-6, max: 500e-6, log: true, get: function () { return st.M0; }, set: function (v) { st.M0 = v; }, fmt: function (v) { return BF.fmtConc(v); }, onChange: update }));
    add(BF.slider({ label: "Ligand in syringe", min: 1e-5, max: 5e-3, log: true, get: function () { return st.Xsyr; }, set: function (v) { st.Xsyr = v; }, fmt: function (v) { return BF.fmtConc(v); }, onChange: update, hint: "Usually 10–20× the cell protein." }));
    add(BF.slider({ label: "Injections", min: 8, max: 40, step: 1, get: function () { return st.ninj; }, set: function (v) { st.ninj = Math.round(v); }, fmt: function (v) { return String(Math.round(v)); }, onChange: update }));
    add(BF.slider({ label: "Injection volume", min: 1e-6, max: 10e-6, step: 0.5e-6, get: function () { return st.vinj; }, set: function (v) { st.vinj = v; }, fmt: function (v) { return (v * 1e6).toFixed(1) + " µL"; }, onChange: update }));
    add(BF.slider({ label: "Heat of dilution", min: -5, max: 5, step: 0.25, get: function () { return st.qdil; }, set: function (v) { st.qdil = v; }, fmt: function (v) { return v.toFixed(2) + " kcal/mol"; }, onChange: update }));
    add(BF.slider({ label: "Noise", min: 0.005, max: 0.2, step: 0.005, get: function () { return st.noise; }, set: function (v) { st.noise = v; }, fmt: function (v) { return v.toFixed(3) + " kcal/mol"; }, onChange: update }));
    controls.appendChild(cLine);
    controls.appendChild(h("div", { class: "btn-row" }, [h("button", { class: "btn ghost", type: "button", text: "New noise", onclick: function () { st.seed++; update(); } })]));
    var _update = update;
    update = function () { cLine.textContent = "c = N·[protein]/Kd = " + BF.sig(cValue(st), 2) + (cValue(st) > 1000 ? " (too high)" : cValue(st) < 1 ? " (too low)" : " (in range)"); _update(); };

    function loadScenario(id) {
      var sc = SCENARIOS.filter(function (s) { return s.id === id; })[0] || SCENARIOS[0];
      st = Object.assign({}, BASE, sc.set);
      sliders.forEach(function (s) { if (s.refresh) s.refresh(); });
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
    var ta = h("textarea", { class: "data-input", spellcheck: "false", "aria-label": "Paste ITC data", placeholder: "molar_ratio, ndh_kcal_per_mol\n0.1, -11.8\n0.2, -11.6\n..." });
    var fileIn = h("input", { type: "file", accept: ".csv,.txt,.tsv", "aria-label": "Load a CSV file" });
    function numRow(label, el) { return h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: label })]), el]); }
    var mCell = h("input", { type: "number", step: "any", value: "30", "aria-label": "Cell protein µM" });
    var xSyr = h("input", { type: "number", step: "any", value: "300", "aria-label": "Syringe ligand µM" });
    var vCell = h("input", { type: "number", step: "any", value: "200", "aria-label": "Cell volume µL" });
    var vInj = h("input", { type: "number", step: "any", value: "2", "aria-label": "Injection volume µL" });
    var tCell = h("input", { type: "number", step: "any", value: "25", "aria-label": "Temperature °C" });
    var errEl = h("div", { class: "err", role: "alert" });
    var R2 = resultsArea(); R2.el.style.display = "none";
    var last = null;
    fileIn.addEventListener("change", function () { var f = fileIn.files && fileIn.files[0]; if (!f) return; var rd = new FileReader(); rd.onload = function () { ta.value = String(rd.result); runFit(); }; rd.readAsText(f); });
    function runFit() {
      errEl.textContent = "";
      var tbl = BF.parseTable(ta.value);
      if (!tbl.rows.length) { errEl.textContent = "No numeric rows found. Give molar ratio and integrated heat (kcal/mol injectant), one row per injection."; return; }
      var M0 = Number(mCell.value) * 1e-6, Xsyr = Number(xSyr.value) * 1e-6, V0 = Number(vCell.value) * 1e-6, vinj = Number(vInj.value) * 1e-6, T = Number(tCell.value) + 273.15;
      if (!(M0 > 0 && Xsyr > 0 && V0 > 0 && vinj > 0)) { errEl.textContent = "Enter positive cell protein, syringe ligand, cell volume and injection volume."; return; }
      var pts = tbl.rows.filter(function (r) { return isFinite(r[0]) && isFinite(r[1]); }).map(function (r, i) { return { i: i + 1, ratio: r[0], ndh: r[1] }; });
      if (pts.length < 5) { errEl.textContent = "Need at least 5 injections."; return; }
      var setup = { M0: M0, Xsyr: Xsyr, V0: V0, vinj: vinj, T: T };
      var fit = fitIsotherm(pts, setup);
      if (!fit) { errEl.textContent = "The isotherm could not be fitted; check the data and concentrations."; return; }
      R2.el.style.display = "";
      render(R2, pts, fit, setup, null, false, 1);
      last = { pts: pts, setup: setup, fit: fit };
    }
    function resultsCSV() {
      if (!last) return;
      var f = last.fit, lines = ["# BioFit ITC results", "N," + f.N, "Kd_M," + f.Kd, "Ka_M-1," + (1 / f.Kd), "dH_kcal_mol," + f.dH, "dG_kcal_mol," + f.dG, "minusTdS_kcal_mol," + f.mTdS, "c_value," + f.c, ""];
      assess(st, f, null).forEach(function (q) { lines.push("check," + q.level + ',"' + q.label.replace(/"/g, "'") + '"'); });
      BF.download("itc-fit-results.csv", lines.join("\n"));
    }
    var inputPanel = h("div", { class: "panel" }, [
      h("h3", { text: "Your integrated heats" }),
      h("p", { class: "muted", html: "One row per injection: <code>molar ratio, heat (kcal/mol injectant)</code> — the output of peak integration (NITPIC, Origin). Enter the concentrations so the fit can scale Kd. Data stay in your browser." }),
      ta,
      h("div", { class: "ctrl", style: "margin-top:.5rem" }, [h("label", { class: "muted", text: "…or load a CSV/TXT file" }), fileIn]),
      h("div", { style: "display:grid;grid-template-columns:1fr 1fr;gap:.5rem" }, [numRow("Cell protein (µM)", mCell), numRow("Syringe ligand (µM)", xSyr), numRow("Cell volume (µL)", vCell), numRow("Injection volume (µL)", vInj), numRow("Temperature (°C)", tCell)]),
      h("div", { class: "btn-row" }, [
        h("button", { class: "btn", type: "button", text: "Fit", onclick: runFit }),
        h("button", { class: "btn ghost", type: "button", text: "Load example", onclick: function () { ta.value = exampleCSV(); mCell.value = "30"; xSyr.value = "300"; vCell.value = "200"; vInj.value = "2"; tCell.value = "25"; runFit(); } }),
        h("button", { class: "btn ghost", type: "button", text: "Download results (CSV)", onclick: resultsCSV })
      ]),
      errEl
    ]);
    fitPane.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [inputPanel]), R2.el]));

    var tabSim = h("button", { type: "button", role: "tab", "aria-selected": "true", text: "Simulate & learn" });
    var tabFit = h("button", { type: "button", role: "tab", "aria-selected": "false", text: "Fit your own data" });
    function select(which) { var s = which === "sim"; tabSim.setAttribute("aria-selected", String(s)); tabFit.setAttribute("aria-selected", String(!s)); simPane.hidden = !s; fitPane.hidden = s; if (s) update(); else if (last) runFit(); }
    tabSim.addEventListener("click", function () { select("sim"); });
    tabFit.addEventListener("click", function () { select("fit"); });
    root.appendChild(h("div", { class: "tool-tabs", role: "tablist" }, [tabSim, tabFit]));
    root.appendChild(simPane);
    root.appendChild(fitPane);
    root.appendChild(h("p", { class: "muted", style: "margin-top:1rem", html: "Teaching tool: a single-site model with well-mixed overflow dilution, fitted by least squares (checked against SciPy). Real data need blank subtraction and may require multi-site or competition models; this does not replace your instrument's software." }));
    loadScenario(opts.scenario || "textbook");
    if (opts.tab === "fit") select("fit");
  }

  BF.ITC = { mount: mount, titration: titration, fitIsotherm: fitIsotherm, cValue: cValue, bound: bound, assess: assess, SCENARIOS: SCENARIOS, BASE: BASE };
})();
