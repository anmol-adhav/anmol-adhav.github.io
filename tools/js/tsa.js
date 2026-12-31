/* BioFit · Thermal shift lab (DSF / nanoDSF)
   Simulates two-state thermal unfolding (Gibbs–Helmholtz) read out two ways:
     • dye DSF (Thermofluor): extrinsic SYPRO-Orange-like fluorescence that
       rises as the hydrophobic core is exposed, then falls as the dye leaves;
     • nanoDSF: intrinsic Trp/Tyr fluorescence ratio F350/F330 that red-shifts
       as buried aromatics become solvent-exposed.
   Both report the same N→U transition, so the fitted Tm is identical; only the
   curve shape differs. A ligand that binds the native state raises Tm (ΔTm);
   because Kd is temperature-dependent (van't Hoff), ΔTm reflects affinity at
   Tm, not at 25 °C — the tool makes that explicit.
   Mount with BF.TSA.mount(el, {scenario: "clean"}). */
(function () {
  "use strict";
  var BF = window.BF, h = BF.h;
  var R = 8.314, T25 = 298.15, K0 = 273.15;

  /* ── Thermodynamics (T in kelvin) ────────────────────────────── */
  function dGunfold(T, TmK, dHm, dCp) {
    return dHm * (1 - T / TmK) - dCp * ((TmK - T) + T * Math.log(T / TmK));
  }
  function kdAt(T, kd25, dHb) { return kd25 * Math.exp((dHb / R) * (1 / T - 1 / T25)); }
  // fraction unfolded; ligand (conc L, in excess) binds native only, stabilising it
  function fracU(T, p) {
    var Ku = Math.exp(-dGunfold(T, p.TmK, p.dHm, p.dCp) / (R * T));
    var Lf = p.L > 0 ? p.L / kdAt(T, p.kd25, p.dHb) : 0;
    var Kobs = Ku / (1 + Lf);
    return Kobs / (1 + Kobs);
  }
  function apparentTm(p, lo, hi) {
    // bisection for fracU = 0.5 over [lo, hi] °C
    var a = lo + K0, b = hi + K0;
    if ((fracU(a, p) - 0.5) * (fracU(b, p) - 0.5) > 0) return null;
    for (var i = 0; i < 60; i++) {
      var m = 0.5 * (a + b);
      if (fracU(m, p) < 0.5) a = m; else b = m;
    }
    return 0.5 * (a + b) - K0;
  }

  /* ── Readouts ────────────────────────────────────────────────── */
  // Returns signal given fraction unfolded and temperature (°C).
  var READOUTS = {
    dye: {
      label: "Dye DSF (SYPRO Orange)", yaxis: "Dye fluorescence (a.u.)", rising: true,
      amp: 900,
      signal: function (fu, Tc, Tm, agg) {
        var base = 120 + 1.0 * (Tc - 25);                    // slight native rise
        var up = 900 * fu;                                   // dye binds exposed core
        var drop = 900 * fu * fu * Math.max(0, (Tc - Tm) / 40) * 1.1; // dye leaves at high T
        var aggSig = agg;                                    // scattering bump
        return base + up - drop + aggSig;
      }
    },
    nano: {
      label: "nanoDSF (F350/F330 ratio)", yaxis: "F350 / F330", rising: true,
      amp: 0.16,
      signal: function (fu, Tc, Tm, agg) {
        var base = 0.80 + 0.0004 * (Tc - 25);
        return base + 0.16 * fu + 0.00001 * agg;
      }
    }
  };

  /* ── Simulation ──────────────────────────────────────────────── */
  function grid(st) { var g = []; for (var t = st.t0; t <= st.t1 + 1e-9; t += 0.4) g.push(Math.round(t * 10) / 10); return g; }
  function params(st, withLig) {
    return { TmK: st.Tm + K0, dHm: st.dHm * 1000, dCp: st.dCp * 1000, L: withLig ? st.L : 0, kd25: st.kd25, dHb: st.dHb * 1000 };
  }
  function aggCurve(st, Tc) {
    if (!st.agg) return 0;
    var x = (Tc - st.tagg) / 2.5;
    return st.readout === "dye" ? 1600 / (1 + Math.exp(-x)) : 1;
  }
  function simulate(st) {
    var ro = READOUTS[st.readout], rnd = BF.rng(st.seed * 7919 + 11);
    var ts = grid(st);
    var pApo = params(st, false), pLig = params(st, true);
    var apoTm = apparentTm(pApo, st.t0, st.t1), ligTm = st.L > 0 ? apparentTm(pLig, st.t0, st.t1) : null;
    var noise = st.noise * ro.amp;
    function series(p, tmGuess) {
      return ts.map(function (Tc) {
        var fu = fracU(Tc + K0, p);
        var s = ro.signal(fu, Tc, tmGuess == null ? st.Tm : tmGuess, aggCurve(st, Tc));
        return [Tc, s + noise * rnd.gauss(), fu];
      });
    }
    return { ts: ts, apo: series(pApo, apoTm), lig: st.L > 0 ? series(pLig, ligTm) : null,
      apoTm: apoTm, ligTm: ligTm, ro: ro, noise: noise,
      kdTmApo: null, kdTm: st.L > 0 && ligTm != null ? kdAt(ligTm + K0, st.kd25, st.dHb * 1000) : null };
  }

  /* ── Fitting: two-state with sloping baselines (dCp = 0) ──────── */
  function fitMelt(data, opt) {
    opt = opt || {};
    // data: [[Tc, signal], ...]; optionally restrict to rising transition for dye
    var pts = data.filter(function (d) { return isFinite(d[1]); });
    if (pts.length < 8) return null;
    var T = pts.map(function (d) { return d[0]; }), Y = pts.map(function (d) { return d[1]; });
    var lo = T[0], hi = T[T.length - 1];
    // drop the dye post-peak decline from the fit window
    var fitPts = pts;
    if (opt.trimPeak) {
      var iMax = 0; for (var i = 1; i < Y.length; i++) if (Y[i] > Y[iMax]) iMax = i;
      if (iMax > 4 && iMax < Y.length - 2) fitPts = pts.slice(0, iMax + 2);
    }
    var fT = fitPts.map(function (d) { return d[0]; }), fY = fitPts.map(function (d) { return d[1]; });
    var n = fY.length, lead = Math.max(2, Math.floor(n / 6));
    var yN = fY.slice(0, lead).reduce(function (a, b) { return a + b; }, 0) / lead;
    var yU = fY.slice(-lead).reduce(function (a, b) { return a + b; }, 0) / lead;
    var rising = yU >= yN;
    // midpoint guess
    var mid = (yN + yU) / 2, Tm0 = (fT[0] + fT[n - 1]) / 2;
    for (i = 1; i < n; i++) { if ((fY[i - 1] - mid) * (fY[i] - mid) <= 0) { Tm0 = fT[i]; break; } }
    function model(p) {
      var aN = p[0], bN = p[1], aU = p[2], bU = p[3], TmC = p[4], dHm = p[5];
      return fT.map(function (Tc) {
        var TK = Tc + K0, TmK = TmC + K0;
        var fu = 1 / (1 + Math.exp(dHm * 1000 / R * (1 / TK - 1 / TmK)));
        return (aN + bN * (Tc - TmC)) * (1 - fu) + (aU + bU * (Tc - TmC)) * fu;
      });
    }
    var r = BF.fit({
      params: [
        { name: "aN", value: yN }, { name: "bN", value: 0, scale: 1 },
        { name: "aU", value: yU }, { name: "bU", value: 0, scale: 1 },
        { name: "Tm", value: Tm0, scale: 5 },
        { name: "dHm", value: rising ? 300 : 300, log: true }
      ],
      residuals: function (p) { return model(p).map(function (m, i) { return m - fY[i]; }); },
      y: fY, maxIter: 160
    });
    if (!r.ok) return null;
    var v = r.values;
    r.TmFit = v.Tm;
    r.curve = function (Tc) {
      var TK = Tc + K0, TmK = v.Tm + K0;
      var fu = 1 / (1 + Math.exp(v.dHm * 1000 / R * (1 / TK - 1 / TmK)));
      return (v.aN + v.bN * (Tc - v.Tm)) * (1 - fu) + (v.aU + v.bU * (Tc - v.Tm)) * fu;
    };
    r.rising = rising;
    r.fitHi = fT[fT.length - 1];
    // derivative Tm on raw data (smoothed), peak of |dS/dT| within the fit window
    r.TmDeriv = derivTm(pts, rising, opt.trimPeak);
    r.pts = pts;
    return r;
  }
  function smooth(y, w) {
    var out = y.slice();
    for (var i = 0; i < y.length; i++) {
      var s = 0, n = 0;
      for (var j = -w; j <= w; j++) { var k = i + j; if (k >= 0 && k < y.length) { s += y[k]; n++; } }
      out[i] = s / n;
    }
    return out;
  }
  function derivTm(pts, rising, trimPeak) {
    var T = pts.map(function (d) { return d[0]; }), Y = smooth(pts.map(function (d) { return d[1]; }), 2);
    var hi = T.length;
    if (trimPeak) { var iMax = 0; for (var i = 1; i < Y.length; i++) if (Y[i] > Y[iMax]) iMax = i; if (iMax > 4) hi = iMax + 1; }
    var best = null, bestV = -Infinity;
    for (i = 1; i < hi - 1; i++) {
      var d = (Y[i + 1] - Y[i - 1]) / (T[i + 1] - T[i - 1]);
      var score = rising ? d : -d;
      if (score > bestV) { bestV = score; best = T[i]; }
    }
    return best;
  }
  function derivSeries(pts) {
    var T = pts.map(function (d) { return d[0]; }), Y = smooth(pts.map(function (d) { return d[1]; }), 2), out = [];
    for (var i = 1; i < T.length - 1; i++) out.push([T[i], (Y[i + 1] - Y[i - 1]) / (T[i + 1] - T[i - 1])]);
    return out;
  }

  /* ── Quality checks ──────────────────────────────────────────── */
  function assess(st, sim, fitApo, fitLig) {
    var items = [];
    var f = fitLig || fitApo;
    if (!f) return [{ level: "critical", label: "Fit failed", detail: "The melt could not be fitted. Check that the scan covers the transition." }];

    // 1. transition within range
    var tm = f.TmFit, margin = Math.min(tm - st.t0, st.t1 - tm);
    items.push({
      level: margin >= 8 ? "good" : margin >= 3 ? "warning" : "critical",
      label: margin >= 8 ? "Transition sits inside the scan" : "Transition close to the scan edge",
      tag: "Tm " + BF.sig(tm, 3) + " °C · " + BF.sig(margin, 2) + " °C of margin",
      detail: margin >= 8
        ? "Both the folded and unfolded baselines are sampled, so the midpoint is well defined."
        : "With little flat baseline on one side, the fit must extrapolate it and Tm becomes uncertain. Widen the temperature range."
    });

    // 2. fit quality
    var ratio = f.rmse / Math.max(sim.noise, 1e-9);
    items.push({
      level: ratio <= 1.6 ? "good" : ratio <= 3 ? "warning" : "critical",
      label: ratio <= 1.6 ? "Two-state model fits" : "Systematic misfit to two states",
      tag: "R² " + BF.sig(f.r2, 3) + " · residual " + BF.sig(ratio, 2) + "× noise",
      detail: ratio <= 1.6
        ? "A single sigmoidal transition describes the data."
        : "Residuals exceed the noise: the melt may have more than one transition (domains unfolding separately), or aggregation is distorting the curve. A two-state Tm is then only nominal."
    });

    // 3. derivative vs fit Tm
    if (f.TmDeriv != null) {
      var d = Math.abs(f.TmDeriv - f.TmFit);
      items.push({
        level: d <= 1 ? "good" : d <= 2.5 ? "warning" : "critical",
        label: d <= 1 ? "Derivative and fit agree on Tm" : "Derivative and fit disagree",
        tag: "fit " + BF.sig(f.TmFit, 3) + " °C vs derivative " + BF.sig(f.TmDeriv, 3) + " °C",
        detail: d <= 1
          ? "The inflection point (derivative maximum) and the fitted midpoint coincide, the usual sign of a clean single transition."
          : "The two common ways to read Tm diverge, which happens with sloping baselines, a skewed transition, or a second event. Report which method you used."
      });
    }

    // 4. transition amplitude vs noise
    var amp = Math.abs(f.values.aU - f.values.aN), sn = amp / Math.max(sim.noise, 1e-9);
    items.push({
      level: sn >= 10 ? "good" : sn >= 4 ? "warning" : "critical",
      label: sn >= 10 ? "Clear unfolding signal" : "Weak unfolding signal",
      tag: "amplitude / noise " + BF.sig(sn, 2),
      detail: sn >= 10
        ? "The signal change on unfolding is well above the noise."
        : (st.readout === "nano"
          ? "A small F350/F330 change can mean few tryptophans, or Trp already partly exposed in the folded state. Tyrosine-only proteins give weak nanoDSF signals."
          : "A small dye response can mean a protein with little hydrophobic surface to expose, too little dye, or dye interference. Try nanoDSF or adjust the dye concentration.")
    });

    // 5. aggregation
    if (st.agg && st.tagg < f.TmFit + 3) {
      items.push({
        level: st.tagg < f.TmFit ? "critical" : "warning",
        label: st.tagg < f.TmFit ? "Aggregation before unfolding completes" : "Aggregation near the transition",
        tag: "aggregation onset ≈ " + BF.sig(st.tagg, 3) + " °C",
        detail: "Aggregation makes unfolding irreversible, so the measured Tm is an apparent value that depends on scan rate, not a true equilibrium midpoint. " +
          (st.readout === "nano" ? "nanoDSF reads aggregation directly from scattering/back-reflection (Tagg); use it alongside Tm." : "In dye DSF, aggregation shows up as erratic signal or a rising post-transition baseline.")
      });
    }

    // 6. dye post-transition drop
    if (st.readout === "dye" && !st.agg) {
      items.push({
        level: "info", label: "Dye signal falls after the peak",
        detail: "SYPRO Orange leaves the protein and self-quenches at high temperature, so the curve drops past Tm. Fit only the rising edge (done automatically here); the decline is not part of the transition."
      });
    }

    // 7. ΔTm and the affinity trap
    if (fitLig && fitApo) {
      var dTm = fitLig.TmFit - fitApo.TmFit;
      items.push({
        level: Math.abs(dTm) < 0.5 ? "info" : "good",
        label: dTm >= 0.5 ? "Ligand stabilises the protein" : dTm <= -0.5 ? "Ligand destabilises the protein" : "No significant shift",
        tag: "ΔTm " + (dTm >= 0 ? "+" : "") + BF.sig(dTm, 2) + " °C",
        detail: "A positive ΔTm means the ligand binds the folded state and raises its melting temperature. ΔTm is a yes/no hit indicator and a stability readout, not a direct affinity."
      });
      if (sim.kdTm != null) {
        items.push({
          level: "info", label: "ΔTm reflects affinity at Tm, not at 25 °C",
          tag: "Kd ≈ " + BF.fmtConc(sim.kdTm) + " at " + BF.sig(fitLig.TmFit, 3) + " °C · " + BF.fmtConc(st.kd25) + " at 25 °C",
          detail: "Because binding is temperature-dependent (ΔH<sub>b</sub> = " + BF.sig(st.dHb, 2) + " kJ/mol here), the Kd the assay sees at ~" + Math.round(fitLig.TmFit) + " °C differs from the 25 °C value. Two compounds with the same 25 °C Kd but different binding enthalpies give different ΔTm. Hold Kd fixed and move the ΔH<sub>b</sub> slider to see ΔTm change: this is why ΔTm ranks hits but should not rank affinities."
        });
      }
    }
    return items;
  }

  /* ── Scenarios ───────────────────────────────────────────────── */
  var BASE = { Tm: 52, dHm: 400, dCp: 0, L: 0, kd25: 5e-6, dHb: -40, t0: 25, t1: 90, noise: 0.012, readout: "dye", agg: false, tagg: 70, seed: 1 };
  var SCENARIOS = [
    { id: "clean", name: "Clean melt — dye DSF", set: {},
      note: "A 65 kDa protein melting at 52 °C, read with SYPRO Orange in a qPCR machine. Fluorescence is low while the dye is quenched in solution, rises as the hydrophobic core is exposed, and falls again past the peak as the dye leaves. The fit uses only the rising edge; Tm is the inflection point." },
    { id: "nano", name: "Same protein — nanoDSF", set: { readout: "nano" },
      note: "The identical unfolding transition read label-free as the ratio of intrinsic tryptophan fluorescence at 350 and 330 nm. As buried Trp residues become solvent-exposed the emission red-shifts, so the ratio climbs. Different observable, cleaner baselines, no post-peak drop, but the same Tm: the readout is the same even though the physics of detection is not." },
    { id: "stab", name: "Stabilising ligand (+6 °C)", set: { L: 200e-6, kd25: 2e-6, dHb: -30, readout: "nano" },
      note: "A ligand at 200 µM that binds the folded state shifts the melt to higher temperature. ΔTm is a clean, cheap hit indicator: a well-behaved positive shift that scales with ligand concentration is good evidence of specific binding to the native protein." },
    { id: "enthalpy", name: "Enthalpy fools ΔTm", set: { L: 200e-6, kd25: 1e-6, dHb: -120, readout: "nano" },
      note: "This ligand is a stronger binder at 25 °C (Kd 1 µM) than the previous one, yet its ΔTm is smaller. Its binding is strongly exothermic (ΔH_b −120 kJ/mol), so by the time the protein melts near 55 °C the binding has weakened and stabilises less. Hold Kd at 1 µM and slide ΔH_b toward zero: ΔTm grows, with no change in 25 °C affinity. ΔTm ranks hits, not affinities." },
    { id: "aggregation", name: "Aggregation before unfolding", set: { agg: true, tagg: 48, readout: "nano", L: 0 },
      note: "Aggregation sets in at 48 °C, below the 52 °C unfolding midpoint. The melt is now irreversible, so the apparent Tm depends on how fast you ramped and is not a true equilibrium value. nanoDSF reads the aggregation onset directly from scattering; a dye assay would just show a messy curve." },
    { id: "lowsignal", name: "Weak nanoDSF signal", set: { readout: "nano", dHm: 250, noise: 0.03 },
      note: "A protein with few tryptophans, or Trp already partly exposed in the folded state, gives a small F350/F330 change. The transition is real but barely above the noise, and Tm is poorly defined. Switching to a dye assay, or adding the SYPRO readout, can rescue such cases." },
    { id: "offscale", name: "Transition runs off the top", set: { Tm: 83, t1: 90, readout: "dye" },
      note: "A very stable protein melting at 83 °C, scanned only to 90 °C. The unfolded baseline is never reached, so the fit extrapolates it and Tm is unreliable. Raise the top of the scan, or note that Tm is a lower bound." }
  ];

  function exampleCSV() {
    var cols = [];
    [{}, { L: 150e-6, kd25: 3e-6, dHb: -35 }, { L: 150e-6, kd25: 8e-6, dHb: -25 }].forEach(function (o, i) {
      var st = Object.assign({}, BASE, { readout: "nano", seed: 40 + i }, o);
      var sim = simulate(st);
      cols.push(i === 0 ? sim.apo : sim.lig);
    });
    var lines = ["# Example nanoDSF melt: temperature + three conditions (apo, +ligand A, +ligand B). F350/F330 ratio.",
      "temperature,apo,ligand_A,ligand_B"];
    cols[0].forEach(function (row, j) {
      lines.push([row[0].toFixed(1), cols[0][j][1].toFixed(4), cols[1][j][1].toFixed(4), cols[2][j][1].toFixed(4)].join(","));
    });
    return lines.join("\n");
  }

  /* ── UI ──────────────────────────────────────────────────────── */
  function mount(root, opts) {
    opts = opts || {};
    var st = Object.assign({}, BASE);
    root.innerHTML = "";
    root.classList.add("tool");

    /* shared results renderer */
    function resultsArea() {
      var statRow = h("div", { class: "stat-row" });
      var meltEl = h("div"), derivEl = h("div");
      var qcEl = h("div"), paramEl = h("div", { class: "table-wrap" }), tableEl = h("details", { class: "data-table" }, [h("summary", { text: "Show data table" })]);
      var plot = new BF.Plot(meltEl, { height: 300 });
      var dplot = new BF.Plot(derivEl, { height: 170 });
      var meltPanel = h("div", { class: "panel" }, [
        h("p", { class: "plot-title", text: "Melting curve" }),
        h("p", { class: "plot-sub", text: "Points: simulated reading. Line: two-state fit. Dashed vertical: Tm." }),
        statRow, meltEl,
        h("p", { class: "plot-title", style: "margin-top:1rem", text: "First derivative" }),
        h("p", { class: "plot-sub", text: "Tm is the peak of dSignal/dT." }),
        derivEl, tableEl
      ]);
      var qcPanel = h("div", { class: "panel" }, [h("h3", { text: "Quality checks" }), qcEl, h("h3", { text: "Fitted values" }), paramEl]);
      return { el: h("div", null, [meltPanel, qcPanel]), plot: plot, dplot: dplot, statRow: statRow, qcEl: qcEl, paramEl: paramEl, tableEl: tableEl };
    }

    function showSim(R, sim, fitApo, fitLig) {
      var ro = sim.ro;
      var series = [], vlines = [], derivs = [];
      var apoColor = sim.lig ? "--viz-ink" : "--viz-1";
      // plot points as [T, signal, (no error), fraction-unfolded]; index 2 must stay
      // empty or the plot draws it as an error bar.
      var toPts = function (rows) { return rows.map(function (d) { return [d[0], d[1], null, d[2]]; }); };
      series.push({ kind: "points", data: toPts(sim.apo), color: apoColor, r: 3, label: sim.lig ? "Apo" : "Signal" });
      if (fitApo) series.push({ kind: "line", data: sim.ts.map(function (t) { return [t, fitApo.curve(t)]; }).filter(function (d) { return d[0] <= fitApo.fitHi + 0.01; }), color: apoColor, width: 2, hover: false, label: "Apo fit", legend: false });
      if (fitApo) vlines.push({ x: fitApo.TmFit, color: apoColor, label: "Tm " + BF.sig(fitApo.TmFit, 3) });
      derivs.push({ kind: "line", data: derivSeries(sim.apo), color: apoColor, width: 2, label: sim.lig ? "Apo" : "dSignal/dT", hover: false });
      if (sim.lig) {
        series.push({ kind: "points", data: toPts(sim.lig), color: "--viz-2", r: 3, label: "+ ligand" });
        if (fitLig) series.push({ kind: "line", data: sim.ts.map(function (t) { return [t, fitLig.curve(t)]; }).filter(function (d) { return d[0] <= fitLig.fitHi + 0.01; }), color: "--viz-2", width: 2, hover: false, legend: false });
        if (fitLig) vlines.push({ x: fitLig.TmFit, color: "--viz-2", label: "Tm " + BF.sig(fitLig.TmFit, 3) });
        derivs.push({ kind: "line", data: derivSeries(sim.lig), color: "--viz-2", width: 2, label: "+ ligand", hover: false });
      }
      R.plot.set({
        xLabel: "Temperature (°C)", yLabel: ro.yaxis, series: series, vlines: vlines, forceLegend: !!sim.lig,
        tipX: function (x) { return BF.sig(x, 3) + " °C"; }, tipY: function (y) { return BF.sig(y, 4); },
        tip: function (d, s) { return "<strong>" + BF.sig(d[0], 3) + " °C</strong><br>" + (s.label || "") + ": " + BF.sig(d[1], 4) + "<br>" + Math.round((d[3] || 0) * 100) + "% unfolded"; }
      });
      R.dplot.set({ xLabel: "Temperature (°C)", yLabel: "dSignal/dT", series: derivs, vlines: vlines, forceLegend: !!sim.lig,
        tipX: function (x) { return BF.sig(x, 3) + " °C"; }, tipY: function (y) { return BF.sig(y, 3); } });

      R.statRow.innerHTML = "";
      var stats = [["Tm (apo)", fitApo ? BF.sig(fitApo.TmFit, 4) + " °C" : "–", "fitted midpoint"]];
      if (sim.lig && fitLig) {
        stats.push(["Tm (+ ligand)", BF.sig(fitLig.TmFit, 4) + " °C", "derivative " + BF.sig(fitLig.TmDeriv, 4) + " °C"]);
        stats.push(["ΔTm", (fitLig.TmFit - fitApo.TmFit >= 0 ? "+" : "") + BF.sig(fitLig.TmFit - fitApo.TmFit, 2) + " °C", "shift on binding"]);
        if (sim.kdTm != null) stats.push(["Kd at Tm", BF.fmtConc(sim.kdTm), "25 °C: " + BF.fmtConc(st.kd25)]);
      } else {
        stats.push(["Readout", ro.label.split(" ")[0], ro.label]);
        if (fitApo) stats.push(["R²", BF.sig(fitApo.r2, 3), "two-state fit"]);
      }
      stats.forEach(function (s) { R.statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })])); });
      BF.renderQC(R.qcEl, assess(st, sim, fitApo, fitLig));
      // params
      var rows = "";
      function prow(name, f) { if (!f) return; rows += "<tr><td>" + name + "</td><td class='num'>" + BF.sig(f.TmFit, 4) + "</td><td class='num'>" + BF.sig(f.TmDeriv, 4) + "</td><td class='num'>" + BF.sig(f.values.dHm, 3) + "</td><td class='num'>" + BF.sig(f.r2, 3) + "</td></tr>"; }
      prow(sim.lig ? "Apo" : "Signal", fitApo); prow("+ ligand", fitLig);
      R.paramEl.innerHTML = "<table class='result-table'><thead><tr><th>Curve</th><th>Tm fit (°C)</th><th>Tm deriv (°C)</th><th>ΔH<sub>vH</sub> (kJ/mol)</th><th>R²</th></tr></thead><tbody>" + rows + "</tbody></table>";
      var dt = "<div class='table-wrap'><table class='result-table'><thead><tr><th>T (°C)</th><th>" + (sim.lig ? "Apo" : "Signal") + "</th>" + (sim.lig ? "<th>+ ligand</th>" : "") + "</tr></thead><tbody>";
      sim.apo.forEach(function (d, i) { if (i % 4) return; dt += "<tr><td>" + d[0].toFixed(1) + "</td><td class='num'>" + BF.sig(d[1], 4) + "</td>" + (sim.lig ? "<td class='num'>" + BF.sig(sim.lig[i][1], 4) + "</td>" : "") + "</tr>"; });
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
        var sim = simulate(st);
        var trim = st.readout === "dye";
        var fitApo = fitMelt(sim.apo, { trimPeak: trim });
        var fitLig = sim.lig ? fitMelt(sim.lig, { trimPeak: trim }) : null;
        showSim(R1, sim, fitApo, fitLig);
      }, 30);
    }
    function add(el) { sliders.push(el); controls.appendChild(el); return el; }
    function sec(t) { controls.appendChild(h("h3", { text: t })); }
    sec("Readout");
    var roSel = h("select", { "aria-label": "Detection method" }, [h("option", { value: "dye", text: "Dye DSF (SYPRO Orange, qPCR)" }), h("option", { value: "nano", text: "nanoDSF (F350/F330, intrinsic Trp)" })]);
    roSel.addEventListener("change", function () { st.readout = roSel.value; update(); });
    controls.appendChild(h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Detection method" })]), roSel, h("div", { class: "hint", text: "Both read the same unfolding; only the curve shape differs." })]));
    sec("Protein stability");
    add(BF.slider({ label: "Melting temperature Tm", min: 30, max: 90, step: 0.5, get: function () { return st.Tm; }, set: function (v) { st.Tm = v; }, fmt: function (v) { return v.toFixed(1) + " °C"; }, onChange: update }));
    add(BF.slider({ label: "Unfolding enthalpy ΔH(vH)", min: 150, max: 800, step: 10, get: function () { return st.dHm; }, set: function (v) { st.dHm = v; }, fmt: function (v) { return Math.round(v) + " kJ/mol"; }, onChange: update, hint: "Sets how sharp the transition is." }));
    sec("Ligand");
    add(BF.slider({ label: "Ligand concentration", min: 0, max: 2e-3, step: 1e-6, get: function () { return st.L; }, set: function (v) { st.L = v; }, fmt: function (v) { return v <= 0 ? "none (apo only)" : BF.fmtConc(v); }, onChange: update }));
    add(BF.slider({ label: "Kd at 25 °C", min: 1e-9, max: 1e-3, log: true, get: function () { return st.kd25; }, set: function (v) { st.kd25 = v; }, fmt: function (v) { return BF.fmtConc(v); }, onChange: update }));
    add(BF.slider({ label: "Binding enthalpy ΔH(b)", min: -150, max: 40, step: 5, get: function () { return st.dHb; }, set: function (v) { st.dHb = v; }, fmt: function (v) { return (v >= 0 ? "+" : "") + Math.round(v) + " kJ/mol"; }, onChange: update, hint: "Negative = exothermic; sets how Kd changes with temperature." }));
    sec("Experiment");
    add(BF.slider({ label: "Scan start", min: 10, max: 50, step: 1, get: function () { return st.t0; }, set: function (v) { st.t0 = Math.min(v, st.t1 - 15); }, fmt: function (v) { return Math.round(v) + " °C"; }, onChange: update }));
    add(BF.slider({ label: "Scan end", min: 55, max: 110, step: 1, get: function () { return st.t1; }, set: function (v) { st.t1 = Math.max(v, st.t0 + 15); }, fmt: function (v) { return Math.round(v) + " °C"; }, onChange: update }));
    add(BF.slider({ label: "Noise", min: 0.002, max: 0.06, step: 0.002, get: function () { return st.noise; }, set: function (v) { st.noise = v; }, fmt: function (v) { return (v * 100).toFixed(1) + "% of amplitude"; }, onChange: update }));
    add(BF.checkbox({ label: "Protein aggregates on heating", get: function () { return st.agg; }, set: function (v) { st.agg = v; }, onChange: update }));
    add(BF.slider({ label: "Aggregation onset", min: 35, max: 95, step: 1, get: function () { return st.tagg; }, set: function (v) { st.tagg = v; }, fmt: function (v) { return Math.round(v) + " °C"; }, onChange: update }));
    controls.appendChild(h("div", { class: "btn-row" }, [h("button", { class: "btn ghost", type: "button", text: "New noise", onclick: function () { st.seed++; update(); } })]));

    function loadScenario(id) {
      var sc = SCENARIOS.filter(function (s) { return s.id === id; })[0] || SCENARIOS[0];
      st = Object.assign({}, BASE, sc.set);
      sliders.forEach(function (s) { if (s.refresh) s.refresh(); });
      roSel.value = st.readout;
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
    var ta = h("textarea", { class: "data-input", spellcheck: "false", "aria-label": "Paste melt data", placeholder: "temperature, apo, ligand_A, ligand_B\n25, 0.801, 0.802, 0.800\n25.4, ..." });
    var fileIn = h("input", { type: "file", accept: ".csv,.txt,.tsv", "aria-label": "Load a CSV file" });
    var risingSel = h("select", { "aria-label": "Curve direction" }, [h("option", { value: "auto", text: "Auto-detect direction" }), h("option", { value: "dye", text: "Dye DSF (trim post-peak drop)" })]);
    var yLab = h("input", { type: "text", value: "Signal", "aria-label": "Signal label" });
    var errEl = h("div", { class: "err", role: "alert" });
    var R2 = resultsArea(); R2.el.style.display = "none";
    var last = null;
    fileIn.addEventListener("change", function () { var f = fileIn.files && fileIn.files[0]; if (!f) return; var rd = new FileReader(); rd.onload = function () { ta.value = String(rd.result); runFit(); }; rd.readAsText(f); });
    function runFit() {
      errEl.textContent = "";
      var tbl = BF.parseTable(ta.value);
      if (!tbl.rows.length) { errEl.textContent = "No numeric rows found. First column temperature, then one or more signal columns."; return; }
      var names = tbl.header ? tbl.header.slice(1) : null;
      var ncol = Math.max.apply(null, tbl.rows.map(function (r) { return r.length; })) - 1;
      if (ncol < 1) { errEl.textContent = "Need a temperature column and at least one signal column."; return; }
      var cols = [];
      for (var c = 1; c <= ncol; c++) {
        var data = tbl.rows.map(function (r) { return [r[0], r[c]]; }).filter(function (d) { return isFinite(d[0]) && isFinite(d[1]); });
        if (data.length >= 8) cols.push({ name: names && names[c - 1] ? names[c - 1] : "col " + c, data: data });
      }
      if (!cols.length) { errEl.textContent = "No column had at least 8 numeric points."; return; }
      var trim = risingSel.value === "dye";
      cols.forEach(function (col) { col.fit = fitMelt(col.data, { trimPeak: trim }); });
      if (!cols[0].fit) { errEl.textContent = "The first column could not be fitted; check the data."; return; }
      R2.el.style.display = "";
      renderFit(cols);
      last = cols;
    }
    function renderFit(cols) {
      var palette = ["--viz-1", "--viz-2", "--viz-3", "--ramp-4", "--viz-7", "--viz-ink"];
      var series = [], vlines = [], derivs = [];
      cols.forEach(function (col, i) {
        var cvar = palette[i % palette.length];
        series.push({ kind: "points", data: col.data, color: cvar, r: 2.5, label: col.name });
        if (col.fit) { series.push({ kind: "line", data: col.data.map(function (d) { return [d[0], col.fit.curve(d[0])]; }).filter(function (d) { return d[0] <= col.fit.fitHi + 0.01; }), color: cvar, width: 2, hover: false, legend: false }); vlines.push({ x: col.fit.TmFit, color: cvar }); }
        derivs.push({ kind: "line", data: derivSeries(col.data), color: cvar, width: 1.8, label: col.name, hover: false });
      });
      R2.plot.set({ xLabel: "Temperature (°C)", yLabel: yLab.value || "Signal", series: series, vlines: vlines, forceLegend: true,
        tipX: function (x) { return BF.sig(x, 3) + " °C"; }, tipY: function (y) { return BF.sig(y, 4); } });
      R2.dplot.set({ xLabel: "Temperature (°C)", yLabel: "dSignal/dT", series: derivs, vlines: vlines, forceLegend: true, tipX: function (x) { return BF.sig(x, 3) + " °C"; }, tipY: function (y) { return BF.sig(y, 3); } });
      R2.statRow.innerHTML = "";
      var ref = cols[0].fit.TmFit;
      [["Conditions", String(cols.length), "columns fitted"], ["Tm (" + cols[0].name + ")", BF.sig(ref, 4) + " °C", "reference"],
        ["Best ΔTm", (function () { var best = 0; cols.slice(1).forEach(function (c) { if (c.fit && Math.abs(c.fit.TmFit - ref) > Math.abs(best)) best = c.fit.TmFit - ref; }); return (best >= 0 ? "+" : "") + BF.sig(best, 2) + " °C"; })(), "vs reference"]].forEach(function (s) {
        R2.statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
      });
      BF.renderQC(R2.qcEl, [
        cols.every(function (c) { return c.fit && c.fit.r2 > 0.98; })
          ? { level: "good", label: "All curves fit a single transition", tag: "min R² " + BF.sig(Math.min.apply(null, cols.map(function (c) { return c.fit ? c.fit.r2 : 0; })), 3) }
          : { level: "warning", label: "Some curves fit poorly", tag: "min R² " + BF.sig(Math.min.apply(null, cols.map(function (c) { return c.fit ? c.fit.r2 : 0; })), 3), detail: "Check those columns for a second transition, aggregation, or baselines that run off the scan." },
        { level: "info", label: "ΔTm ranks hits, not affinities", detail: "A larger ΔTm is a stronger stabiliser at the melting temperature, which usually tracks binding, but depends on binding enthalpy and ligand concentration. Confirm affinity with an isothermal method (MST, SPR, ITC)." }
      ]);
      var rows = cols.map(function (c) { return "<tr><td>" + BF.esc(c.name) + "</td><td class='num'>" + (c.fit ? BF.sig(c.fit.TmFit, 4) : "–") + "</td><td class='num'>" + (c.fit ? BF.sig(c.fit.TmDeriv, 4) : "–") + "</td><td class='num'>" + (c.fit ? ((c.fit.TmFit - ref >= 0 ? "+" : "") + BF.sig(c.fit.TmFit - ref, 2)) : "–") + "</td><td class='num'>" + (c.fit ? BF.sig(c.fit.r2, 3) : "–") + "</td></tr>"; }).join("");
      R2.paramEl.innerHTML = "<table class='result-table'><thead><tr><th>Condition</th><th>Tm fit (°C)</th><th>Tm deriv (°C)</th><th>ΔTm (°C)</th><th>R²</th></tr></thead><tbody>" + rows + "</tbody></table>";
      R2.tableEl.innerHTML = "<summary>Download</summary><div class='btn-row' style='margin-top:.5rem'><button class='btn ghost' type='button' id='tsa-dl'>Download Tm table (CSV)</button></div>";
      var dl = R2.tableEl.querySelector("#tsa-dl");
      if (dl) dl.addEventListener("click", function () {
        var out = ["condition,Tm_fit_C,Tm_derivative_C,dTm_C,R2"];
        cols.forEach(function (c) { out.push([c.name, c.fit ? c.fit.TmFit : "", c.fit ? c.fit.TmDeriv : "", c.fit ? c.fit.TmFit - ref : "", c.fit ? c.fit.r2 : ""].join(",")); });
        BF.download("tm-table.csv", out.join("\n"));
      });
    }
    var inputPanel = h("div", { class: "panel" }, [
      h("h3", { text: "Your melt data" }),
      h("p", { class: "muted", html: "First column temperature (°C), then one column per sample (dye fluorescence or F350/F330). A header row names the conditions. Data stay in your browser." }),
      ta,
      h("div", { class: "ctrl", style: "margin-top:.5rem" }, [h("label", { class: "muted", text: "…or load a CSV/TXT file" }), fileIn]),
      h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Curve type" })]), risingSel]),
      h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Signal axis label" })]), yLab]),
      h("div", { class: "btn-row" }, [
        h("button", { class: "btn", type: "button", text: "Fit", onclick: runFit }),
        h("button", { class: "btn ghost", type: "button", text: "Load example", onclick: function () { ta.value = exampleCSV(); yLab.value = "F350/F330"; risingSel.value = "auto"; runFit(); } })
      ]),
      errEl
    ]);
    fitPane.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [inputPanel]), R2.el]));

    /* ── tabs ── */
    var tabSim = h("button", { type: "button", role: "tab", "aria-selected": "true", text: "Simulate & learn" });
    var tabFit = h("button", { type: "button", role: "tab", "aria-selected": "false", text: "Fit your own data" });
    function select(which) { var s = which === "sim"; tabSim.setAttribute("aria-selected", String(s)); tabFit.setAttribute("aria-selected", String(!s)); simPane.hidden = !s; fitPane.hidden = s; if (s) update(); else if (last) runFit(); }
    tabSim.addEventListener("click", function () { select("sim"); });
    tabFit.addEventListener("click", function () { select("fit"); });
    root.appendChild(h("div", { class: "tool-tabs", role: "tablist" }, [tabSim, tabFit]));
    root.appendChild(simPane);
    root.appendChild(fitPane);
    root.appendChild(h("p", { class: "muted", style: "margin-top:1rem", html: "Teaching tool: two-state unfolding from the Gibbs–Helmholtz equation, fitted with a Boltzmann model (ΔCp = 0) checked against SciPy. Real proteins can unfold in several steps and irreversibly; this does not replace your instrument's analysis." }));
    loadScenario(opts.scenario || "clean");
    if (opts.tab === "fit") select("fit");
  }

  BF.TSA = { mount: mount, simulate: simulate, fitMelt: fitMelt, fracU: fracU, apparentTm: apparentTm, kdAt: kdAt, assess: assess, SCENARIOS: SCENARIOS, BASE: BASE };
})();
