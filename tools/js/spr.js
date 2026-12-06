/* BioFit · SPR kinetics lab
   Simulates multi-cycle SPR sensorgrams from the rate equations,
   including mass-transport limitation (two-compartment model in its
   quasi-steady-state form), surface heterogeneity, non-specific binding,
   bulk refractive-index and DMSO effects, drift and incomplete
   regeneration. Fits a global 1:1 Langmuir model (analytic) or 1:1 with
   mass transport (numerical), plus a steady-state affinity fit, and
   grades the result. Mount with BF.SPR.mount(el, {scenario: "mtl"}). */
(function () {
  "use strict";
  var BF = window.BF;
  var h = BF.h;
  var KT_MIN = 1e5, KT_MAX = 1e13;
  var KD_FLOOR = 1e-7; // s⁻¹ (t½ ≈ 80 days): below anything SPR can resolve

  /* ── Rate equations ──────────────────────────────────────────────
     For site populations i with capacity Rmax_i:
       dR_i/dt = ka_i·Cs·(Rmax_i − R_i) − kd_i·R_i
     with the surface analyte concentration Cs from flux balance
       kt·(C − Cs) = Σ [ka_i·Cs·(Rmax_i − R_i) − kd_i·R_i]
     ⇒ Cs = (kt·C + Σ kd_i·R_i) / (kt + Σ ka_i·(Rmax_i − R_i)).
     kt in RU·M⁻¹·s⁻¹; kt → ∞ recovers the plain Langmuir model. */
  function deriv(sites, R, C, kt, out) {
    var Cs;
    if (!isFinite(kt)) Cs = C;
    else {
      var sKd = 0, sKa = 0;
      for (var i = 0; i < sites.length; i++) { sKd += sites[i].kd * R[i]; sKa += sites[i].ka * (sites[i].Rmax - R[i]); }
      Cs = (kt * C + sKd) / (kt + Math.max(sKa, 0));
    }
    for (var j = 0; j < sites.length; j++) out[j] = sites[j].ka * Cs * (sites[j].Rmax - R[j]) - sites[j].kd * R[j];
  }

  /* Integrate one cycle on an ascending time grid; injection runs [0, tA).
     Returns total bound response at each grid time and final state. */
  function integrate(sites, C, kt, tg, tA, R0) {
    var m = sites.length, R = R0 ? R0.slice() : new Array(m).fill(0);
    var k1 = new Array(m), k2 = new Array(m), k3 = new Array(m), k4 = new Array(m), tmp = new Array(m);
    var out = new Float64Array(tg.length);
    function total() { var s = 0; for (var i = 0; i < m; i++) s += R[i]; return s; }
    function advance(t0, t1, Cc) {
      var span = t1 - t0;
      if (span <= 0) return;
      var rate = 0;
      for (var i = 0; i < m; i++) rate += sites[i].ka * Cc + sites[i].kd;
      var hmax = Math.max(0.3 / (rate + 1e-9), span / 400);
      var n = Math.max(1, Math.ceil(span / hmax)), hh = span / n;
      for (var s = 0; s < n; s++) {
        deriv(sites, R, Cc, kt, k1);
        for (i = 0; i < m; i++) tmp[i] = R[i] + 0.5 * hh * k1[i];
        deriv(sites, tmp, Cc, kt, k2);
        for (i = 0; i < m; i++) tmp[i] = R[i] + 0.5 * hh * k2[i];
        deriv(sites, tmp, Cc, kt, k3);
        for (i = 0; i < m; i++) tmp[i] = R[i] + hh * k3[i];
        deriv(sites, tmp, Cc, kt, k4);
        for (i = 0; i < m; i++) R[i] += (hh / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
      }
    }
    out[0] = total();
    for (var j = 1; j < tg.length; j++) {
      var t0 = tg[j - 1], t1 = tg[j];
      var cuts = [t0];
      if (t0 < 0 && t1 > 0) cuts.push(0);
      if (t0 < tA && t1 > tA) cuts.push(tA);
      cuts.push(t1);
      for (var c = 1; c < cuts.length; c++) {
        var mid = 0.5 * (cuts[c - 1] + cuts[c]);
        advance(cuts[c - 1], cuts[c], mid >= 0 && mid < tA ? C : 0);
      }
      out[j] = total();
    }
    return { R: out, end: R.slice() };
  }

  /* Fast single-site transport model for fitting. Within a sub-step the
     equation dR/dt = g(R)·(a − b·R), g = 1/(1 + ka·(Rmax − R)/kt), is
     integrated exactly with g frozen at a midpoint estimate
     (exponential integrator, predictor–corrector). Unconditionally
     stable, so fast kinetics no longer force tiny steps. */
  function integrateFast(ka, kd, Rmax, C, kt, tg, tA) {
    var out = new Float64Array(tg.length), R = 0;
    function g(r) { return 1 / (1 + (ka * Math.max(Rmax - r, 0)) / kt); }
    function step(r, hh, Cc) {
      var b = ka * Cc + kd;
      if (b <= 0) return r;
      var Req = (ka * Cc * Rmax) / b;
      var r1 = Req + (r - Req) * Math.exp(-g(r) * b * hh);
      var gm = g(0.5 * (r + r1));
      return Req + (r - Req) * Math.exp(-gm * b * hh);
    }
    function advance(t0, t1, Cc) {
      var span = t1 - t0;
      if (span <= 0) return;
      var b = ka * Cc + kd, Req = b > 0 ? (ka * Cc * Rmax) / b : R;
      // more sub-steps when R moves a lot relative to the transport scale
      var change = Math.abs(Req - R) * (1 - Math.exp(-g(R) * b * span));
      var n = Math.min(40, Math.max(1, Math.ceil(change / (0.02 * Rmax + 1e-12))));
      for (var s = 0; s < n; s++) R = step(R, span / n, Cc);
    }
    out[0] = 0;
    for (var j = 1; j < tg.length; j++) {
      var t0 = tg[j - 1], t1 = tg[j];
      if (t0 < tA && t1 > tA) { advance(t0, tA, C); advance(tA, t1, 0); }
      else advance(t0, t1, 0.5 * (t0 + t1) < tA ? C : 0);
      out[j] = R;
    }
    return out;
  }

  /* Plain 1:1 Langmuir, analytic, aligned so R(0) = 0 at injection start. */
  function langmuir(ka, kd, Rmax, C, t, tA) {
    var kobs = ka * C + kd, Req = (ka * C * Rmax) / kobs;
    if (t < 0) return 0;
    if (t <= tA) return Req * (1 - Math.exp(-kobs * t));
    return Req * (1 - Math.exp(-kobs * tA)) * Math.exp(-kd * (t - tA));
  }

  /* ── Simulation ──────────────────────────────────────────────── */
  function concSeries(top, dil, n) {
    var c = [];
    for (var i = n - 1; i >= 0; i--) c.push(top / Math.pow(dil, i));
    return c;
  }
  function gridStep(tA, tD) { return Math.min(2, Math.max(0.1, (30 + tA + tD) / 450)); }

  function simulate(st) {
    var rnd = BF.rng(st.seed * 104729 + 7);
    var sites = [{ ka: st.ka, kd: st.kd, Rmax: st.Rmax * (1 - st.het) }];
    if (st.het > 0) sites.push({ ka: st.ka * 0.5, kd: st.kd * 0.05, Rmax: st.Rmax * st.het });
    var kt = st.kt30 * Math.pow(st.flow / 30, 1 / 3);
    var conc = concSeries(st.top, st.dil, st.nconc);
    var dt = gridStep(st.tA, st.tD), tBase = 30;
    var tg = [];
    for (var t = -tBase; t <= st.tA + st.tD + 1e-9; t += dt) tg.push(Number(t.toFixed(4)));
    var R0 = new Array(sites.length).fill(0);
    var bulkRaw = st.bulk + 1200 * st.dmso; // ~1200 RU per 1% DMSO
    var nsbScale = (st.nsb * st.Rmax) / st.top;
    var curves = [];
    conc.forEach(function (C) {
      var res = integrate(sites, C, kt, tg, st.tA, R0);
      R0 = res.end.map(function (r) { return r * st.regen; });
      var y = new Array(tg.length);
      for (var j = 0; j < tg.length; j++) {
        var tt = tg[j], inj = tt >= 0 && tt < st.tA, v = res.R[j];
        // non-specific binding: fast, non-saturable, proportional to C
        if (st.nsb > 0 && tt >= 0) v += nsbScale * C * (inj ? 1 - Math.exp(-tt / 1.5) : (1 - Math.exp(-st.tA / 1.5)) * Math.exp(-(tt - st.tA) / 1.5));
        // bulk refractive index
        var bulk = 0;
        if (!st.refSub) bulk = inj ? bulkRaw * (1 - Math.exp(-tt / 0.6)) : tt >= st.tA ? bulkRaw * Math.exp(-(tt - st.tA) / 0.6) : 0;
        else {
          var resid = 0.03 * st.bulk + (st.solventCorr ? 0 : 0.04 * 1200 * st.dmso);
          if (inj) bulk = resid;
          var spike = 0.15 * bulkRaw;
          if (tt >= 0) bulk += spike * Math.exp(-tt / 0.5);
          if (tt >= st.tA) bulk -= spike * Math.exp(-(tt - st.tA) / 0.5);
        }
        v += bulk + (st.drift / 60) * tt + st.noise * rnd.gauss();
        y[j] = v;
      }
      // align: zero at injection start (mean of 3 s before)
      var pre = [];
      for (j = 0; j < tg.length; j++) if (tg[j] >= -3 && tg[j] < 0) pre.push(y[j]);
      var z = pre.reduce(function (a, b) { return a + b; }, 0) / pre.length;
      curves.push({ C: C, t: tg, y: y.map(function (v) { return v - z; }) });
    });
    return { curves: curves, tA: st.tA, tD: st.tD, kt: kt };
  }

  /* ── Fitting ─────────────────────────────────────────────────── */
  function prepFit(curves, tA, tD, excl) {
    excl = excl == null ? 1.5 : excl;
    return curves.map(function (c) {
      var idx = [];
      for (var j = 0; j < c.t.length; j++) {
        var t = c.t[j];
        if (t < excl || t > tA + tD) continue;
        if (t >= tA && t < tA + excl) continue;
        if (t >= tA - 0.3 && t < tA) continue;
        idx.push(j);
      }
      var step = Math.max(1, Math.ceil(idx.length / 260));
      var sel = idx.filter(function (_, k) { return k % step === 0; });
      return { C: c.C, t: sel.map(function (j) { return c.t[j]; }), y: sel.map(function (j) { return c.y[j]; }) };
    });
  }

  function guesses(fd, tA) {
    var top = fd[fd.length - 1];
    var yA = 0, nA = 0;
    top.t.forEach(function (t, i) { if (t > tA * 0.85 && t < tA) { yA += top.y[i]; nA++; } });
    yA = nA ? yA / nA : Math.max.apply(null, top.y);
    // kd from the dissociation phase
    var d = [];
    top.t.forEach(function (t, i) { if (t > tA) d.push([t, top.y[i]]); });
    var kd0 = 1e-3;
    if (d.length > 4 && d[0][1] > 0) {
      var y0 = d[0][1], k = 0, end = d[d.length - 1];
      for (var i = 0; i < d.length; i++) if (d[i][1] < y0 * 0.5) { k = Math.log(2) / Math.max(d[i][0] - tA, 1e-3); break; }
      if (!k) k = -Math.log(Math.max(end[1], y0 * 1e-3) / y0) / Math.max(end[0] - tA, 1);
      kd0 = Math.min(Math.max(k, 1e-6), 20);
    }
    // kobs from the time to 63% of the association-end level
    var t63 = tA / 3;
    for (i = 0; i < top.t.length; i++) if (top.t[i] < tA && top.y[i] >= 0.63 * yA) { t63 = Math.max(top.t[i], 0.2); break; }
    var kobs = 1 / t63;
    var ka0 = Math.max((kobs - kd0) / top.C, kobs / top.C / 10, 10);
    var Rmax0 = Math.max(yA * (1 + kd0 / (ka0 * top.C)), 1e-3);
    return { ka: ka0, kd: kd0, Rmax: Rmax0 * 1.05 };
  }

  function fitKinetics(fd, tA, model, fitRI, start) {
    var g = start || guesses(fd, tA);
    var ys = [];
    fd.forEach(function (c) { ys = ys.concat(c.y); });
    function build(ka0, kt0) {
      var params = [{ name: "ka", value: ka0, log: true }, { name: "kd", value: g.kd, log: true }, { name: "Rmax", value: g.Rmax, log: true }];
      if (model === "mtl") params.push({ name: "kt", value: kt0, log: true });
      if (fitRI) fd.forEach(function (_, i) { params.push({ name: "RI" + i, value: 0, scale: Math.max(g.Rmax * 0.01, 0.01) }); });
      return params;
    }
    function residuals(p) {
      var ka = p[0], kd = Math.max(p[1], KD_FLOOR), Rmax = p[2], off = 3, kt = Infinity;
      if (model === "mtl") { kt = Math.min(Math.max(p[3], KT_MIN), KT_MAX); off = 4; }
      var r = [];
      fd.forEach(function (c, ci) {
        var RI = fitRI ? p[off + ci] : 0;
        if (model === "mtl") {
          var grid = [0].concat(c.t);
          var sol = integrateFast(ka, kd, Rmax, c.C, kt, grid, tA);
          for (var j = 0; j < c.t.length; j++) r.push(sol[j + 1] + (c.t[j] < tA ? RI : 0) - c.y[j]);
        } else {
          for (var k = 0; k < c.t.length; k++) r.push(langmuir(ka, kd, Rmax, c.C, c.t[k], tA) + (c.t[k] < tA ? RI : 0) - c.y[k]);
        }
      });
      return r;
    }
    var starts = model === "mtl" ? [[g.ka, g.ka * g.Rmax * 10], [g.ka * 3, g.ka * g.Rmax]] : [[g.ka], [g.ka * 0.1], [g.ka * 10]];
    var best = null;
    starts.forEach(function (s) {
      var r = BF.fit({ params: build(s[0], s[1]), residuals: residuals, y: ys, maxIter: model === "mtl" ? 80 : 150 });
      if (r.ok && (!best || r.ssr < best.ssr)) best = r;
    });
    if (!best) return null;
    best.model = model;
    var v = best.values;
    v.kd = Math.max(v.kd, KD_FLOOR);
    best.KD = v.kd / v.ka;
    // Smallest kd these data could detect: a decay of ~3σ (σ = fit RMSE) over the
    // dissociation window, for the curve with the largest signal at injection end.
    var Rend = 0, tDobs = 0;
    fd.forEach(function (c) {
      c.t.forEach(function (t, i) { if (t < tA && t > tA * 0.9) Rend = Math.max(Rend, c.y[i]); if (t > tA) tDobs = Math.max(tDobs, t - tA); });
    });
    best.kdLimit = Rend > 0 && tDobs > 0 ? Math.max(-Math.log(Math.max(1 - (3 * best.rmse) / Rend, 1e-9)) / tDobs, KD_FLOOR) : v.kd;
    // CI for KD via log-space covariance of kd and ka
    var j1 = best.free.indexOf("ka"), j2 = best.free.indexOf("kd");
    if (best.covU && j1 >= 0 && j2 >= 0) {
      var varLog = best.covU[j2][j2] + best.covU[j1][j1] - 2 * best.covU[j1][j2];
      var tq = BF.tQuantile(0.975, best.dof);
      var sl = Math.sqrt(Math.max(varLog, 0));
      best.ciKD = [best.KD * Math.exp(-tq * sl), best.KD * Math.exp(tq * sl)];
    }
    best.curves = function (curvesFull) {
      return curvesFull.map(function (c, ci) {
        var ts = c.t.filter(function (t) { return t >= 0; });
        var RI = fitRI ? v["RI" + ci] : 0;
        if (model === "mtl") {
          var sol = integrateFast(v.ka, v.kd, v.Rmax, c.C, Math.min(Math.max(v.kt, KT_MIN), KT_MAX), [0].concat(ts), tA);
          return ts.map(function (t, j) { return [t, sol[j + 1] + (t < tA ? RI : 0)]; });
        }
        return ts.map(function (t) { return [t, langmuir(v.ka, v.kd, v.Rmax, c.C, t, tA) + (t < tA ? RI : 0)]; });
      });
    };
    return best;
  }

  function steadyState(curves, tA) {
    var pts = [];
    curves.forEach(function (c) {
      var s = 0, n = 0;
      c.t.forEach(function (t, i) { if (t >= tA * 0.9 && t < tA - 0.5) { s += c.y[i]; n++; } });
      if (n) pts.push({ C: c.C, R: s / n });
    });
    if (pts.length < 3) return null;
    var Rm = Math.max.apply(null, pts.map(function (p) { return p.R; }));
    var half = pts.filter(function (p) { return p.R >= Rm / 2; })[0];
    var r = BF.fit({
      params: [{ name: "KD", value: half ? half.C : pts[Math.floor(pts.length / 2)].C, log: true }, { name: "Rmax", value: Math.max(Rm * 1.3, 1e-3), log: true }],
      residuals: function (p) { return pts.map(function (q) { return (p[1] * q.C) / (p[0] + q.C) - q.R; }); },
      y: pts.map(function (p) { return p.R; })
    });
    if (!r.ok) return null;
    r.pts = pts;
    return r;
  }

  function baselineNoise(curves) {
    // SD of residuals of a straight line through the pre-injection baseline
    var all = [];
    curves.forEach(function (c) {
      var xs = [], ys = [];
      c.t.forEach(function (t, i) { if (t < -0.5) { xs.push(t); ys.push(c.y[i]); } });
      if (xs.length < 5) return;
      var n = xs.length, mx = xs.reduce(function (a, b) { return a + b; }, 0) / n, my = ys.reduce(function (a, b) { return a + b; }, 0) / n;
      var sxy = 0, sxx = 0;
      for (var i = 0; i < n; i++) { sxy += (xs[i] - mx) * (ys[i] - my); sxx += (xs[i] - mx) * (xs[i] - mx); }
      var b = sxx ? sxy / sxx : 0;
      for (i = 0; i < n; i++) all.push(ys[i] - (my + b * (xs[i] - mx)));
      all.slope = (all.slope || []).concat([b]);
    });
    if (all.length < 5) return null;
    var sd = Math.sqrt(all.reduce(function (a, b) { return a + b * b; }, 0) / (all.length - 2));
    var slopes = all.slope || [0];
    var ms = slopes.reduce(function (a, b) { return a + b; }, 0) / slopes.length;
    // standard error of the mean baseline slope across cycles
    var se = slopes.length > 2 ? Math.sqrt(slopes.reduce(function (a, b) { return a + (b - ms) * (b - ms); }, 0) / (slopes.length - 1) / slopes.length) : NaN;
    return { sd: sd, slope: ms, slopeSE: se };
  }

  /* ── Quality assessment ──────────────────────────────────────── */
  function assess(ctx) {
    var items = [], f = ctx.fits[ctx.primary], f11 = ctx.fits["11"], fm = ctx.fits.mtl;
    if (!f) return [{ level: "critical", label: "Fit failed", detail: "The model could not be fitted. Check injection times and units." }];
    var v = f.values, tA = ctx.tA, tD = ctx.tD;
    var Cs = ctx.curves.map(function (c) { return c.C; });
    var Cmin = Math.min.apply(null, Cs), Cmax = Math.max.apply(null, Cs);

    // 1. Residuals vs baseline noise
    if (ctx.noise) {
      var ratio = f.rmse / ctx.noise.sd;
      items.push({
        level: ratio <= 1.5 ? "good" : ratio <= 3 ? "warning" : "critical",
        label: ratio <= 1.5 ? "Model describes the data" : "Systematic deviations from the model",
        tag: "residual RMS " + BF.sig(ratio, 2) + "× baseline noise",
        detail: ratio <= 1.5
          ? "Fit residuals (" + BF.sig(f.rmse, 2) + " RU) are comparable to the baseline noise (" + BF.sig(ctx.noise.sd, 2) + " RU)."
          : "Residuals (" + BF.sig(f.rmse, 2) + " RU) are well above the baseline noise (" + BF.sig(ctx.noise.sd, 2) + " RU). Look at the residual panel: curvature at the start of association suggests mass transport or bulk effects; a slow tail suggests heterogeneity or rebinding; a drifting baseline suggests drift."
      });
    }

    // 2. Mass transport
    if (f11 && fm) {
      var dA = f11.aicc - fm.aicc;
      var idx = (fm.values.ka * fm.values.Rmax) / Math.min(fm.values.kt, KT_MAX);
      var mtlBetter = dA > 10 && idx > 0.1;
      // Transport only "explains" the data if the transport fit is itself good;
      // otherwise the extra parameter is just absorbing some other artefact.
      var mtlRatio = ctx.noise ? fm.rmse / ctx.noise.sd : 1;
      if (mtlBetter && mtlRatio > 2) {
        items.push({
          level: "warning",
          label: "Deviations are not explained by mass transport",
          tag: "ΔAICc " + BF.sig(dA, 2) + " · residuals still " + BF.sig(mtlRatio, 2) + "× noise",
          detail: "Adding a transport term improves the fit, but residuals remain far above the baseline noise, so the extra parameter is absorbing a different problem (heterogeneity, non-specific binding, regeneration, drift). Do not interpret the fitted kt; diagnose the artefact instead."
        });
      }
      var mtlSeen = mtlBetter && mtlRatio <= 2;
      if (!(mtlBetter && mtlRatio > 2)) items.push({
        level: !mtlSeen ? "good" : idx > 1 ? "critical" : "warning",
        label: mtlSeen ? "Mass transport limits binding" : "No sign of mass-transport limitation",
        tag: "ΔAICc " + BF.sig(dA, 2) + (mtlSeen ? " · ka·Rmax/kt ≈ " + BF.sig(idx, 2) : ""),
        detail: mtlSeen
          ? "Adding a transport term improves the fit decisively. When ka·Rmax approaches kt, analyte is captured faster than it is delivered: association turns linear, dissociation slows through rebinding, and a 1:1 fit underestimates both ka and kd." + (ctx.primary === "11" ? " Switch the fit to <em>1:1 + mass transport</em>, and fix it experimentally: lower ligand density, higher flow, and compare 2–3 flow rates." : " The transport-corrected rates are more trustworthy, but the cure is experimental: lower ligand density and higher flow.")
          : "A transport term does not improve the fit" + (fm ? " (fitted kt ≫ ka·Rmax)" : "") + ". Confirm experimentally by checking that the curves do not change with flow rate."
      });
    }

    // 3. Dissociation information
    var fracD = 1 - Math.exp(-v.kd * tD);
    var tHalf = Math.log(2) / v.kd;
    var kdLim = f.kdLimit;
    var tHalfTxt = tHalf > 1e6 ? "> 1 week" : tHalf < 60 ? BF.sig(tHalf, 2) + " s" : tHalf < 7200 ? BF.sig(tHalf / 60, 2) + " min" : BF.sig(tHalf / 3600, 2) + " h";
    items.push({
      level: fracD < 0.05 ? "critical" : fracD < 0.2 ? "warning" : tHalf < 1 ? "warning" : "good",
      label: fracD < 0.05 ? "Too little dissociation to measure kd" : fracD < 0.2 ? "Limited dissociation" : tHalf < 1 ? "Kinetics near the instrument limit" : "Dissociation phase is informative",
      tag: (fracD < 0.001 ? "< 0.1" : Math.round(fracD * 1000) / 10) + "% dissociated · t½ " + tHalfTxt,
      detail: fracD < 0.05
        ? "Less than 5% of the complex dissociates within " + tD + " s, so kd (and therefore KD) is only an upper limit: report kd < " + BF.sci(kdLim, 2) + " s⁻¹ (KD < " + BF.fmtConc(kdLim / v.ka) + "), the smallest decay these data could detect. To measure it, extend dissociation to at least " + Math.max(1, Math.round(Math.log(1 / 0.95) / Math.max(v.kd, kdLim) / 60)) + " min, enough for ~5% decay."
        : tHalf < 1
          ? "With a half-life under a second, the rate constants approach what the instrument can resolve; treat ka and kd as estimates and rely on the steady-state KD."
          : fracD < 0.2 ? "Only " + Math.round(fracD * 100) + "% dissociation: kd is determined but with limited precision. A longer dissociation phase would help."
            : "Enough of the complex dissociates to define kd."
    });

    // 4. Association curvature / parameter correlation
    var kobsTop = v.ka * Cmax + v.kd;
    var rKaR = f.corr && f.corr.ka ? f.corr.ka.Rmax : NaN;
    var curv = kobsTop * tA;
    items.push({
      level: curv < 1 || Math.abs(rKaR) > 0.98 ? "warning" : "good",
      label: curv < 1 ? "Association barely curves" : "Association phase defines ka",
      tag: "kobs·t at top = " + BF.sig(curv, 2) + (isFinite(rKaR) ? " · r(ka, Rmax) = " + BF.sig(rKaR, 2) : ""),
      detail: curv < 1
        ? "Even the highest concentration is far from equilibrium at the end of the injection, so ka and Rmax trade off against each other. Increase the top concentration or the contact time."
        : "Curvature in the association phase separates ka from Rmax."
    });

    // 5. Rmax vs theoretical
    if (ctx.Rtheo > 0) {
      var act = v.Rmax / ctx.Rtheo;
      items.push({
        level: act > 1.2 ? "critical" : act < 0.3 ? "warning" : "good",
        label: act > 1.2 ? "Rmax exceeds the theoretical maximum" : act < 0.3 ? "Low surface activity" : "Rmax is plausible",
        tag: Math.round(act * 100) + "% of theoretical (" + BF.sig(ctx.Rtheo, 3) + " RU)",
        detail: act > 1.2
          ? "More signal than 1:1 binding to every immobilised ligand can produce: suspect non-specific binding, analyte aggregation, or more than one binding site."
          : act < 0.3 ? "Only a fraction of the ligand is binding-competent: denaturation during immobilisation, blocked binding sites, or the wrong stoichiometry."
            : "Fitted Rmax is consistent with the immobilisation level" + (ctx.RtheoNote ? " (" + ctx.RtheoNote + ")" : "") + "."
      });
    } else if (ctx.mode === "fit") {
      items.push({ level: "info", label: "Rmax not checked", detail: "Enter immobilisation level and molecular weights to compare fitted Rmax with the theoretical maximum." });
    }

    // 6. Concentration range (skipped when KD itself is only an upper limit)
    var lo = Cmin / f.KD, hi = Cmax / f.KD;
    if (fracD >= 0.05) items.push({
      level: hi < 1 || lo > 1 ? "critical" : hi < 3 || lo > 0.5 ? "warning" : "good",
      label: "Concentrations bracket KD",
      tag: BF.sig(lo, 2) + "–" + BF.sig(hi, 2) + "× KD",
      detail: hi < 1
        ? "All concentrations are below KD: the surface never approaches saturation, so Rmax (and the steady-state KD) are extrapolated."
        : lo > 1 ? "All concentrations are above KD: add lower concentrations to define the affinity."
          : "A series from ~0.1× to ~10× KD constrains both kinetics and affinity."
    });

    // 7. Kinetic vs steady-state KD
    if (ctx.ss) {
      var kobsLow = v.ka * Cmin + v.kd, eqLow = 1 - Math.exp(-kobsLow * tA);
      var rat = f.KD / ctx.ss.values.KD;
      var agree = rat >= 0.5 && rat <= 2;
      items.push({
        level: eqLow < 0.9 ? "info" : agree ? "good" : rat >= 1 / 3 && rat <= 3 ? "warning" : "critical",
        label: "Kinetic and steady-state KD " + (eqLow < 0.9 ? "(equilibrium not reached)" : agree ? "agree" : "disagree"),
        tag: "kinetic " + BF.fmtConc(f.KD) + " vs steady-state " + BF.fmtConc(ctx.ss.values.KD),
        detail: eqLow < 0.9
          ? "The lowest concentrations reach only " + Math.round(eqLow * 100) + "% of equilibrium during the injection, so the steady-state KD is biased high. For slow binders, trust the kinetic KD and lengthen the injection if you need a steady-state check."
          : agree ? "Two independent routes to KD give the same answer: a good sign that the 1:1 model holds."
            : "The two estimates differ by " + BF.sig(Math.max(rat, 1 / rat), 2) + "×. Typical causes: mass transport (biases kinetics), heterogeneity or non-specific binding (bias steady state), or a model that does not fit."
      });
    }

    // 8. Bulk / square-wave jumps
    if (ctx.jump && isFinite(ctx.jump.excess)) {
      var thr = Math.max(3 * (ctx.noise ? ctx.noise.sd : 0.1), 0.05 * v.Rmax);
      var big = Math.abs(ctx.jump.excess) > thr;
      items.push({
        level: big ? "warning" : "good",
        label: big ? "Bulk refractive-index jumps" : "No bulk-shift jumps",
        tag: "jump at injection " + BF.sig(ctx.jump.excess, 2) + " RU beyond kinetics",
        detail: big
          ? "The signal jumps at injection start/stop faster than any binding could. Use reference-cell and blank subtraction, a DMSO solvent correction for compound work, or fit a local RI term."
          : "Injection edges contain no sudden offsets beyond what the kinetics explain."
      });
    }

    // 9. Drift
    if (ctx.noise && isFinite(ctx.noise.slope)) {
      var driftTot = Math.abs(ctx.noise.slope) * (tA + tD);
      var significant = !(ctx.noise.slopeSE > 0) || Math.abs(ctx.noise.slope) > 3 * ctx.noise.slopeSE;
      if (significant && driftTot > Math.max(0.05 * v.Rmax, 3 * ctx.noise.sd)) {
        items.push({
          level: "warning", label: "Baseline drift",
          tag: BF.sig(ctx.noise.slope * 60, 2) + " RU/min",
          detail: "A drifting baseline adds ≈ " + BF.sig(driftTot, 2) + " RU over a cycle and is absorbed into kd. Equilibrate the surface longer, or double-reference with buffer blanks."
        });
      }
    }

    // 10. Truth (simulation)
    if (ctx.truth) {
      var t = ctx.truth;
      items.push({
        level: "info", label: "Simulation truth",
        tag: "true KD " + BF.fmtConc(t.kd / t.ka),
        detail: "True ka = " + BF.sci(t.ka, 3) + " M⁻¹s⁻¹, kd = " + BF.sci(t.kd, 3) + " s⁻¹; fitted ka = " + BF.sci(v.ka, 3) + ", kd = " + BF.sci(v.kd, 3) + ". True transport index ka·Rmax/kt = " + BF.sig(t.mtlIndex, 2) + (t.mtlIndex > 1 ? " (strongly transport-limited)" : t.mtlIndex > 0.1 ? " (partly transport-limited)" : " (negligible)") + "."
      });
    }
    return items;
  }

  function jumpExcess(curves, f, tA) {
    // compare signal change across each injection edge with what the fitted model predicts
    var ex = [];
    var fc = f.curves(curves);
    curves.forEach(function (c, ci) {
      function meanIn(a, b) {
        var s = 0, n = 0;
        c.t.forEach(function (t, i) { if (t >= a && t < b) { s += c.y[i]; n++; } });
        return n ? s / n : NaN;
      }
      function modelAt(t) {
        var arr = fc[ci], best = arr[0];
        for (var i = 0; i < arr.length; i++) if (Math.abs(arr[i][0] - t) < Math.abs(best[0] - t)) best = arr[i];
        return best[1];
      }
      var start = meanIn(0, 1.5) - meanIn(-1.5, 0) - modelAt(0.75);
      var end = meanIn(tA - 1.5, tA) - meanIn(tA, tA + 1.5) - (modelAt(tA - 0.75) - modelAt(tA + 0.75));
      if (isFinite(start)) ex.push(start);
      if (isFinite(end)) ex.push(end);
    });
    if (!ex.length) return null;
    var m = ex.reduce(function (a, b) { return a + b; }, 0) / ex.length;
    return { excess: m };
  }

  function analyse(curves, tA, tD, primary, fitRI, extra) {
    var fd = prepFit(curves, tA, tD);
    var f11 = fitKinetics(fd, tA, "11", fitRI);
    var fm = f11 ? fitKinetics(fd, tA, "mtl", fitRI, { ka: f11.values.ka, kd: f11.values.kd, Rmax: f11.values.Rmax }) : null;
    var fits = { "11": f11, mtl: fm };
    var ctx = Object.assign({ curves: curves, tA: tA, tD: tD, fits: fits, primary: primary }, extra || {});
    ctx.noise = baselineNoise(curves);
    ctx.ss = steadyState(curves, tA);
    if (fits[primary]) ctx.jump = jumpExcess(curves, fits[primary], tA);
    ctx.qc = assess(ctx);
    return ctx;
  }

  /* ── Scenarios ───────────────────────────────────────────────── */
  var BASE = { ka: 4e5, kd: 1e-2, Rmax: 25, flow: 30, kt30: 3e8, top: 400e-9, dil: 3, nconc: 5, tA: 240, tD: 600, noise: 0.15,
    bulk: 0, dmso: 0, refSub: true, solventCorr: true, drift: 0, nsb: 0, het: 0, regen: 0, primary: "11", fitRI: false, seed: 1 };
  var SCENARIOS = [
    { id: "clean", name: "Clean 1:1 interaction", set: {},
      note: "A small-molecule–protein interaction measured at low ligand density: KD 25 nM, five concentrations spanning ~0.2–16× KD, residuals at the noise level, and kinetic and steady-state KD in agreement. Change one slider at a time from here." },
    { id: "mtl", name: "Mass-transport limited antibody", set: { ka: 1.5e6, kd: 2e-4, Rmax: 450, flow: 10, top: 20e-9, dil: 4, nconc: 6, tA: 180, tD: 900, noise: 0.3, seed: 2 },
      note: "A fast-on antibody on a dense surface at low flow: ka·Rmax exceeds the transport coefficient about threefold. Association looks linear, dissociation is slowed by rebinding, and the 1:1 fit underestimates ka several-fold. Lower the capacity (Rmax) and raise the flow to watch the limitation disappear, or switch the fit to 1:1 + mass transport." },
    { id: "fragment", name: "Fragment with DMSO mismatch", set: { ka: 1e5, kd: 1, Rmax: 15, top: 200e-6, tA: 30, tD: 30, noise: 0.2, bulk: 20, dmso: 0.1, solventCorr: false, seed: 3 },
      note: "A 10 µM fragment with sub-second kinetics, run in DMSO with a 0.1% mismatch between running buffer and samples. Square-wave sensorgrams carry a bulk offset that reference subtraction alone does not remove. Tick solvent correction, and rely on the steady-state KD: the rate constants are at the instrument's limit." },
    { id: "hetero", name: "Heterogeneous surface", set: { ka: 3e5, kd: 2e-3, Rmax: 60, het: 0.3, top: 300e-9, tA: 150, tD: 900, noise: 0.2, seed: 4 },
      note: "30% of the immobilised ligand binds with a 20× slower off-rate (e.g. a mix of orientations after amine coupling). The biphasic dissociation cannot be described by one exponential: residuals are systematic and the kinetic KD drifts away from the steady-state value." },
    { id: "nsb", name: "Non-specific binding", set: { ka: 2e5, kd: 1e-2, Rmax: 30, nsb: 0.6, top: 2e-6, tA: 120, tD: 400, noise: 0.15, seed: 5 },
      note: "A sticky analyte adds a fast, non-saturable component proportional to concentration (60% of Rmax at the top concentration). Responses keep climbing with concentration, fitted Rmax exceeds the surface capacity, and the steady-state isotherm never plateaus." },
    { id: "regen", name: "Incomplete regeneration", set: { ka: 5e5, kd: 5e-4, Rmax: 100, regen: 0.35, top: 30e-9, tA: 150, tD: 600, noise: 0.2, seed: 6 },
      note: "Regeneration removes only 65% of bound analyte between cycles, so each cycle starts with fewer free sites. Higher concentrations, run last, under-report. The global fit cannot reconcile the cycles." },
    { id: "slowoff", name: "Off-rate too slow to measure", set: { ka: 5e5, kd: 2e-5, Rmax: 20, top: 10e-9, dil: 4, nconc: 6, tA: 300, tD: 300, noise: 0.2, seed: 7 },
      note: "A very tight complex (t½ ≈ 10 h) followed for only five minutes of dissociation. Less than 1% decays, so kd, and therefore KD, is only an upper limit. Stretch the dissociation time and watch the kd interval shrink." }
  ];

  function exampleCSV() {
    var st = Object.assign({}, BASE, { tA: 120, tD: 600, seed: 31 });
    var sim = simulate(st);
    var lines = ["# Example: reference- and blank-subtracted sensorgrams. Injection 0–120 s. Header = analyte concentration in nM.",
      ["time"].concat(sim.curves.map(function (c) { return Number((c.C / 1e-9).toPrecision(4)); })).join(",")];
    for (var j = 0; j < sim.curves[0].t.length; j++) {
      lines.push([sim.curves[0].t[j].toFixed(2)].concat(sim.curves.map(function (c) { return c.y[j].toFixed(3); })).join(","));
    }
    return lines.join("\n");
  }

  /* ── UI ──────────────────────────────────────────────────────── */
  var RAMP = ["--ramp-1", "--ramp-2", "--ramp-3", "--ramp-4", "--ramp-5"];
  function rampVar(i, n) { return RAMP[n <= 1 ? 4 : Math.round((i * 4) / (n - 1))]; }

  function mount(root, opts) {
    opts = opts || {};
    var st = Object.assign({}, BASE);
    var current = opts.scenario || "clean";
    root.innerHTML = "";
    root.classList.add("tool");

    function resultsArea() {
      var statRow = h("div", { class: "stat-row" });
      var plotEl = h("div"), ssEl = h("div");
      var qcEl = h("div"), paramEl = h("div", { class: "table-wrap" });
      var tableEl = h("details", { class: "data-table" }, [h("summary", { text: "Show steady-state table" })]);
      var ssPanel = h("div", null, [h("p", { class: "plot-title", text: "Steady-state affinity" }), h("p", { class: "plot-sub", text: "Mean response over the last 10% of each injection." }), ssEl]);
      var plotPanel = h("div", { class: "panel" }, [
        h("p", { class: "plot-title", text: "Sensorgrams with global fit" }),
        h("p", { class: "plot-sub", text: "Blue: data, light → dark with increasing concentration. Orange dashed: fitted model. Lower panel: residuals." }),
        statRow, plotEl
      ]);
      var lower = h("div", { class: "panel" }, [ssPanel, tableEl]);
      var qcPanel = h("div", { class: "panel" }, [h("h3", { text: "Quality checks" }), qcEl, h("h3", { text: "Fitted parameters" }), paramEl]);
      var plot = new BF.Plot(plotEl, { height: 320, residuals: true, residualHeight: 130 });
      var ssPlot = new BF.Plot(ssEl, { height: 210 });
      return { el: h("div", null, [plotPanel, lower, qcPanel]), plot: plot, ssPlot: ssPlot, statRow: statRow, qcEl: qcEl, paramEl: paramEl, tableEl: tableEl };
    }

    function renderResults(R, ctx) {
      var f = ctx.fits[ctx.primary];
      var n = ctx.curves.length;
      var series = [], resid = [];
      var fitCurves = f ? f.curves(ctx.curves) : null;
      ctx.curves.forEach(function (c, i) {
        var col = rampVar(i, n);
        series.push({ kind: "line", data: c.t.map(function (t, j) { return [t, c.y[j]]; }), color: col, label: BF.fmtConc(c.C), width: 1.6 });
      });
      if (fitCurves) {
        fitCurves.forEach(function (fc, i) {
          series.push({ kind: "line", data: fc, color: "--viz-2", width: 1.6, dash: "5 3", label: i === 0 ? "Fit (" + (ctx.primary === "mtl" ? "1:1 + transport" : "1:1") + ")" : "", legend: i === 0, hover: false });
          var c = ctx.curves[i], map = {};
          fc.forEach(function (p) { map[p[0]] = p[1]; });
          var rs = [];
          c.t.forEach(function (t, j) {
            if (t < 1.5 || (t >= ctx.tA && t < ctx.tA + 1.5) || !(t in map)) return;
            rs.push([t, c.y[j] - map[t]]);
          });
          resid.push({ kind: "line", data: rs, color: rampVar(i, n), width: 1.2, hover: false });
        });
      }
      R.plot.set({
        xLabel: "Time (s)", yLabel: "Response (RU)", hoverMode: "x",
        series: series,
        vbands: [[0, ctx.tA]],
        residuals: f ? { yLabel: "Residual (RU)", series: resid } : null,
        tipX: function (x) { return "t = " + BF.sig(x, 3) + " s"; },
        tipY: function (y) { return BF.sig(y, 3) + " RU"; }
      });

      // steady state
      if (ctx.ss) {
        var ss = ctx.ss, Cs = ss.pts.map(function (p) { return p.C; });
        var lo = Math.log10(Math.min.apply(null, Cs)) - 0.6, hi = Math.log10(Math.max.apply(null, Cs)) + 0.6, grid = [];
        for (var i = 0; i <= 120; i++) grid.push(Math.pow(10, lo + ((hi - lo) * i) / 120));
        var sv = [{ kind: "points", data: ss.pts.map(function (p) { return [p.C, p.R]; }), color: "--viz-ink", label: "Data" },
          { kind: "line", data: grid.map(function (c) { return [c, (ss.values.Rmax * c) / (ss.values.KD + c)]; }), color: "--viz-1", label: "Steady-state fit", hover: false }];
        var vl = [{ x: ss.values.KD, label: "KD(ss) " + BF.fmtConc(ss.values.KD), color: "--viz-1" }];
        if (f) vl.push({ x: f.KD, label: "KD(kin)", color: "--viz-2" });
        R.ssPlot.set({
          xLog: true, xLabel: "Analyte concentration", yLabel: "Req (RU)", series: sv, vlines: vl,
          xDomain: [Math.pow(10, lo), Math.pow(10, hi)], yIncludeZero: true,
          xFmt: function (v) { return BF.fmtConc(v, 2); },
          tip: function (d) { return "<strong>" + BF.fmtConc(d[0]) + "</strong><br>" + BF.sig(d[1], 3) + " RU"; }
        });
        var tb = "<div class='table-wrap'><table class='result-table'><thead><tr><th>Concentration</th><th>Req (RU)</th><th>Fit (RU)</th></tr></thead><tbody>";
        ss.pts.forEach(function (p) { tb += "<tr><td>" + BF.fmtConc(p.C) + "</td><td class='num'>" + p.R.toFixed(2) + "</td><td class='num'>" + ((ss.values.Rmax * p.C) / (ss.values.KD + p.C)).toFixed(2) + "</td></tr>"; });
        R.tableEl.innerHTML = "<summary>Show steady-state table</summary>" + tb + "</tbody></table></div>";
      }

      // headline
      R.statRow.innerHTML = "";
      if (f) {
        var ci = f.ciKD;
        var upper = 1 - Math.exp(-f.values.kd * ctx.tD) < 0.05;
        [["KD (kinetic)", upper ? "< " + BF.fmtConc(f.kdLimit / f.values.ka) : BF.fmtConc(f.KD), upper ? "upper limit (kd not resolved)" : ci ? "95% CI " + BF.fmtConc(ci[0], 2) + " – " + BF.fmtConc(ci[1], 2) : ""],
          ["ka", BF.sci(f.values.ka, 3), "M⁻¹ s⁻¹"],
          ["kd", upper ? "< " + BF.sci(f.kdLimit, 2) : BF.sci(f.values.kd, 3), "s⁻¹"],
          ["Rmax", BF.sig(f.values.Rmax, 3), "RU"]].forEach(function (s) {
          R.statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
        });
      }
      BF.renderQC(R.qcEl, ctx.qc);

      // parameter table
      var rows = "", w = ctx.fits["11"] && ctx.fits.mtl ? BF.akaikeWeights([ctx.fits["11"].aicc, ctx.fits.mtl.aicc]) : [1, 0];
      [["11", "1:1 Langmuir", 0], ["mtl", "1:1 + mass transport", 1]].forEach(function (m) {
        var ft = ctx.fits[m[0]];
        if (!ft) return;
        var v = ft.values;
        function ciTxt(k) { var c = ft.ci[k]; return c && isFinite(c[0]) ? " <span class='muted'>(" + BF.sci(c[0], 2) + "–" + BF.sci(c[1], 2) + ")</span>" : ""; }
        rows += "<tr><td>" + m[1] + (m[0] === ctx.primary ? " ★" : "") + "</td><td class='num'>" + BF.sci(v.ka, 3) + ciTxt("ka") + "</td><td class='num'>" + BF.sci(v.kd, 3) + ciTxt("kd") + "</td><td class='num'>" + BF.fmtConc(ft.KD) + "</td><td class='num'>" + BF.sig(v.Rmax, 3) + "</td><td class='num'>" + (m[0] === "mtl" ? BF.sci(Math.min(v.kt, KT_MAX), 2) : "–") + "</td><td class='num'>" + BF.sig(ft.rmse, 2) + "</td><td class='num'>" + Math.round(w[m[2]] * 100) + "%</td></tr>";
      });
      if (ctx.ss) rows += "<tr><td>Steady-state</td><td class='num'>–</td><td class='num'>–</td><td class='num'>" + BF.fmtConc(ctx.ss.values.KD) + "</td><td class='num'>" + BF.sig(ctx.ss.values.Rmax, 3) + "</td><td class='num'>–</td><td class='num'>" + BF.sig(ctx.ss.rmse, 2) + "</td><td class='num'>–</td></tr>";
      R.paramEl.innerHTML = "<table class='result-table'><thead><tr><th>Model</th><th>ka (M⁻¹s⁻¹)</th><th>kd (s⁻¹)</th><th>KD</th><th>Rmax (RU)</th><th>kt</th><th>RMSE (RU)</th><th>Akaike weight</th></tr></thead><tbody>" + rows + "</tbody></table>";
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
    var kdLine = h("div", { class: "hint" });
    var mtlLine = h("div", { class: "hint" });

    var sliders = [], timer = null;
    function update() {
      kdLine.textContent = "KD = kd/ka = " + BF.fmtConc(st.kd / st.ka) + " · t½ = " + BF.sig(Math.log(2) / st.kd, 2) + " s";
      var kt = st.kt30 * Math.pow(st.flow / 30, 1 / 3);
      mtlLine.textContent = "kt at this flow = " + BF.sci(kt, 2) + " · ka·Rmax/kt = " + BF.sig((st.ka * st.Rmax) / kt, 2);
      if (timer) clearTimeout(timer);
      timer = setTimeout(function () {
        var sim = simulate(st);
        var ctx = analyse(sim.curves, st.tA, st.tD, st.primary, st.fitRI, {
          mode: "sim", Rtheo: st.Rmax, RtheoNote: "simulated surface capacity",
          truth: { ka: st.ka, kd: st.kd, mtlIndex: (st.ka * st.Rmax) / sim.kt }
        });
        renderResults(R1, ctx);
      }, 40);
    }
    function add(el) { sliders.push(el); controls.appendChild(el); return el; }
    function sec(t) { controls.appendChild(h("h3", { text: t })); }
    sec("Binding truth");
    add(BF.slider({ label: "Association rate ka", min: 1e3, max: 1e7, log: true, get: function () { return st.ka; }, set: function (v) { st.ka = v; }, fmt: function (v) { return BF.sci(v, 2) + " M⁻¹s⁻¹"; }, onChange: update }));
    add(BF.slider({ label: "Dissociation rate kd", min: 1e-5, max: 5, log: true, get: function () { return st.kd; }, set: function (v) { st.kd = v; }, fmt: function (v) { return BF.sci(v, 2) + " s⁻¹"; }, onChange: update }));
    controls.appendChild(kdLine);
    add(BF.slider({ label: "Surface capacity Rmax (ligand density)", min: 2, max: 800, log: true, get: function () { return st.Rmax; }, set: function (v) { st.Rmax = v; }, fmt: function (v) { return BF.sig(v, 3) + " RU"; }, onChange: update }));
    sec("Experiment design");
    add(BF.slider({ label: "Flow rate", min: 5, max: 100, step: 1, get: function () { return st.flow; }, set: function (v) { st.flow = Math.round(v); }, fmt: function (v) { return Math.round(v) + " µL/min"; }, onChange: update, hint: "Transport coefficient kt scales with flow^⅓." }));
    add(BF.slider({ label: "Highest analyte concentration", min: 1e-11, max: 1e-3, log: true, get: function () { return st.top; }, set: function (v) { st.top = v; }, fmt: function (v) { return BF.fmtConc(v); }, onChange: update }));
    add(BF.slider({ label: "Dilution factor", min: 2, max: 4, step: 1, get: function () { return st.dil; }, set: function (v) { st.dil = Math.round(v); }, fmt: function (v) { return Math.round(v) + "-fold"; }, onChange: update }));
    add(BF.slider({ label: "Concentrations", min: 3, max: 8, step: 1, get: function () { return st.nconc; }, set: function (v) { st.nconc = Math.round(v); }, fmt: function (v) { return String(Math.round(v)); }, onChange: update }));
    add(BF.slider({ label: "Association (contact) time", min: 10, max: 600, step: 5, get: function () { return st.tA; }, set: function (v) { st.tA = Math.round(v / 5) * 5; }, fmt: function (v) { return Math.round(v) + " s"; }, onChange: update }));
    add(BF.slider({ label: "Dissociation time", min: 10, max: 3600, log: true, get: function () { return st.tD; }, set: function (v) { st.tD = Math.round(v); }, fmt: function (v) { return Math.round(v) + " s"; }, onChange: update }));
    add(BF.slider({ label: "Noise σ", min: 0.02, max: 2, log: true, get: function () { return st.noise; }, set: function (v) { st.noise = v; }, fmt: function (v) { return BF.sig(v, 2) + " RU"; }, onChange: update }));
    sec("Physics & artefacts");
    add(BF.slider({ label: "Transport coefficient kt at 30 µL/min", min: 1e7, max: 1e10, log: true, get: function () { return st.kt30; }, set: function (v) { st.kt30 = v; }, fmt: function (v) { return BF.sci(v, 2); }, onChange: update, hint: "RU·M⁻¹·s⁻¹; depends on flow-cell geometry and analyte size." }));
    controls.appendChild(mtlLine);
    add(BF.slider({ label: "Bulk refractive-index shift", min: 0, max: 100, step: 1, get: function () { return st.bulk; }, set: function (v) { st.bulk = v; }, fmt: function (v) { return Math.round(v) + " RU"; }, onChange: update }));
    add(BF.slider({ label: "DMSO mismatch (sample vs buffer)", min: 0, max: 0.5, step: 0.01, get: function () { return st.dmso; }, set: function (v) { st.dmso = v; }, fmt: function (v) { return v.toFixed(2) + "%"; }, onChange: update, hint: "1% DMSO ≈ 1200 RU of bulk signal." }));
    add(BF.checkbox({ label: "Reference-cell subtraction", get: function () { return st.refSub; }, set: function (v) { st.refSub = v; }, onChange: update }));
    add(BF.checkbox({ label: "DMSO solvent correction", get: function () { return st.solventCorr; }, set: function (v) { st.solventCorr = v; }, onChange: update }));
    add(BF.slider({ label: "Baseline drift", min: -3, max: 3, step: 0.05, get: function () { return st.drift; }, set: function (v) { st.drift = v; }, fmt: function (v) { return v.toFixed(2) + " RU/min"; }, onChange: update }));
    add(BF.slider({ label: "Non-specific binding at top conc.", min: 0, max: 1, step: 0.01, get: function () { return st.nsb; }, set: function (v) { st.nsb = v; }, fmt: function (v) { return Math.round(v * 100) + "% of Rmax"; }, onChange: update }));
    add(BF.slider({ label: "Slow-dissociating site population", min: 0, max: 0.6, step: 0.01, get: function () { return st.het; }, set: function (v) { st.het = v; }, fmt: function (v) { return Math.round(v * 100) + "%"; }, onChange: update }));
    add(BF.slider({ label: "Analyte left after regeneration", min: 0, max: 0.6, step: 0.01, get: function () { return st.regen; }, set: function (v) { st.regen = v; }, fmt: function (v) { return Math.round(v * 100) + "%"; }, onChange: update }));
    sec("Fitting");
    var modelSel = h("select", { "aria-label": "Kinetic model" }, [h("option", { value: "11", text: "1:1 Langmuir" }), h("option", { value: "mtl", text: "1:1 + mass transport" })]);
    modelSel.addEventListener("change", function () { st.primary = modelSel.value; update(); });
    controls.appendChild(h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Kinetic model" })]), modelSel]));
    add(BF.checkbox({ label: "Fit a local bulk (RI) term per curve", get: function () { return st.fitRI; }, set: function (v) { st.fitRI = v; }, onChange: update }));
    controls.appendChild(h("div", { class: "btn-row" }, [h("button", { class: "btn ghost", type: "button", text: "New noise", onclick: function () { st.seed++; update(); } })]));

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
    var ta = h("textarea", { class: "data-input", spellcheck: "false", "aria-label": "Paste SPR sensorgram data", placeholder: "time, 4.94, 14.8, 44.4, 133, 400\n-30, 0.01, -0.02, …" });
    var unitSel = h("select", { "aria-label": "Concentration unit" }, BF.concUnits.slice(1, 5).map(function (u) { return h("option", { value: u[0], text: u[0] }); }));
    unitSel.value = "nM";
    var tStart = h("input", { type: "number", value: "0", step: "any", "aria-label": "Injection start (s)" });
    var tEnd = h("input", { type: "number", value: "120", step: "any", "aria-label": "Injection end (s)" });
    var zeroBox = h("input", { type: "checkbox" }); zeroBox.checked = true;
    var model2 = h("select", { "aria-label": "Kinetic model" }, [h("option", { value: "11", text: "1:1 Langmuir" }), h("option", { value: "mtl", text: "1:1 + mass transport" })]);
    var riBox = h("input", { type: "checkbox" });
    var rlig = h("input", { type: "number", step: "any", placeholder: "e.g. 800", "aria-label": "Immobilised ligand (RU)" });
    var mwl = h("input", { type: "number", step: "any", placeholder: "e.g. 35000", "aria-label": "Ligand MW (Da)" });
    var mwa = h("input", { type: "number", step: "any", placeholder: "e.g. 350", "aria-label": "Analyte MW (Da)" });
    var stoich = h("input", { type: "number", step: "any", value: "1", "aria-label": "Binding sites per ligand" });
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
      if (!tbl.header || tbl.header.length < 2) { errEl.textContent = "Add a header row: time, then one analyte concentration per column."; return; }
      var unit = BF.unitFactor(unitSel.value);
      var cols = [];
      for (var i = 1; i < tbl.header.length; i++) {
        var c = parseFloat(String(tbl.header[i]).replace(",", "."));
        if (c > 0) cols.push({ i: i, C: c * unit });
      }
      if (cols.length < 2) { errEl.textContent = "Need at least two concentration columns with numeric headers (> 0)."; return; }
      var t0 = Number(tStart.value), t1 = Number(tEnd.value);
      if (!(t1 > t0)) { errEl.textContent = "Injection end must be after injection start."; return; }
      var tA = t1 - t0;
      var curves = cols.map(function (col) {
        var t = [], y = [];
        tbl.rows.forEach(function (r) { if (isFinite(r[0]) && isFinite(r[col.i])) { t.push(r[0] - t0); y.push(r[col.i]); } });
        return { C: col.C, t: t, y: y };
      }).filter(function (c) { return c.t.length > 10; }).sort(function (a, b) { return a.C - b.C; });
      if (curves.length < 2) { errEl.textContent = "Need at least two curves with more than 10 time points each."; return; }
      if (zeroBox.checked) curves.forEach(function (c) {
        var pre = [];
        c.t.forEach(function (t, j) { if (t >= -3 && t < 0) pre.push(c.y[j]); });
        if (!pre.length) c.t.forEach(function (t, j) { if (t < 0 && pre.length < 3) pre.push(c.y[j]); });
        var z = pre.length ? pre.reduce(function (a, b) { return a + b; }, 0) / pre.length : 0;
        c.y = c.y.map(function (v) { return v - z; });
      });
      var tMax = Math.max.apply(null, curves.map(function (c) { return c.t[c.t.length - 1]; }));
      var tD = tMax - tA;
      if (!(tD > 0)) { errEl.textContent = "No dissociation phase found after the injection end."; return; }
      var Rtheo = Number(rlig.value) > 0 && Number(mwl.value) > 0 && Number(mwa.value) > 0 ? Number(rlig.value) * (Number(mwa.value) / Number(mwl.value)) * (Number(stoich.value) || 1) : 0;
      R2.el.style.display = "";
      var ctx = analyse(curves, tA, tD, model2.value, riBox.checked, { mode: "fit", Rtheo: Rtheo, RtheoNote: Rtheo ? "Rtheo = R_ligand × MW_analyte/MW_ligand × sites" : "" });
      renderResults(R2, ctx);
      last = ctx;
    }
    function resultsCSV() {
      if (!last) return;
      var f = last.fits[last.primary], lines = ["# BioFit SPR results", "model," + (last.primary === "mtl" ? "1:1 + mass transport" : "1:1 Langmuir")];
      Object.keys(f.values).forEach(function (k) {
        var ci = f.ci[k] || [];
        lines.push(k + "," + f.values[k] + ",se," + (f.se[k] != null ? f.se[k] : "") + ",ci95_low," + (ci[0] != null ? ci[0] : "") + ",ci95_high," + (ci[1] != null ? ci[1] : ""));
      });
      lines.push("KD_M," + f.KD + (f.ciKD ? ",ci95_low," + f.ciKD[0] + ",ci95_high," + f.ciKD[1] : ""));
      if (last.ss) lines.push("KD_steady_state_M," + last.ss.values.KD + ",Rmax_ss," + last.ss.values.Rmax);
      lines.push("rmse_RU," + f.rmse, "");
      last.qc.forEach(function (q) { lines.push("check," + q.level + ',"' + q.label.replace(/"/g, "'") + '"'); });
      BF.download("spr-fit-results.csv", lines.join("\n"));
    }
    function row(label, el) { return h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: label })]), el]); }
    var inputPanel = h("div", { class: "panel" }, [
      h("h3", { text: "Your sensorgrams" }),
      h("p", { class: "muted", html: "Wide format: first column time (s), then one column per analyte concentration, with the concentration as the column header. Use reference- and blank-subtracted data. Data stay in your browser." }),
      ta,
      h("div", { class: "ctrl", style: "margin-top:.5rem" }, [h("label", { class: "muted", text: "…or load a CSV/TXT file" }), fileIn]),
      row("Header concentration unit", unitSel),
      h("div", { style: "display:grid;grid-template-columns:1fr 1fr;gap:.5rem" }, [row("Injection start (s)", tStart), row("Injection end (s)", tEnd)]),
      h("label", { class: "ctrl-check" }, [zeroBox, h("span", { text: "Zero each curve just before injection" })]),
      row("Kinetic model", model2),
      h("label", { class: "ctrl-check" }, [riBox, h("span", { text: "Fit a local bulk (RI) term per curve" })]),
      h("h3", { text: "Theoretical Rmax (optional)" }),
      h("div", { style: "display:grid;grid-template-columns:1fr 1fr;gap:.5rem" }, [row("Ligand level (RU)", rlig), row("Sites per ligand", stoich), row("Ligand MW (Da)", mwl), row("Analyte MW (Da)", mwa)]),
      h("div", { class: "btn-row" }, [
        h("button", { class: "btn", type: "button", text: "Fit", onclick: runFit }),
        h("button", { class: "btn ghost", type: "button", text: "Load example", onclick: function () { ta.value = exampleCSV(); unitSel.value = "nM"; tStart.value = "0"; tEnd.value = "120"; runFit(); } }),
        h("button", { class: "btn ghost", type: "button", text: "Download results (CSV)", onclick: resultsCSV }),
        h("button", { class: "btn ghost", type: "button", text: "Download plot (SVG)", onclick: function () { if (last) BF.exportSVG(R2.plot, "spr-fit.svg"); } })
      ]),
      errEl
    ]);
    fitPane.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [inputPanel]), R2.el]));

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
    root.appendChild(h("p", { class: "muted", style: "margin-top:1rem", html: "Teaching tool: global least-squares fits of all curves at once; the transport model uses the quasi-steady-state two-compartment approximation. 1–2 s around each injection edge are excluded from fitting. It does not replace your instrument's evaluation software." }));
    loadScenario(current);
    if (opts.tab === "fit") select("fit");
  }

  BF.SPR = { mount: mount, simulate: simulate, analyse: analyse, langmuir: langmuir, integrate: integrate, integrateFast: integrateFast, SCENARIOS: SCENARIOS, BASE: BASE };
})();
