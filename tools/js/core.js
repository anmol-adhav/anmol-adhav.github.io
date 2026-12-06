/* BioFit core: random numbers, special functions, a Levenberg–Marquardt
   least-squares fitter with parameter uncertainties, model-selection
   statistics, CSV parsing, number formatting and small UI helpers.
   Plain script (no modules) so it runs from file://, GitHub Pages and
   embedded previews alike. Exposes window.BF. */
(function () {
  "use strict";
  var BF = (window.BF = window.BF || {});

  /* ── Random numbers (seeded, reproducible demos) ─────────────── */
  BF.rng = function (seed) {
    var a = seed >>> 0;
    var spare = null;
    function uniform() {
      a = (a + 0x6d2b79f5) | 0;
      var t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    }
    function gauss() {
      if (spare !== null) { var s = spare; spare = null; return s; }
      var u1 = 0;
      while (u1 === 0) u1 = uniform();
      var u2 = uniform();
      var r = Math.sqrt(-2 * Math.log(u1));
      spare = r * Math.sin(2 * Math.PI * u2);
      return r * Math.cos(2 * Math.PI * u2);
    }
    return { uniform: uniform, gauss: gauss };
  };

  /* ── Special functions ───────────────────────────────────────── */
  function lgamma(x) {
    var c = [76.18009172947146, -86.50532032941677, 24.01409824083091,
      -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    var y = x, tmp = x + 5.5;
    tmp -= (x + 0.5) * Math.log(tmp);
    var ser = 1.000000000190015;
    for (var j = 0; j < 6; j++) ser += c[j] / ++y;
    return -tmp + Math.log((2.5066282746310005 * ser) / x);
  }
  function betacf(a, b, x) {
    var MAXIT = 300, EPS = 3e-14, FPMIN = 1e-300;
    var qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - (qab * x) / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    var h = d;
    for (var m = 1; m <= MAXIT; m++) {
      var m2 = 2 * m, aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      var del = d * c;
      h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  /* Regularized incomplete beta I_x(a, b) */
  function incbeta(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    var bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return (bt * betacf(a, b, x)) / a;
    return 1 - (bt * betacf(b, a, 1 - x)) / b;
  }
  BF.tCDF = function (t, df) {
    var x = df / (df + t * t);
    var tail = 0.5 * incbeta(x, df / 2, 0.5);
    return t >= 0 ? 1 - tail : tail;
  };
  BF.tQuantile = function (p, df) {
    if (df <= 0 || !isFinite(df)) return NaN;
    if (p === 0.5) return 0;
    if (p < 0.5) return -BF.tQuantile(1 - p, df);
    var lo = 0, hi = 1;
    while (BF.tCDF(hi, df) < p && hi < 1e6) hi *= 2;
    for (var i = 0; i < 100; i++) {
      var mid = 0.5 * (lo + hi);
      if (BF.tCDF(mid, df) < p) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
  };
  BF.fCDF = function (f, d1, d2) {
    if (f <= 0) return 0;
    return incbeta((d1 * f) / (d1 * f + d2), d1 / 2, d2 / 2);
  };
  BF.normCDF = function (z) {
    // Abramowitz & Stegun 7.1.26 via erf
    var s = z < 0 ? -1 : 1, x = Math.abs(z) / Math.SQRT2;
    var t = 1 / (1 + 0.3275911 * x);
    var y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
    return 0.5 * (1 + s * y);
  };

  /* ── Linear algebra (small dense systems) ────────────────────── */
  function solve(A, b) {
    var n = b.length, M = A.map(function (r, i) { return r.slice().concat([b[i]]); });
    for (var c = 0; c < n; c++) {
      var p = c;
      for (var r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
      if (Math.abs(M[p][c]) < 1e-300) return null;
      var tmp = M[c]; M[c] = M[p]; M[p] = tmp;
      for (r = c + 1; r < n; r++) {
        var f = M[r][c] / M[c][c];
        for (var k = c; k <= n; k++) M[r][k] -= f * M[c][k];
      }
    }
    var x = new Array(n);
    for (var i = n - 1; i >= 0; i--) {
      var s = M[i][n];
      for (var j = i + 1; j < n; j++) s -= M[i][j] * x[j];
      x[i] = s / M[i][i];
    }
    return x;
  }
  function invert(A) {
    var n = A.length, out = [];
    for (var i = 0; i < n; i++) out.push(new Array(n));
    for (var c = 0; c < n; c++) {
      var e = new Array(n).fill(0); e[c] = 1;
      var col = solve(A, e);
      if (!col) return null;
      for (var r = 0; r < n; r++) out[r][c] = col[r];
    }
    return out;
  }
  BF.solve = solve;

  function sumsq(r) { var s = 0; for (var i = 0; i < r.length; i++) s += r[i] * r[i]; return s; }

  /* ── Levenberg–Marquardt ─────────────────────────────────────────
     opts.params: [{name, value, log (fit in log space ⇒ positive), fixed}]
     opts.residuals(p) → array of (model − data) [/ sigma]
     opts.y (optional): observed values, for R²
     opts.sigmaKnown: residuals already divided by known σ (no rescaling)
     Returns values, standard errors, 95% CIs (asymmetric for log params),
     correlation matrix, SSR, AICc, convergence info. */
  BF.fit = function (opts) {
    var spec = opts.params;
    var free = [];
    spec.forEach(function (s, i) { if (!s.fixed) free.push(i); });
    var k = free.length;
    function P(u) {
      var p = spec.map(function (s) { return s.value; });
      for (var j = 0; j < k; j++) {
        var i = free[j];
        p[i] = spec[i].log ? Math.exp(u[j]) : u[j];
      }
      return p;
    }
    function R(u) {
      var r = opts.residuals(P(u));
      for (var i = 0; i < r.length; i++) if (!isFinite(r[i])) return null;
      return r;
    }
    var u = free.map(function (i) { return spec[i].log ? Math.log(spec[i].value) : spec[i].value; });
    var r = R(u);
    if (!r) return { ok: false, error: "Model could not be evaluated at the starting values." };
    var n = r.length;
    var ssr = sumsq(r);
    var lambda = 1e-3, iter = 0, maxIter = opts.maxIter || 200, converged = false;

    function jacobian(uv) {
      var J = [];
      for (var i = 0; i < n; i++) J.push(new Array(k));
      for (var j = 0; j < k; j++) {
        var h = 1e-6 * Math.max(Math.abs(uv[j]), spec[free[j]].log ? 1 : (spec[free[j]].scale || 1));
        var up = uv.slice(), dn = uv.slice();
        up[j] += h; dn[j] -= h;
        var ru = R(up), rd = R(dn);
        if (!ru || !rd) {
          // fall back to one-sided difference
          var r0 = R(uv);
          ru = ru || r0; rd = rd || r0;
          var hh = ru === r0 || rd === r0 ? h : 2 * h;
          for (var a = 0; a < n; a++) J[a][j] = (ru[a] - rd[a]) / hh;
        } else {
          for (var b = 0; b < n; b++) J[b][j] = (ru[b] - rd[b]) / (2 * h);
        }
      }
      return J;
    }
    function normal(J, rr) {
      var A = [], g = new Array(k).fill(0);
      for (var a = 0; a < k; a++) A.push(new Array(k).fill(0));
      for (var i = 0; i < n; i++) {
        var Ji = J[i];
        for (var a2 = 0; a2 < k; a2++) {
          g[a2] += Ji[a2] * rr[i];
          for (var b2 = a2; b2 < k; b2++) A[a2][b2] += Ji[a2] * Ji[b2];
        }
      }
      for (a2 = 0; a2 < k; a2++) for (b2 = 0; b2 < a2; b2++) A[a2][b2] = A[b2][a2];
      return { A: A, g: g };
    }

    if (k > 0) {
      var J = jacobian(u), NE = normal(J, r);
      while (iter < maxIter) {
        iter++;
        var Ad = NE.A.map(function (row, i) {
          var rr = row.slice();
          rr[i] += lambda * Math.max(row[i], 1e-12);
          return rr;
        });
        var delta = solve(Ad, NE.g.map(function (v) { return -v; }));
        if (!delta) { lambda *= 10; if (lambda > 1e12) break; continue; }
        var un = u.map(function (v, i) { return v + delta[i]; });
        var rn = R(un);
        var ssrN = rn ? sumsq(rn) : Infinity;
        if (ssrN < ssr) {
          var rel = (ssr - ssrN) / Math.max(ssr, 1e-300);
          var stepSmall = delta.every(function (d, i) { return Math.abs(d) <= 1e-9 * (Math.abs(un[i]) + 1e-9); });
          u = un; r = rn; ssr = ssrN;
          lambda = Math.max(lambda / 10, 1e-12);
          if (rel < 1e-12 || stepSmall) { converged = true; break; }
          J = jacobian(u); NE = normal(J, r);
        } else {
          lambda *= 10;
          if (lambda > 1e12) { converged = true; break; } // cannot improve: at a minimum
        }
      }
      J = jacobian(u); NE = normal(J, r);
    }

    var dof = n - k;
    var s2 = opts.sigmaKnown ? 1 : dof > 0 ? ssr / dof : NaN;
    var cov = k > 0 ? invert(NE.A) : [];
    var p = P(u);
    var tval = dof > 0 ? BF.tQuantile(0.975, dof) : NaN;
    var out = {
      ok: true, converged: converged, iterations: iter,
      n: n, k: k, dof: dof, ssr: ssr, s2: s2, residuals: r,
      values: {}, se: {}, ci: {}, seLog: {}, free: free.map(function (i) { return spec[i].name; }),
      corr: {}, covU: null
    };
    spec.forEach(function (s, i) { out.values[s.name] = p[i]; });
    if (cov) {
      var covU = cov.map(function (row) { return row.map(function (v) { return v * s2; }); });
      out.covU = covU;
      free.forEach(function (i, j) {
        var name = spec[i].name, seu = Math.sqrt(Math.max(covU[j][j], 0));
        if (spec[i].log) {
          out.seLog[name] = seu;
          out.se[name] = p[i] * seu;
          out.ci[name] = [Math.exp(u[j] - tval * seu), Math.exp(u[j] + tval * seu)];
        } else {
          out.se[name] = seu;
          out.ci[name] = [u[j] - tval * seu, u[j] + tval * seu];
        }
        out.corr[name] = {};
        free.forEach(function (i2, j2) {
          out.corr[name][spec[i2].name] = covU[j][j2] / Math.sqrt(covU[j][j] * covU[j2][j2]);
        });
      });
    } else {
      free.forEach(function (i) {
        out.se[spec[i].name] = Infinity;
        out.ci[spec[i].name] = [NaN, NaN];
      });
      out.singular = true;
    }
    // Information criteria
    var ll = n * Math.log(Math.max(ssr, 1e-300) / n);
    out.aic = ll + 2 * (k + 1);
    out.aicc = n - k - 2 > 0 ? out.aic + (2 * (k + 1) * (k + 2)) / (n - k - 2) : Infinity;
    if (opts.y) {
      var mean = opts.y.reduce(function (a, b) { return a + b; }, 0) / opts.y.length;
      var sst = opts.y.reduce(function (a, b) { return a + (b - mean) * (b - mean); }, 0);
      out.r2 = sst > 0 ? 1 - ssr / sst : NaN;
    }
    out.rmse = dof > 0 ? Math.sqrt(ssr / dof) : NaN;
    return out;
  };

  /* Wald–Wolfowitz runs test on residual signs. Few runs ⇒ systematic
     misfit. Returns one-sided p (probability of this few runs or fewer). */
  BF.runsTest = function (res) {
    var s = res.filter(function (v) { return v !== 0; }).map(function (v) { return v > 0; });
    var n1 = s.filter(Boolean).length, n2 = s.length - n1;
    if (n1 < 2 || n2 < 2) return { runs: NaN, expected: NaN, p: NaN };
    var runs = 1;
    for (var i = 1; i < s.length; i++) if (s[i] !== s[i - 1]) runs++;
    var N = n1 + n2, mu = (2 * n1 * n2) / N + 1;
    var v = (2 * n1 * n2 * (2 * n1 * n2 - N)) / (N * N * (N - 1));
    var z = (runs - mu) / Math.sqrt(v);
    return { runs: runs, expected: mu, z: z, p: BF.normCDF(z) };
  };

  /* Akaike weights for a set of fits (lower AICc = better). */
  BF.akaikeWeights = function (aiccs) {
    var m = Math.min.apply(null, aiccs);
    var w = aiccs.map(function (a) { return Math.exp(-0.5 * (a - m)); });
    var s = w.reduce(function (a, b) { return a + b; }, 0);
    return w.map(function (x) { return x / s; });
  };

  /* ── CSV / text parsing ──────────────────────────────────────── */
  BF.parseTable = function (text) {
    var lines = String(text).replace(/\r/g, "").split("\n")
      .map(function (l) { return l.trim(); })
      .filter(function (l) { return l && l[0] !== "#"; });
    if (!lines.length) return { header: null, rows: [] };
    var first = lines[0], delim;
    if (first.indexOf("\t") >= 0) delim = "\t";
    else if (first.indexOf(";") >= 0) delim = ";";
    else if (first.indexOf(",") >= 0) delim = ",";
    else delim = /\s+/;
    var decimalComma = delim === ";" || delim === "\t";
    function split(l) {
      return l.split(delim).map(function (t) { return t.trim().replace(/^"|"$/g, ""); });
    }
    function num(t) {
      if (t === "" || t == null) return NaN;
      if (decimalComma) t = t.replace(",", ".");
      return Number(t);
    }
    var header = null, start = 0;
    var firstCells = split(first);
    if (firstCells.some(function (c) { return c !== "" && isNaN(num(c)); })) {
      header = firstCells; start = 1;
    }
    var rows = [];
    for (var i = start; i < lines.length; i++) {
      var cells = split(lines[i]).map(num);
      if (cells.some(function (v) { return !isNaN(v); })) rows.push(cells);
    }
    return { header: header, rows: rows, headerRaw: header ? firstCells : null };
  };

  /* ── Formatting ──────────────────────────────────────────────── */
  var SUP = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };
  BF.sup = function (n) { return String(n).split("").map(function (c) { return SUP[c] || c; }).join(""); };
  BF.sig = function (x, d) {
    if (!isFinite(x)) return x > 0 ? "∞" : x < 0 ? "−∞" : "–";
    if (x === 0) return "0";
    var v = Number(x.toPrecision(d || 3));
    var a = Math.abs(v);
    var s = a >= 1e5 || a < 1e-3 ? BF.sci(v, d) : String(v);
    return s.replace("-", "−");
  };
  BF.sci = function (x, d) {
    if (!isFinite(x)) return "–";
    if (x === 0) return "0";
    var e = Math.floor(Math.log10(Math.abs(x)));
    var m = x / Math.pow(10, e);
    if (Math.abs(Number(m.toPrecision(d || 3))) >= 10) { e += 1; m /= 10; }
    var ms = Number(m.toPrecision(d || 3));
    if (e === 0) return String(ms).replace("-", "−");
    if (e === 1) return String(Number((ms * 10).toPrecision(d || 3))).replace("-", "−");
    return (ms === 1 ? "" : String(ms).replace("-", "−") + " × ") + "10" + BF.sup(e);
  };
  var CONC_UNITS = [["M", 1], ["mM", 1e-3], ["µM", 1e-6], ["nM", 1e-9], ["pM", 1e-12], ["fM", 1e-15]];
  BF.concUnits = CONC_UNITS;
  BF.fmtConc = function (M, d) {
    if (!isFinite(M)) return "–";
    if (M === 0) return "0";
    for (var i = 0; i < CONC_UNITS.length; i++) {
      if (Math.abs(M) >= CONC_UNITS[i][1] * 0.9995) {
        var v = Number((M / CONC_UNITS[i][1]).toPrecision(d || 3));
        return String(v) + " " + CONC_UNITS[i][0];
      }
    }
    return String(Number((M / 1e-15).toPrecision(d || 3))) + " fM";
  };
  BF.unitFactor = function (u) {
    for (var i = 0; i < CONC_UNITS.length; i++) if (CONC_UNITS[i][0] === u) return CONC_UNITS[i][1];
    return 1;
  };

  /* ── Small DOM helpers ───────────────────────────────────────── */
  BF.h = function (tag, attrs, children) {
    var el = document.createElement(tag);
    if (attrs) Object.keys(attrs).forEach(function (k) {
      var v = attrs[k];
      if (v == null || v === false) return;
      if (k === "class") el.className = v;
      else if (k === "text") el.textContent = v;
      else if (k === "html") el.innerHTML = v;
      else if (k.slice(0, 2) === "on") el.addEventListener(k.slice(2), v);
      else el.setAttribute(k, v === true ? "" : v);
    });
    (children || []).forEach(function (c) {
      if (c == null) return;
      el.appendChild(typeof c === "string" ? document.createTextNode(c) : c);
    });
    return el;
  };
  BF.esc = function (s) {
    return String(s).replace(/[&<>"]/g, function (c) { return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]; });
  };

  var uid = 0;
  /* Slider bound to a state object. Log sliders move in log10 space. */
  BF.slider = function (cfg) {
    var id = "bf-s-" + ++uid;
    var toPos = cfg.log ? function (v) { return Math.log10(v); } : function (v) { return v; };
    var fromPos = cfg.log ? function (p) { return Math.pow(10, p); } : function (p) { return p; };
    var input = BF.h("input", {
      type: "range", id: id,
      min: toPos(cfg.min), max: toPos(cfg.max),
      step: cfg.step || (cfg.log ? 0.01 : (cfg.max - cfg.min) / 200),
      value: toPos(cfg.get())
    });
    var out = BF.h("output", { for: id, text: cfg.fmt(cfg.get()) });
    input.addEventListener("input", function () {
      var v = fromPos(Number(input.value));
      if (cfg.round) v = cfg.round(v);
      cfg.set(v);
      out.textContent = cfg.fmt(v);
      cfg.onChange();
    });
    var wrap = BF.h("div", { class: "ctrl" }, [
      BF.h("div", { class: "ctrl-head" }, [BF.h("label", { for: id, text: cfg.label }), out]),
      input,
      cfg.hint ? BF.h("div", { class: "hint", text: cfg.hint }) : null
    ]);
    wrap.refresh = function () { input.value = toPos(cfg.get()); out.textContent = cfg.fmt(cfg.get()); };
    return wrap;
  };
  BF.checkbox = function (cfg) {
    var input = BF.h("input", { type: "checkbox" });
    input.checked = !!cfg.get();
    input.addEventListener("change", function () { cfg.set(input.checked); cfg.onChange(); });
    var lab = BF.h("label", { class: "ctrl-check" }, [input, BF.h("span", { html: cfg.label })]);
    lab.refresh = function () { input.checked = !!cfg.get(); };
    return lab;
  };

  /* QC list: items {level: good|warning|critical|info, label, tag, detail} */
  var ICON = { good: "✓", warning: "!", critical: "✕", info: "i" };
  var WORD = { good: "Pass", warning: "Check", critical: "Problem", info: "Note" };
  BF.renderQC = function (el, items) {
    el.innerHTML = "";
    var ul = BF.h("ul", { class: "qc-list" });
    items.forEach(function (it) {
      ul.appendChild(BF.h("li", { class: "qc-item qc-" + it.level }, [
        BF.h("span", { class: "qc-icon", "aria-hidden": "true", text: ICON[it.level] }),
        BF.h("div", null, [
          BF.h("div", { class: "qc-label", html: BF.esc(it.label) + '<span class="tag">' + WORD[it.level] + (it.tag ? " · " + BF.esc(it.tag) : "") + "</span>" }),
          it.detail ? BF.h("div", { class: "qc-detail", html: it.detail }) : null
        ])
      ]));
    });
    el.appendChild(ul);
  };

  BF.download = function (filename, text, mime) {
    var blob = new Blob([text], { type: mime || "text/csv" });
    var a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); a.remove(); }, 500);
  };

  BF.cssVar = function (name, el) {
    return getComputedStyle(el || document.documentElement).getPropertyValue(name).trim();
  };
})();
