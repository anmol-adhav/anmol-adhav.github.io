/* BioFit · Cryo-EM lab (sample)
   Four linked teaching modules for single-particle cryo-EM, all in 2D:
     A. Averaging — signal emerging from noise as particle number grows, and
        the template-bias ("Einstein from noise") trap.
     B. Resolution — gold-standard FSC between half-maps, the 0.143 cutoff,
        over-fitting when the halves are not independent, and the tight-mask
        artefact.
     C. CTF — the contrast transfer function, Thon rings, and phase-flip
        correction.
     D. Orientation — projections build the map (central-slice / back-projection);
        preferred orientation under-samples Fourier space and smears the result.
   2D teaching models; the arithmetic mirrors the real 3D pipeline.
   Mount with BF.CryoEM.mount(el, {module: "average"}). */
(function () {
  "use strict";
  var BF = window.BF, h = BF.h;
  var N = 128, PX = 1.2;            // grid, Å per pixel → Nyquist 2.4 Å

  /* ── FFT (radix-2) ───────────────────────────────────────────── */
  function fft1(re, im, inv) {
    var n = re.length, i, j, k;
    for (i = 1, j = 0; i < n; i++) {
      var bit = n >> 1;
      for (; j & bit; bit >>= 1) j ^= bit;
      j ^= bit;
      if (i < j) { var t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
    }
    for (var len = 2; len <= n; len <<= 1) {
      var ang = (2 * Math.PI / len) * (inv ? 1 : -1), wr = Math.cos(ang), wi = Math.sin(ang);
      for (i = 0; i < n; i += len) {
        var cr = 1, ci = 0;
        for (k = 0; k < len / 2; k++) {
          var a = i + k, b = a + len / 2;
          var xr = re[b] * cr - im[b] * ci, xi = re[b] * ci + im[b] * cr;
          re[b] = re[a] - xr; im[b] = im[a] - xi; re[a] += xr; im[a] += xi;
          var ncr = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = ncr;
        }
      }
    }
  }
  var _r = new Float64Array(N), _i = new Float64Array(N);
  function fft2(re, im, inv) {
    var x, y;
    for (y = 0; y < N; y++) { for (x = 0; x < N; x++) { _r[x] = re[y * N + x]; _i[x] = im[y * N + x]; } fft1(_r, _i, inv); for (x = 0; x < N; x++) { re[y * N + x] = _r[x]; im[y * N + x] = _i[x]; } }
    for (x = 0; x < N; x++) { for (y = 0; y < N; y++) { _r[y] = re[y * N + x]; _i[y] = im[y * N + x]; } fft1(_r, _i, inv); for (y = 0; y < N; y++) { re[y * N + x] = _r[y]; im[y * N + x] = _i[y]; } }
    if (inv) for (var m = 0; m < N * N; m++) { re[m] /= N * N; im[m] /= N * N; }
  }
  function kfreq(i) { return (i < N / 2 ? i : i - N); }   // cycles per box

  /* ── Ground-truth "particle" (asymmetric, recognisable) ──────── */
  var MOL = null;
  function molecule() {
    if (MOL) return MOL;
    var m = new Float64Array(N * N);
    // asymmetric arrangement of Gaussian blobs: a lopsided little complex
    var blobs = [[64, 54, 11, 1.0], [52, 70, 8, 0.8], [78, 72, 7, 0.9], [64, 82, 5, 0.6], [86, 58, 5, 0.55]];
    for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
      var v = 0;
      for (var b = 0; b < blobs.length; b++) {
        var dx = ix - blobs[b][0], dy = iy - blobs[b][1], s = blobs[b][2];
        v += blobs[b][3] * Math.exp(-(dx * dx + dy * dy) / (2 * s * s));
      }
      m[iy * N + ix] = v;
    }
    // normalise to zero mean, unit std
    var mean = 0; for (var q = 0; q < N * N; q++) mean += m[q]; mean /= N * N;
    var sd = 0; for (q = 0; q < N * N; q++) { m[q] -= mean; sd += m[q] * m[q]; } sd = Math.sqrt(sd / (N * N));
    for (q = 0; q < N * N; q++) m[q] /= sd;
    MOL = m; return m;
  }
  function gaussField(seed) {
    var r = BF.rng(seed), f = new Float64Array(N * N);
    for (var i = 0; i < N * N; i++) f[i] = r.gauss();
    return f;
  }
  function blur(img, B) {
    if (B <= 0) return img.slice();
    var re = img.slice(), im = new Float64Array(N * N);
    fft2(re, im, false);
    for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
      var kx = kfreq(ix) / (N * PX), ky = kfreq(iy) / (N * PX), k2 = kx * kx + ky * ky;
      var e = Math.exp(-B * k2 / 4), i0 = iy * N + ix;
      re[i0] *= e; im[i0] *= e;
    }
    fft2(re, im, true);
    return re;
  }

  /* ── Canvas rendering (grayscale, robust autoscale) ──────────── */
  function draw(canvas, img, opts) {
    opts = opts || {};
    var dpr = window.devicePixelRatio || 1, W = canvas.clientWidth || 160;
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(W * dpr);
    var g = canvas.getContext("2d"); g.imageSmoothingEnabled = true;
    // percentile scaling
    var srt = Array.prototype.slice.call(img).sort(function (a, b) { return a - b; });
    var lo = opts.lo != null ? opts.lo : srt[Math.floor(srt.length * 0.01)];
    var hi = opts.hi != null ? opts.hi : srt[Math.floor(srt.length * 0.995)];
    var rng = hi - lo || 1;
    var off = document.createElement("canvas"); off.width = N; off.height = N;
    var og = off.getContext("2d"), id = og.createImageData(N, N);
    var invert = opts.invert;
    for (var p = 0; p < N * N; p++) {
      var t = (img[p] - lo) / rng; t = t < 0 ? 0 : t > 1 ? 1 : t;
      var vv = Math.round((invert ? 1 - t : t) * 255);
      id.data[p * 4] = id.data[p * 4 + 1] = id.data[p * 4 + 2] = vv; id.data[p * 4 + 3] = 255;
    }
    og.putImageData(id, 0, 0);
    g.setTransform(1, 0, 0, 1, 0, 0);
    g.drawImage(off, 0, 0, canvas.width, canvas.height);
  }
  function corr(a, b) {
    var n = a.length, sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
    for (var i = 0; i < n; i++) { sa += a[i]; sb += b[i]; saa += a[i] * a[i]; sbb += b[i] * b[i]; sab += a[i] * b[i]; }
    var cov = sab / n - (sa / n) * (sb / n), va = saa / n - (sa / n) * (sa / n), vb = sbb / n - (sb / n) * (sb / n);
    return cov / Math.sqrt(Math.max(va * vb, 1e-30));
  }

  /* ── FSC between two real maps ───────────────────────────────── */
  function fsc(a, b) {
    var ar = a.slice(), ai = new Float64Array(N * N), br = b.slice(), bi = new Float64Array(N * N);
    fft2(ar, ai, false); fft2(br, bi, false);
    var nb = N / 2, num = new Float64Array(nb), d1 = new Float64Array(nb), d2 = new Float64Array(nb);
    for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
      var kx = kfreq(ix), ky = kfreq(iy), r = Math.round(Math.sqrt(kx * kx + ky * ky));
      if (r >= nb) continue;
      var i0 = iy * N + ix;
      num[r] += ar[i0] * br[i0] + ai[i0] * bi[i0];
      d1[r] += ar[i0] * ar[i0] + ai[i0] * ai[i0];
      d2[r] += br[i0] * br[i0] + bi[i0] * bi[i0];
    }
    var out = [];
    for (var s = 1; s < nb; s++) {
      var f = num[s] / Math.sqrt(Math.max(d1[s] * d2[s], 1e-30));
      var freq = s / (N * PX);               // 1/Å
      out.push({ s: s, freq: freq, res: 1 / freq, fsc: f });
    }
    return out;
  }
  function resolutionAt(curve, thr) {
    // smooth lightly, then find the first sustained drop below the threshold
    var f = curve.map(function (d) { return d.fsc; });
    var sm = f.map(function (_, i) { var s = 0, n = 0; for (var j = -1; j <= 1; j++) { var k = i + j; if (k >= 0 && k < f.length) { s += f[k]; n++; } } return s / n; });
    for (var i = 1; i < curve.length; i++) {
      if (sm[i] < thr && sm[i - 1] >= thr) {
        // require it to stay below for a couple of shells (ignore single-shell dips)
        var sustained = true;
        for (var q = i; q < Math.min(i + 3, curve.length); q++) if (sm[q] >= thr) sustained = false;
        if (!sustained) continue;
        var t = (sm[i - 1] - thr) / (sm[i - 1] - sm[i]);
        var freq = curve[i - 1].freq + t * (curve[i].freq - curve[i - 1].freq);
        return 1 / freq;
      }
    }
    return curve[curve.length - 1].res;      // never crosses → best sampled
  }
  /* Build two half-maps in Fourier space: base signal + noise whose
     correlation between halves rises with spatial frequency when not
     gold-standard (the textbook over-fitting picture). */
  function halfMaps(base, sigma, corrHi, seed) {
    var kny = N / 2;
    var br = base.slice(), bi = new Float64Array(N * N); fft2(br, bi, false);
    var rngs = [BF.rng(seed), BF.rng(seed + 101), BF.rng(seed + 202)];
    function wn() { var re = new Float64Array(N * N), im = new Float64Array(N * N), r = rngs.shift(); for (var i = 0; i < N * N; i++) { re[i] = r.gauss(); im[i] = r.gauss(); } return { re: re, im: im }; }
    var n1 = wn(), n2 = wn(), ns = wn();
    var h1r = new Float64Array(N * N), h1i = new Float64Array(N * N), h2r = new Float64Array(N * N), h2i = new Float64Array(N * N);
    for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
      var kx = kfreq(ix), ky = kfreq(iy), kr = Math.sqrt(kx * kx + ky * ky) / kny;
      var c = corrHi > 0 ? Math.min(corrHi * kr * kr, 0.92) : 0;   // shared fraction grows with freq²
      var sa = Math.sqrt(1 - c), sb = Math.sqrt(c), i0 = iy * N + ix, amp = sigma * N;
      h1r[i0] = br[i0] + amp * (sa * n1.re[i0] + sb * ns.re[i0]); h1i[i0] = bi[i0] + amp * (sa * n1.im[i0] + sb * ns.im[i0]);
      h2r[i0] = br[i0] + amp * (sa * n2.re[i0] + sb * ns.re[i0]); h2i[i0] = bi[i0] + amp * (sa * n2.im[i0] + sb * ns.im[i0]);
    }
    fft2(h1r, h1i, true); fft2(h2r, h2i, true);
    return [h1r, h2r];
  }
  function softMask(radius, edge) {
    var m = new Float64Array(N * N), c = N / 2;
    for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
      var d = Math.sqrt((ix - c) * (ix - c) + (iy - c) * (iy - c));
      var v = d <= radius ? 1 : d >= radius + edge ? 0 : 0.5 * (1 + Math.cos(Math.PI * (d - radius) / edge));
      m[iy * N + ix] = v;
    }
    return m;
  }

  /* ── CTF ─────────────────────────────────────────────────────── */
  function wavelengthA(kV) { // relativistic electron wavelength, Å
    var h = 6.626e-34, m = 9.109e-31, e = 1.602e-19, c = 3e8, V = kV * 1e3;
    return h / Math.sqrt(2 * m * e * V * (1 + e * V / (2 * m * c * c))) * 1e10;
  }
  function ctf(k, p) {
    // k in 1/Å; defocus dz in Å (underfocus +), Cs in Å
    var chi = Math.PI * p.lam * k * k * (p.dz - 0.5 * p.Cs * p.lam * p.lam * k * k) + p.phase;
    var w = p.w;
    var c = -(Math.sqrt(1 - w * w) * Math.sin(chi) + w * Math.cos(chi));
    return c * Math.exp(-p.B * k * k / 4);
  }

  /* ── 2D back-projection (orientation module) ─────────────────── */
  function radon(img, angleDeg) {
    // parallel projection onto detector at angle; returns length-N profile
    var th = angleDeg * Math.PI / 180, ct = Math.cos(th), st = Math.sin(th), c = N / 2;
    var prof = new Float64Array(N);
    for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
      var s = (ix - c) * ct + (iy - c) * st + c;
      var s0 = Math.floor(s), f = s - s0, v = img[iy * N + ix];
      if (s0 >= 0 && s0 < N) prof[s0] += v * (1 - f);
      if (s0 + 1 >= 0 && s0 + 1 < N) prof[s0 + 1] += v * f;
    }
    return prof;
  }
  function rampFilter(prof) {
    var re = prof.slice(), im = new Float64Array(N);
    fft1(re, im, false);
    for (var i = 0; i < N; i++) { var f = Math.abs(kfreq(i)) / (N / 2); re[i] *= f; im[i] *= f; }
    fft1(re, im, true);
    for (i = 0; i < N; i++) re[i] /= N;
    return re;
  }
  function backproject(angles, weights, img) {
    var recon = new Float64Array(N * N), c = N / 2, wsum = 0;
    for (var a = 0; a < angles.length; a++) {
      var prof = rampFilter(radon(img, angles[a])), th = angles[a] * Math.PI / 180, ct = Math.cos(th), st = Math.sin(th), wt = weights[a];
      wsum += wt;
      for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
        var s = (ix - c) * ct + (iy - c) * st + c, s0 = Math.round(s);
        if (s0 >= 0 && s0 < N) recon[iy * N + ix] += wt * prof[s0];
      }
    }
    for (var q = 0; q < N * N; q++) recon[q] /= (wsum || 1);
    return recon;
  }

  /* ───────────────────────────── UI helpers ──────────────────── */
  function panelCanvas(label, sub) {
    var cv = h("canvas", { class: "em-canvas", role: "img", "aria-label": label });
    var fig = h("figure", { class: "em-fig" }, [h("figcaption", null, [h("strong", { text: label }), sub ? h("span", { text: sub }) : null]), cv]);
    return { fig: fig, canvas: cv };
  }

  /* ============================================================= A */
  function moduleAverage(root) {
    var st = { logN: 2, snr: 0.3, mode: "signal", seed: 1 };
    var T = molecule();
    var controls = h("div", { class: "panel" });
    var truth = panelCanvas("Ground truth", "the real particle");
    var one = panelCanvas("One noisy particle", "what the microscope sees");
    var avg = panelCanvas("Average of N", "");
    var readout = h("div", { class: "stat-row" });
    var grid = h("div", { class: "em-grid3" }, [truth.fig, one.fig, avg.fig]);
    var note = h("div", { class: "scenario-note" });

    function render() {
      var Nn = Math.round(Math.pow(10, st.logN));
      var noise1 = gaussField(st.seed * 13 + 1);
      var avgNoise = gaussField(st.seed * 13 + 2);
      var amp = st.snr;
      var signalOn = st.mode === "signal";
      // one particle
      var p1 = new Float64Array(N * N);
      for (var i = 0; i < N * N; i++) p1[i] = (signalOn ? amp * T[i] : 0) + noise1[i];
      // average: signal + noise/sqrt(N); bias mode: a persistent ghost of the template
      var biasAmp = signalOn ? 0 : 0.22;
      var a = new Float64Array(N * N);
      for (i = 0; i < N * N; i++) a[i] = (signalOn ? amp * T[i] : biasAmp * T[i]) + avgNoise[i] / Math.sqrt(Nn);
      draw(truth.canvas, T, { invert: true });
      draw(one.canvas, p1, { invert: true });
      draw(avg.canvas, a, { invert: true });
      var cc = corr(a, T);
      readout.innerHTML = "";
      [["Particles", Nn >= 1000 ? (Nn / 1000) + "k" : String(Nn), "averaged"],
        ["Correlation to truth", BF.sig(cc, 2), signalOn ? "rises with N" : "from template bias"],
        ["Per-particle SNR", BF.sig(amp, 2), "signal / noise"]].forEach(function (s) {
        readout.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
      });
      note.innerHTML = signalOn
        ? "<strong>Signal from noise.</strong> One particle is almost pure noise. Averaging N aligned copies scales the noise down by √N while the signal stays, so the particle emerges. This is why a map needs tens of thousands of particles: at a per-particle SNR of " + BF.sig(amp, 2) + " you need roughly 1/SNR² ≈ " + Math.round(1 / (amp * amp)) + " just to see it, and far more for high resolution."
        : "<strong>Template bias — \u201cEinstein from noise\u201d.</strong> There is no real signal here, only noise aligned to the reference template before averaging. A ghost of the template appears anyway, and crucially it does <em>not</em> wash out as N grows: unlike real signal, bias is reinforced by the alignment. This is why a biased or over-detailed starting model, and validation without independent half-sets, can invent features that were never there.";
    }
    function add(el) { controls.appendChild(el); }
    controls.appendChild(h("h3", { text: "Averaging" }));
    add(BF.slider({ label: "Number of particles", min: 0, max: 5, step: 0.05, get: function () { return st.logN; }, set: function (v) { st.logN = v; }, fmt: function (v) { var n = Math.round(Math.pow(10, v)); return n >= 1000 ? (n / 1000).toFixed(n < 10000 ? 1 : 0) + "k" : String(n); }, onChange: render, hint: "Log scale, 1 to 100,000." }));
    add(BF.slider({ label: "Per-particle SNR", min: 0.05, max: 1.5, step: 0.05, get: function () { return st.snr; }, set: function (v) { st.snr = v; }, fmt: function (v) { return v.toFixed(2); }, onChange: render }));
    var modeSel = h("select", { "aria-label": "Mode" }, [h("option", { value: "signal", text: "Real signal present" }), h("option", { value: "bias", text: "Align pure noise to template (bias demo)" })]);
    modeSel.addEventListener("change", function () { st.mode = modeSel.value; render(); });
    controls.appendChild(h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "What is being averaged" })]), modeSel]));
    controls.appendChild(h("div", { class: "btn-row" }, [h("button", { class: "btn ghost", type: "button", text: "New noise", onclick: function () { st.seed++; render(); } })]));

    root.appendChild(note);
    root.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]), h("div", { class: "panel" }, [readout, grid])]));
    render();
    document.addEventListener("bf-theme", render);
  }

  /* ============================================================= B */
  function moduleFSC(root) {
    var st = { logN: 3.5, B: 60, mask: 46, gold: true, seed: 1 };
    var controls = h("div", { class: "panel" });
    var mapFig = panelCanvas("Reconstruction", "half-map sum");
    var statRow = h("div", { class: "stat-row" });
    var plotEl = h("div");
    var plot = new BF.Plot(plotEl, { height: 280 });
    var qcEl = h("div");
    var note = h("div", { class: "scenario-note" });

    function render() {
      var T = molecule();
      var base = blur(T, st.B);
      var Nn = Math.pow(10, st.logN);
      var sigma = 0.9 / Math.sqrt(Nn / 2);   // per-half noise ~ 1/sqrt(particles per half)
      var hm = halfMaps(base, sigma, st.gold ? 0 : 1.1, st.seed * 7 + 1);
      var h1 = hm[0], h2 = hm[1];
      var mask = softMask(st.mask, 6);
      var m1 = new Float64Array(N * N), m2 = new Float64Array(N * N), sum = new Float64Array(N * N);
      for (var i = 0; i < N * N; i++) { m1[i] = h1[i] * mask[i]; m2[i] = h2[i] * mask[i]; sum[i] = m1[i] + m2[i]; }
      draw(mapFig.canvas, sum, { invert: true });
      var curve = fsc(m1, m2);
      var res143 = resolutionAt(curve, 0.143);
      var tight = st.mask < 34;
      statRow.innerHTML = "";
      [["Resolution (FSC 0.143)", BF.sig(res143, 3) + " Å", st.gold ? "gold-standard" : "not split"],
        ["Particles", Nn >= 1000 ? (Nn / 1000).toFixed(0) + "k" : String(Math.round(Nn)), "half = " + (Nn / 2 >= 1000 ? (Nn / 2000).toFixed(0) + "k" : Math.round(Nn / 2))],
        ["Mask", tight ? "tight" : "generous", "radius " + st.mask + " px"]].forEach(function (s) {
        statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
      });
      plot.set({
        xLabel: "Spatial frequency (1/Å)", yLabel: "FSC", yDomain: [-0.15, 1.02],
        series: [{ kind: "line", data: curve.map(function (d) { return [d.freq, d.fsc]; }), color: "--viz-1", width: 2, label: "FSC", hover: true }],
        hbands: [], vlines: [{ x: 1 / res143, color: "--viz-2", label: BF.sig(res143, 3) + " Å" }],
        hlines: true,
        tipX: function (x) { return BF.sig(1 / x, 3) + " Å"; }, tipY: function (y) { return BF.sig(y, 2); }
      });
      // manual threshold lines via extra series
      plot.set({
        xLabel: "Spatial frequency (1/Å)", yLabel: "FSC", yDomain: [-0.15, 1.02], forceLegend: true,
        series: [
          { kind: "line", data: curve.map(function (d) { return [d.freq, 0.143]; }), color: "--viz-axis", width: 1, dash: "4 3", label: "0.143", hover: false, legend: false },
          { kind: "line", data: curve.map(function (d) { return [d.freq, d.fsc]; }), color: "--viz-1", width: 2, label: "FSC" }
        ],
        vlines: [{ x: 1 / res143, color: "--viz-2", label: BF.sig(res143, 3) + " Å" }],
        tipX: function (x) { return BF.sig(1 / x, 3) + " Å"; }, tipY: function (y) { return BF.sig(y, 2); }
      });
      var items = [];
      items.push({ level: st.gold ? "good" : "critical", label: st.gold ? "Gold-standard: half-maps are independent" : "Half-maps not independent — resolution inflated",
        tag: st.gold ? "no shared noise" : "60% shared noise", detail: st.gold ? "The two halves are refined separately, so their noise is uncorrelated and the FSC falls to zero once only noise is left. The 0.143 crossing is a fair resolution estimate." : "When the two halves share a reference (or you refine against the full data), their noise correlates and the FSC stays high into the noise region, reporting a resolution far better than real. This over-fitting is exactly what the gold-standard split prevents." });
      items.push({ level: tight ? "warning" : "good", label: tight ? "Mask may be too tight" : "Mask is reasonable",
        tag: "radius " + st.mask + " px", detail: tight ? "A tight mask applied to both half-maps correlates them at the edges and pushes the FSC up at high frequency, flattering the resolution. Real pipelines correct this by phase-randomisation (high-resolution noise substitution). Loosen the mask to see the FSC drop back." : "The mask keeps solvent noise out without hugging the density so tightly that it correlates the halves." });
      items.push({ level: "info", label: "Resolution improves with particle number", tag: "~1/√N", detail: "More particles lower the noise, so the FSC crosses 0.143 at higher frequency. The gain scales roughly as the square root of the particle count (the Rosenthal–Henderson B-factor plot), with diminishing returns." });
      BF.renderQC(qcEl, items);
      note.innerHTML = "<strong>Fourier Shell Correlation.</strong> Split the particles into two independent halves, reconstruct each, and correlate them shell by shell in Fourier space. Where they still agree, there is signal; where they diverge, only noise. The resolution is quoted where the curve crosses <strong>0.143</strong>.";
    }
    function add(el) { controls.appendChild(el); }
    controls.appendChild(h("h3", { text: "Resolution" }));
    add(BF.slider({ label: "Number of particles", min: 2, max: 5.5, step: 0.05, get: function () { return st.logN; }, set: function (v) { st.logN = v; }, fmt: function (v) { var n = Math.pow(10, v); return n >= 1000 ? (n / 1000).toFixed(0) + "k" : String(Math.round(n)); }, onChange: render }));
    add(BF.slider({ label: "Map blur (B-factor)", min: 0, max: 300, step: 10, get: function () { return st.B; }, set: function (v) { st.B = v; }, fmt: function (v) { return Math.round(v) + " Å²"; }, onChange: render, hint: "More blur removes high-resolution signal." }));
    add(BF.slider({ label: "Mask radius", min: 22, max: 60, step: 2, get: function () { return st.mask; }, set: function (v) { st.mask = v; }, fmt: function (v) { return Math.round(v) + " px"; }, onChange: render }));
    add(BF.checkbox({ label: "Gold-standard (independent halves)", get: function () { return st.gold; }, set: function (v) { st.gold = v; }, onChange: render }));
    controls.appendChild(h("div", { class: "btn-row" }, [h("button", { class: "btn ghost", type: "button", text: "New noise", onclick: function () { st.seed++; render(); } })]));
    root.appendChild(note);
    root.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]),
      h("div", null, [h("div", { class: "panel" }, [statRow, h("div", { class: "two-plots" }, [plotEl, mapFig.fig])]), h("div", { class: "panel" }, [h("h3", { text: "What the curve says" }), qcEl])])]));
    render();
    document.addEventListener("bf-theme", render);
  }

  /* ============================================================= C */
  function moduleCTF(root) {
    var st = { dz: 1.5, Cs: 2.7, w: 0.07, B: 80, kV: 300, phase: 0 };
    var controls = h("div", { class: "panel" });
    var plotEl = h("div"); var plot = new BF.Plot(plotEl, { height: 230 });
    var thon = panelCanvas("Thon rings", "power spectrum |CTF·E|²");
    var affected = panelCanvas("CTF-affected image", "");
    var corrected = panelCanvas("After phase-flip", "");
    var note = h("div", { class: "scenario-note" });
    var statRow = h("div", { class: "stat-row" });

    function params() { return { lam: wavelengthA(st.kV), dz: st.dz * 1e4, Cs: st.Cs * 1e7, w: st.w, B: st.B, phase: st.phase }; }
    function render() {
      var p = params();
      var kmax = 1 / (2 * PX);
      var curve = [];
      for (var s = 0; s <= 200; s++) { var k = (s / 200) * kmax; curve.push([k, ctf(k, p)]); }
      plot.set({ xLabel: "Spatial frequency (1/Å)", yLabel: "CTF", yDomain: [-1.05, 1.05],
        series: [{ kind: "line", data: curve, color: "--viz-1", width: 1.8, label: "CTF·envelope", hover: true }],
        tipX: function (x) { return BF.sig(x, 3) + " 1/Å (" + BF.sig(1 / x, 3) + " Å)"; }, tipY: function (y) { return BF.sig(y, 2); } });
      // Thon rings
      var ring = new Float64Array(N * N), c = N / 2;
      for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
        var kx = (ix - c) / (N * PX), ky = (iy - c) / (N * PX), k = Math.sqrt(kx * kx + ky * ky);
        var v = ctf(k, p); ring[iy * N + ix] = v * v;
      }
      draw(thon.canvas, ring, { lo: 0, invert: false });
      // image effect
      var T = molecule(), re = T.slice(), im = new Float64Array(N * N);
      fft2(re, im, false);
      var reC = re.slice(), imC = im.slice();
      for (iy = 0; iy < N; iy++) for (ix = 0; ix < N; ix++) {
        var fx = kfreq(ix) / (N * PX), fy = kfreq(iy) / (N * PX), kk = Math.sqrt(fx * fx + fy * fy);
        var cc = ctf(kk, p), i0 = iy * N + ix;
        re[i0] *= cc; im[i0] *= cc;                        // CTF applied
        var sgn = cc < 0 ? -1 : 1; reC[i0] *= Math.abs(cc) * sgn * sgn; imC[i0] *= 1; // placeholder
      }
      var aff = re.slice(), affI = im.slice(); fft2(aff, affI, true);
      draw(affected.canvas, aff, { invert: true });
      // phase-flip: multiply affected spectrum by sign(CTF) to restore phases
      var pf = aff.slice(), pfI = new Float64Array(N * N); fft2(pf, pfI, false);
      for (iy = 0; iy < N; iy++) for (ix = 0; ix < N; ix++) {
        var gx = kfreq(ix) / (N * PX), gy = kfreq(iy) / (N * PX), kg = Math.sqrt(gx * gx + gy * gy);
        var sg = ctf(kg, p) < 0 ? -1 : 1, j0 = iy * N + ix; pf[j0] *= sg; pfI[j0] *= sg;
      }
      fft2(pf, pfI, true); draw(corrected.canvas, pf, { invert: true });
      // first zero
      var firstZero = null;
      for (s = 1; s < curve.length; s++) if (curve[s - 1][1] * curve[s][1] < 0) { firstZero = curve[s][0]; break; }
      statRow.innerHTML = "";
      [["Defocus", st.dz.toFixed(2) + " µm", "underfocus"],
        ["First CTF zero", firstZero ? BF.sig(1 / firstZero, 3) + " Å" : "—", "info lost here"],
        ["Electron λ", BF.sig(p.lam, 3) + " Å", st.kV + " kV"]].forEach(function (x) {
        statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: x[0] }), h("div", { class: "v", text: x[1] }), h("div", { class: "s", text: x[2] })]));
      });
      note.innerHTML = "<strong>The contrast transfer function.</strong> A microscope does not image density faithfully: defocus and spherical aberration make the transfer oscillate with spatial frequency, flipping contrast at each zero crossing. The power spectrum shows these zeros as <em>Thon rings</em>. At each zero no information is transferred, which is why data are collected across a <strong>range of defocus</strong> so the gaps fall at different frequencies. Correction (here, phase-flipping) restores the sign but not the lost zeros.";
    }
    function add(el) { controls.appendChild(el); }
    controls.appendChild(h("h3", { text: "Imaging" }));
    add(BF.slider({ label: "Defocus", min: 0.2, max: 4, step: 0.1, get: function () { return st.dz; }, set: function (v) { st.dz = v; }, fmt: function (v) { return v.toFixed(1) + " µm"; }, onChange: render, hint: "More defocus = more low-res contrast, closer-spaced rings." }));
    add(BF.slider({ label: "Spherical aberration Cs", min: 0, max: 4.8, step: 0.1, get: function () { return st.Cs; }, set: function (v) { st.Cs = v; }, fmt: function (v) { return v.toFixed(1) + " mm"; }, onChange: render }));
    add(BF.slider({ label: "Amplitude contrast", min: 0, max: 0.2, step: 0.01, get: function () { return st.w; }, set: function (v) { st.w = v; }, fmt: function (v) { return Math.round(v * 100) + "%"; }, onChange: render }));
    add(BF.slider({ label: "Envelope B-factor", min: 0, max: 300, step: 10, get: function () { return st.B; }, set: function (v) { st.B = v; }, fmt: function (v) { return Math.round(v) + " Å²"; }, onChange: render, hint: "Damps high frequencies (beam coherence, drift)." }));
    var kvSel = h("select", { "aria-label": "Voltage" }, [h("option", { value: "300", text: "300 kV" }), h("option", { value: "200", text: "200 kV" }), h("option", { value: "100", text: "100 kV" })]);
    kvSel.value = "300"; kvSel.addEventListener("change", function () { st.kV = +kvSel.value; render(); });
    controls.appendChild(h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Accelerating voltage" })]), kvSel]));
    add(BF.checkbox({ label: "Volta phase plate (+90°)", get: function () { return st.phase > 0; }, set: function (v) { st.phase = v ? Math.PI / 2 : 0; }, onChange: render }));
    root.appendChild(note);
    root.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]),
      h("div", null, [h("div", { class: "panel" }, [statRow, plotEl]), h("div", { class: "panel" }, [h("div", { class: "em-grid3" }, [thon.fig, affected.fig, corrected.fig])])])]));
    render();
    document.addEventListener("bf-theme", render);
  }

  /* ============================================================= D */
  function moduleOrient(root) {
    var st = { pref: 0, tilt: false, seed: 1 };
    var controls = h("div", { class: "panel" });
    var phantom = panelCanvas("Target", "the real particle");
    var recon = panelCanvas("Reconstruction", "from the collected views");
    var cover = panelCanvas("Fourier coverage", "sampled directions");
    var note = h("div", { class: "scenario-note" });
    var statRow = h("div", { class: "stat-row" });

    function angleSet() {
      // 72 candidate angles 0..180; weight by a von-Mises-like concentration around 0° (+180)
      var angles = [], weights = [], r = BF.rng(st.seed * 5 + 1);
      for (var a = 0; a < 180; a += 5) {
        var rad = a * Math.PI / 180;
        var w = Math.exp(st.pref * Math.cos(2 * rad));    // preferred near 0/180
        if (st.tilt) w += 0.5 * Math.exp(st.pref * Math.cos(2 * (rad - Math.PI / 4))); // tilt adds a second cluster
        angles.push(a); weights.push(w);
      }
      return { angles: angles, weights: weights };
    }
    function render() {
      var T = molecule();
      var set = angleSet();
      var recoM = backproject(set.angles, set.weights, T);
      draw(phantom.canvas, T, { invert: true });
      draw(recon.canvas, recoM, { invert: true });
      // Fourier coverage: polar density of sampled directions
      var cov = new Float64Array(N * N), c = N / 2;
      for (var a = 0; a < set.angles.length; a++) {
        var th = set.angles[a] * Math.PI / 180, ct = Math.cos(th), sta = Math.sin(th), wt = set.weights[a];
        for (var t = -N / 2; t < N / 2; t++) {
          var x = Math.round(c + t * ct), y = Math.round(c + t * sta);
          if (x >= 0 && x < N && y >= 0 && y < N) cov[y * N + x] += wt;
          var x2 = Math.round(c - t * ct), y2 = Math.round(c - t * sta);
          if (x2 >= 0 && x2 < N && y2 >= 0 && y2 < N) cov[y2 * N + x2] += wt;
        }
      }
      var covB = blur(cov, 20);
      draw(cover.canvas, covB, { invert: false });
      var cc = corr(recoM, T);
      // anisotropy: ratio of coverage along vs perpendicular to preferred axis
      var along = 0, perp = 0;
      set.angles.forEach(function (ang, i) { var w = set.weights[i]; if (Math.abs(((ang + 90) % 180)) < 25 || Math.abs(((ang + 90) % 180) - 180) < 25) perp += w; if (ang < 25 || ang > 155) along += w; });
      var aniso = Math.max(along, perp) / Math.max(Math.min(along, perp), 1e-6);
      statRow.innerHTML = "";
      [["Reconstruction fidelity", BF.sig(cc, 2), "correlation to truth"],
        ["Orientation bias", st.pref < 0.3 ? "near-uniform" : st.pref < 1.5 ? "moderate" : "strong", "preference strength"],
        ["Anisotropy", BF.sig(aniso, 2) + "×", "best / worst direction"]].forEach(function (s) {
        statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
      });
      note.innerHTML = "<strong>Orientations build the map.</strong> Each particle view is a projection, and by the central-slice theorem it fills one direction of Fourier space. Collect views from all angles and the space is filled evenly; let the particles adopt a <strong>preferred orientation</strong> (as they do at the air–water interface) and whole directions go unsampled, so the reconstruction smears along them. Tilting the stage, or additives that randomise orientation, fill the gaps.";
    }
    function add(el) { controls.appendChild(el); }
    controls.appendChild(h("h3", { text: "Orientation distribution" }));
    add(BF.slider({ label: "Preferred-orientation strength", min: 0, max: 3, step: 0.1, get: function () { return st.pref; }, set: function (v) { st.pref = v; }, fmt: function (v) { return v < 0.3 ? "uniform" : v.toFixed(1); }, onChange: render, hint: "0 = even coverage; high = particles stuck in one view." }));
    add(BF.checkbox({ label: "Collect a tilted data set too", get: function () { return st.tilt; }, set: function (v) { st.tilt = v; }, onChange: render }));
    root.appendChild(note);
    root.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]), h("div", { class: "panel" }, [statRow, h("div", { class: "em-grid3" }, [phantom.fig, recon.fig, cover.fig])])]));
    render();
    document.addEventListener("bf-theme", render);
  }

  /* ── Mount with tabs ─────────────────────────────────────────── */
  var MODULES = [
    { id: "average", name: "Averaging & noise", fn: moduleAverage },
    { id: "resolution", name: "FSC & resolution", fn: moduleFSC },
    { id: "ctf", name: "CTF & Thon rings", fn: moduleCTF },
    { id: "orientation", name: "Orientation", fn: moduleOrient }
  ];
  function mount(root, opts) {
    opts = opts || {};
    molecule();
    root.innerHTML = ""; root.classList.add("tool");
    var tabs = h("div", { class: "tool-tabs", role: "tablist" });
    var body = h("div");
    var built = {};
    function select(id) {
      MODULES.forEach(function (m) { tabs.querySelector('[data-id="' + m.id + '"]').setAttribute("aria-selected", String(m.id === id)); });
      body.innerHTML = "";
      var pane = h("div");
      body.appendChild(pane);
      MODULES.filter(function (m) { return m.id === id; })[0].fn(pane);
    }
    MODULES.forEach(function (m) {
      var b = h("button", { type: "button", role: "tab", "data-id": m.id, "aria-selected": "false", text: m.name });
      b.addEventListener("click", function () { select(m.id); });
      tabs.appendChild(b);
    });
    root.appendChild(tabs);
    root.appendChild(body);
    root.appendChild(h("p", { class: "muted", style: "margin-top:1rem", html: "Teaching models in 2D: averaging, Fourier shell correlation, the contrast transfer function, and tomographic back-projection. The real pipeline is 3D, but the ideas — √N noise averaging, the 0.143 criterion, Thon rings, and the central-slice theorem — are the same. Not a substitute for RELION, cryoSPARC or CTF estimation software." }));
    var want = (opts.module && MODULES.some(function (m) { return m.id === opts.module; })) ? opts.module : "average";
    select(want);
  }

  BF.CryoEM = { mount: mount, fsc: fsc, ctf: ctf, molecule: molecule, backproject: backproject, radon: radon, wavelengthA: wavelengthA, resolutionAt: resolutionAt, corr: corr };
})();
