/* BioFit · Fragment density lab (PanDDA)
   A 2D model of a crystallographic fragment soak. The crystal is a mixture
   of the unbound ground state (pocket waters, side chain "in") and the bound
   state (fragment, side chain "out") at a chosen occupancy. Electron density
   is computed by Fourier synthesis to a chosen resolution, with noise.
   Three maps are compared:
     • conventional map: the observed, mixed density;
     • Z-map: observed minus a ground-state mean learned from N apo datasets,
       in units of the expected variation;
     • event map: (ρobs − BDC·ρground) / (1 − BDC), with BDC estimated as in
       PanDDA (maximising the global-minus-local correlation to the ground state).
   Mount with BF.PanDDA.mount(el, {scenario: "typical"}). */
(function () {
  "use strict";
  var BF = window.BF, h = BF.h;
  var N = 128, PIX = 0.25, BOX = N * PIX;     // 32 Å periodic box, 0.25 Å pixels
  var CX = BOX / 2, CY = BOX / 2;             // pocket centre
  var VIEW = 17;                              // displayed window (Å)
  var DMIN = 0.9;                             // best resolution offered (Å)

  /* ── FFT (radix-2, in place) ─────────────────────────────────── */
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
          re[b] = re[a] - xr; im[b] = im[a] - xi;
          re[a] += xr; im[a] += xi;
          var ncr = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = ncr;
        }
      }
    }
  }
  var rowR = new Float64Array(N), rowI = new Float64Array(N);
  function fft2(re, im, inv) {
    var x, y;
    for (y = 0; y < N; y++) {
      for (x = 0; x < N; x++) { rowR[x] = re[y * N + x]; rowI[x] = im[y * N + x]; }
      fft1(rowR, rowI, inv);
      for (x = 0; x < N; x++) { re[y * N + x] = rowR[x]; im[y * N + x] = rowI[x]; }
    }
    for (x = 0; x < N; x++) {
      for (y = 0; y < N; y++) { rowR[y] = re[y * N + x]; rowI[y] = im[y * N + x]; }
      fft1(rowR, rowI, inv);
      for (y = 0; y < N; y++) { re[y * N + x] = rowR[y]; im[y * N + x] = rowI[y]; }
    }
    if (inv) for (var i = 0; i < N * N; i++) { re[i] /= N * N; im[i] /= N * N; }
  }
  function freq(i) { return (i < N / 2 ? i : i - N) / BOX; }

  /* ── 2D model of a binding pocket ────────────────────────────── */
  function buildModel() {
    var rnd = BF.rng(20240917);
    var protein = [], bonds = [];
    function far(x, y, list, d) {
      for (var i = 0; i < list.length; i++) {
        var dx = list[i].x - x, dy = list[i].y - y;
        dx -= BOX * Math.round(dx / BOX); dy -= BOX * Math.round(dy / BOX);
        if (dx * dx + dy * dy < d * d) return false;
      }
      return true;
    }
    // fragment: 4-chlorobenzamide, ring centred slightly off the pocket centre
    var fx = CX + 0.3, fy = CY - 0.2, frag = [], fragBonds = [], k, i;
    for (k = 0; k < 6; k++) {
      var an = Math.PI / 6 + k * Math.PI / 3;
      frag.push({ x: fx + 1.39 * Math.cos(an), y: fy + 1.39 * Math.sin(an), Z: 6, B: 20 });
      fragBonds.push([k, (k + 1) % 6]);
    }
    function ext(fromIdx, dist, angleDeg, Z) {
      var p = frag[fromIdx], ang = angleDeg * Math.PI / 180;
      frag.push({ x: p.x + dist * Math.cos(ang), y: p.y + dist * Math.sin(ang), Z: Z, B: 22 });
      fragBonds.push([fromIdx, frag.length - 1]);
      return frag.length - 1;
    }
    // ring atom 0 is at 30°, atom 3 at 210°
    var cAm = ext(0, 1.50, 30, 6);
    ext(cAm, 1.24, 90, 8);    // carbonyl O
    ext(cAm, 1.33, -30, 7);   // amide N
    ext(3, 1.74, 210, 17);    // para chlorine

    function minDist(atoms, list) {
      var m = 1e9;
      atoms.forEach(function (p) { list.forEach(function (q) { m = Math.min(m, Math.hypot(p.x - q.x, p.y - q.y)); }); });
      return m;
    }

    // β-sheet-like strands (4.8 Å apart), cleared around the site
    for (var s = 0; s < 7; s++) {
      var y0 = 1.6 + s * 4.8, phase = rnd.uniform() * 6.28, prev = -1;
      for (var x = 0.3; x < BOX - 0.5; x += 1.45) {
        var y = y0 + 0.35 * Math.sin(x * 0.9 + phase);
        if (!far(x, y, frag, 3.6)) { prev = -1; continue; }
        var Z = (Math.round(x / 1.45) % 3 === 1) ? 7 : 6;
        protein.push({ x: x, y: y, Z: Z, B: 16 });
        if (prev >= 0) bonds.push([prev, protein.length - 1]);
        prev = protein.length - 1;
      }
    }
    var nBackbone = protein.length;

    // A flexible side chain on the pocket rim, placed before the others so it
    // has room: in the ground state it reaches into the site (in the fragment's
    // way), in the bound state it swings out of it.
    function chain(A, angDeg) {
      var out = [], px = A.x, py = A.y, ang = angDeg * Math.PI / 180;
      for (var q = 0; q < 3; q++) {
        px += 1.5 * Math.cos(ang + (q % 2 ? 0.35 : -0.35));
        py += 1.5 * Math.sin(ang + (q % 2 ? 0.35 : -0.35));
        out.push({ x: px, y: py, Z: q === 2 ? 8 : 6, B: 26 });
      }
      return out;
    }
    var best = null;
    for (i = 0; i < nBackbone; i++) {
      var A = protein[i], dc = Math.hypot(A.x - CX, A.y - CY);
      if (dc < 4.0 || dc > 8.0) continue;
      var dirIn = Math.atan2(CY - A.y, CX - A.x) * 180 / Math.PI;
      var others = protein.filter(function (p, j) { return j !== i; });
      for (var dg = -60; dg <= 60; dg += 5) {
        var g = chain(A, dirIn + dg);
        if (minDist(g, others) < 2.4) continue;
        var clash = minDist(g, frag);
        if (clash > 2.3 || clash < 1.2) continue;            // in the fragment's way, not on top of it
        for (var db = 60; db <= 180; db += 5) {
          [1, -1].forEach(function (sign) {
            var b = chain(A, dirIn + dg + sign * db);
            var dB = minDist(b, others), dF = minDist(b, frag), dG = minDist(b, g);
            if (dB < 2.4 || dF < 3.0 || dG < 1.0) return;
            var score = Math.min(dB, 3.2) + Math.min(dF, 4) - Math.abs(dc - 5.5) * 0.3;
            if (!best || score > best.score) best = { score: score, anchor: i, sideG: g, sideB: b };
          });
        }
      }
    }
    var sideG = best ? best.sideG : [], sideB = best ? best.sideB : [];
    // Pocket waters (ground state only). Each sits close enough to a fragment
    // atom to be displaced by it (1.9–2.4 Å) but not on top of one, so the two
    // states' densities do not coincide.
    var pocketWaters = [];
    for (var tries = 0; tries < 4000 && pocketWaters.length < 3; tries++) {
      var wx = fx + (rnd.uniform() - 0.5) * 9, wy = fy + (rnd.uniform() - 0.5) * 9;
      var w = { x: wx, y: wy, Z: 8, B: 24 }, dF = minDist([w], frag);
      if (dF < 1.9 || dF > 2.4 || (pocketWaters.length && minDist([w], pocketWaters) < 2.8)) continue;
      if (minDist([w], protein) < 2.7 || (sideG.length && minDist([w], sideG.concat(sideB)) < 2.6)) continue;
      pocketWaters.push(w);
    }
    var site = frag.concat(pocketWaters);

    // regular side chains: short branches alternating up/down, kept clear of the site
    // and of both conformers of the flexible side chain
    var keepClear = site.concat(sideG, sideB);
    for (i = 0; i < nBackbone; i += 2) {
      if (best && i === best.anchor) continue;
      var a = protein[i], dir = (i / 2) % 2 === 0 ? 1 : -1, last = i;
      var len = 1 + Math.floor(rnd.uniform() * 2.2);
      for (k = 1; k <= len; k++) {
        var nx = a.x + 0.6 * (rnd.uniform() - 0.5), ny = a.y + dir * 1.45 * k;
        var others2 = protein.filter(function (p, j) { return j !== last; });
        if (!far(nx, ny, keepClear, 3.0) || !far(nx, ny, others2, 2.4)) break;
        protein.push({ x: nx, y: ny, Z: k === len && rnd.uniform() < 0.4 ? 8 : 6, B: 20 });
        bonds.push([last, protein.length - 1]);
        last = protein.length - 1;
      }
    }
    return { protein: protein, bonds: bonds, waters: [], pocketWaters: pocketWaters, frag: frag, fragBonds: fragBonds,
      sideG: sideG, sideB: sideB, anchor: best ? best.anchor : 0 };
  }

  /* Structure factors F(k) = Σ Z·exp(−2π²s²k²)·exp(−2πi k·r), s² = B/8π² + 0.05,
     computed directly for all k inside the best resolution offered. */
    function structureFactors(atoms) {
    var re = new Float64Array(N * N), im = new Float64Array(N * N);
    var kmax2 = 1 / (DMIN * DMIN);
    for (var iy = 0; iy < N; iy++) {
      var ky = freq(iy);
      for (var ix = 0; ix < N; ix++) {
        var kx = freq(ix), k2 = kx * kx + ky * ky;
        if (k2 > kmax2) continue;
        var sr = 0, si = 0;
        for (var a = 0; a < atoms.length; a++) {
          var at = atoms[a], s2 = at.B / (8 * Math.PI * Math.PI) + 0.05;
          var amp = at.Z * Math.exp(-2 * Math.PI * Math.PI * s2 * k2);
          var ph = -2 * Math.PI * (kx * at.x + ky * at.y);
          sr += amp * Math.cos(ph); si += amp * Math.sin(ph);
        }
        re[iy * N + ix] = sr; im[iy * N + ix] = si;
      }
    }
    return { re: re, im: im };
  }
  /* Band-limited Gaussian noise generated directly in Fourier space (Hermitian
     symmetric, so the map is real), scaled like `a × FFT(white noise)`. */
  function bandNoise(seed, inMask, a) {
    var r = BF.rng(seed), re = new Float64Array(N * N), im = new Float64Array(N * N);
    for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
      var i = iy * N + ix;
      if (!inMask[i]) continue;
      var jx = (N - ix) % N, jy = (N - iy) % N, j = jy * N + jx;
      if (j < i) continue;                       // set each ±k pair once
      if (j === i) { re[i] = a * N * r.gauss(); continue; }
      var g1 = r.gauss(), g2 = r.gauss(), s = a * N / Math.SQRT2;
      re[i] = s * g1; im[i] = s * g2;
      re[j] = s * g1; im[j] = -s * g2;
    }
    fft2(re, im, true);
    return re;
  }
  function whiteNoiseF(seed) {
    var r = BF.rng(seed), re = new Float64Array(N * N), im = new Float64Array(N * N);
    for (var i = 0; i < N * N; i++) re[i] = r.gauss();
    fft2(re, im, false);
    return { re: re, im: im };
  }

  var MODEL = null, F = null, NOISE = {};
  function init() {
    if (MODEL) return;
    MODEL = buildModel();
    var m = MODEL;
    var common = m.protein.concat(m.waters);
    F = {
      common: structureFactors(common),
      gx: structureFactors(m.pocketWaters.concat(m.sideG)),
      bx: structureFactors(m.frag.concat(m.sideB)),
      frag: structureFactors(m.frag)
    };
  }
  function noiseF(seed) {
    if (!NOISE[seed]) {
      var keys = Object.keys(NOISE);
      if (keys.length > 6) delete NOISE[keys[0]];
      NOISE[seed] = whiteNoiseF(seed);
    }
    return NOISE[seed];
  }

  /* ── Maps ────────────────────────────────────────────────────── */
  function stats(a, idx) {
    var s = 0, s2 = 0, n = idx ? idx.length : a.length;
    for (var i = 0; i < n; i++) { var v = a[idx ? idx[i] : i]; s += v; s2 += v * v; }
    var m = s / n;
    return { mean: m, sd: Math.sqrt(Math.max(s2 / n - m * m, 1e-30)) };
  }
  function corr(a, b, idx) {
    var n = idx.length, sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
    for (var i = 0; i < n; i++) {
      var j = idx[i], x = a[j], y = b[j];
      sa += x; sb += y; saa += x * x; sbb += y * y; sab += x * y;
    }
    var cov = sab / n - (sa / n) * (sb / n);
    var va = saa / n - (sa / n) * (sa / n), vb = sbb / n - (sb / n) * (sb / n);
    return cov / Math.sqrt(Math.max(va * vb, 1e-30));
  }
  function sample(map, x, y) {
    // bilinear, periodic, in Å
    var gx = x / PIX, gy = y / PIX, x0 = Math.floor(gx), y0 = Math.floor(gy), tx = gx - x0, ty = gy - y0;
    function v(i, j) { return map[((j % N + N) % N) * N + ((i % N + N) % N)]; }
    return (1 - tx) * (1 - ty) * v(x0, y0) + tx * (1 - ty) * v(x0 + 1, y0) + (1 - tx) * ty * v(x0, y0 + 1) + tx * ty * v(x0 + 1, y0 + 1);
  }
  function within(points, r) {
    var idx = [], r2 = r * r;
    for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
      var x = ix * PIX, y = iy * PIX;
      for (var p = 0; p < points.length; p++) {
        var dx = points[p].x - x, dy = points[p].y - y;
        if (dx * dx + dy * dy <= r2) { idx.push(iy * N + ix); break; }
      }
    }
    return idx;
  }

  function compute(st) {
    init();
    var kmax2 = 1 / (st.res * st.res);
    var o = st.occ, nds = st.nds;
    var W1 = noiseF(st.seed * 2 + 1), W2 = noiseF(st.seed * 2 + 2);
    var M = 0, varClean = 0;
    var inMask = new Uint8Array(N * N);
    for (var iy = 0; iy < N; iy++) for (var ix = 0; ix < N; ix++) {
      var kx = freq(ix), ky = freq(iy), i = iy * N + ix;
      if (kx * kx + ky * ky <= kmax2) {
        inMask[i] = 1; M++;
        if (i !== 0) {
          var gr = F.common.re[i] + F.gx.re[i], gi = F.common.im[i] + F.gx.im[i];
          varClean += gr * gr + gi * gi;
        }
      }
    }
    varClean /= Math.pow(N, 4);
    var sdClean = Math.sqrt(varClean);
    var frac = M / (N * N);
    var a = st.noise * sdClean / Math.sqrt(frac);   // real-space noise sd = st.noise × σ(clean map)
    var oR = new Float64Array(N * N), oI = new Float64Array(N * N);
    var gR = new Float64Array(N * N), gI = new Float64Array(N * N);
    var bR = new Float64Array(N * N), bI = new Float64Array(N * N);
    var fR = new Float64Array(N * N), fI = new Float64Array(N * N);
    var an = a / Math.sqrt(nds);
    for (i = 0; i < N * N; i++) {
      if (!inMask[i]) continue;
      var cr = F.common.re[i], ci = F.common.im[i];
      var Gr = cr + F.gx.re[i], Gi = ci + F.gx.im[i];
      var Br = cr + F.bx.re[i], Bi = ci + F.bx.im[i];
      oR[i] = (1 - o) * Gr + o * Br + a * W1.re[i];
      oI[i] = (1 - o) * Gi + o * Bi + a * W1.im[i];
      gR[i] = Gr + an * W2.re[i]; gI[i] = Gi + an * W2.im[i];
      bR[i] = Br; bI[i] = Bi;
      fR[i] = F.frag.re[i]; fI[i] = F.frag.im[i];
    }
    fft2(oR, oI, true); fft2(bR, bI, true); fft2(fR, fI, true);
    var obs = oR, bound = bR, fragOnly = fR, mean, sdHat = null;
    var sdNoise = st.noise * sdClean;

    if (nds <= 30) {
      /* Few apo datasets: simulate each one and estimate the ground-state mean
         and per-pixel variability from them, as PanDDA must. */
      var cR = new Float64Array(N * N), cI = new Float64Array(N * N);
      for (i = 0; i < N * N; i++) if (inMask[i]) { cR[i] = F.common.re[i] + F.gx.re[i]; cI[i] = F.common.im[i] + F.gx.im[i]; }
      fft2(cR, cI, true);
      var sum = new Float64Array(N * N), sum2 = new Float64Array(N * N);
      for (var d = 0; d < nds; d++) {
        var nmap = bandNoise(st.seed * 1009 + 17 * d + 3, inMask, a);
        for (i = 0; i < N * N; i++) { sum[i] += nmap[i]; sum2[i] += nmap[i] * nmap[i]; }
      }
      mean = new Float64Array(N * N); sdHat = new Float64Array(N * N);
      for (i = 0; i < N * N; i++) {
        var mu = sum[i] / nds;
        mean[i] = cR[i] + mu;
        sdHat[i] = nds > 1 ? Math.sqrt(Math.max((sum2[i] - nds * mu * mu) / (nds - 1), 0)) : sdNoise;
      }
    } else {
      fft2(gR, gI, true);
      mean = gR;
    }

    var sObs = stats(obs);
    var Z = new Float64Array(N * N), floorSd = 0.1 * sdNoise + 1e-9 * sdClean;
    for (i = 0; i < N * N; i++) {
      var sd = sdHat ? sdHat[i] : sdNoise;
      Z[i] = (obs[i] - mean[i]) / Math.max(sd * Math.sqrt(1 + 1 / nds), floorSd);
    }
    // spurious events: |Z| ≥ 3 far from the site, where nothing changed
    var farIdx = [];
    for (i = 0; i < N * N; i++) {
      var px = (i % N) * PIX - CX, py = Math.floor(i / N) * PIX - CY;
      if (px * px + py * py > 81) farIdx.push(i);
    }
    var falseRate = farIdx.filter(function (j) { return Math.abs(Z[j]) >= 3; }).length / farIdx.length;

    // Event site: largest positive Z within the pocket region
    var pocketIdx = within([{ x: CX, y: CY }], 6.5);
    var zmax = -1e9, zi = pocketIdx[0];
    pocketIdx.forEach(function (j) { if (Z[j] > zmax) { zmax = Z[j]; zi = j; } });
    var site = { x: (zi % N) * PIX, y: Math.floor(zi / N) * PIX };
    /* Background-correction estimate. Where the Z-map is strongly negative,
       ground-state-only features (displaced waters, the side chain's old
       position) have lost a fraction of their density equal to the
       occupancy. With E = ρ̄ + (ρobs − ρ̄)/(1 − BDC), those features vanish
       (fall to the empty-pocket level) when
           1 − BDC = −mean(ρobs − ρ̄) / (mean(ρ̄) − background)
       over the depleted pixels. */
    /* Background-correction estimate, following PanDDA: the event region is
       the positive Z-map cluster (Z ≥ 3) in the pocket, dilated 0.5 Å; BDC is chosen to
       maximise corr_global(D, ρ̄) − corr_local(D, ρ̄), with D = ρobs − BDC·ρ̄.
       At the right BDC the ground state is cancelled locally while the rest
       of the map still looks like the protein. */
    var bdcAuto = 0;
    var core = pocketIdx.filter(function (j) { return Z[j] >= 3; }).map(function (j) { return { x: (j % N) * PIX, y: Math.floor(j / N) * PIX }; });
    var local = core.length >= 4 ? within(core, 0.5) : within([site], 4.5);
    var all = new Array(N * N); for (i = 0; i < N * N; i++) all[i] = i;
    var bestS = -1e9, D = new Float64Array(N * N);
    for (var b = 0; b <= 0.951; b += 0.01) {
      for (i = 0; i < N * N; i++) D[i] = obs[i] - b * mean[i];
      var sc = corr(D, mean, all) - corr(D, mean, local);
      if (sc > bestS) { bestS = sc; bdcAuto = b; }
    }
    var bdc = st.bdcMode === "manual" ? 1 - st.occEst : bdcAuto;
    var E = new Float64Array(N * N);
    for (i = 0; i < N * N; i++) E[i] = (obs[i] - bdc * mean[i]) / (1 - bdc);
    var sE = stats(E);

    // Normalised maps for display (σ units)
    var obsS = new Float64Array(N * N), ES = new Float64Array(N * N);
    for (i = 0; i < N * N; i++) { obsS[i] = (obs[i] - sObs.mean) / sObs.sd; ES[i] = (E[i] - sE.mean) / sE.sd; }

    // Metrics
    var m = MODEL;
    function atomsAbove(map, atoms, lvl) { return atoms.filter(function (p) { return sample(map, p.x, p.y) >= lvl; }).length; }
    function meanAt(map, atoms) { return atoms.reduce(function (s, p) { return s + sample(map, p.x, p.y); }, 0) / atoms.length; }
    var fragIdx = within(m.frag, 1.6);
    if (!m.emptyIdx) {
      var everyAtom = m.protein.concat(m.pocketWaters, m.frag, m.sideG, m.sideB);
      var near = {};
      within(everyAtom, 2.3).forEach(function (j) { near[j] = 1; });
      m.emptyIdx = pocketIdx.filter(function (j) { return !near[j]; });
    }
    var bgE = m.emptyIdx.length ? stats(ES, m.emptyIdx).mean : 0;
    var bgObs = m.emptyIdx.length ? stats(obsS, m.emptyIdx).mean : 0;
    var sB = stats(bound);
    var boundS = new Float64Array(N * N);
    for (i = 0; i < N * N; i++) boundS[i] = (bound[i] - sB.mean) / sB.sd;
    return {
      obs: obsS, Z: Z, E: ES, bdc: bdc, bdcAuto: bdcAuto, site: site,
      zmax: zmax, falseRate: falseRate,
      fragObsAbove: atomsAbove(obsS, m.frag, st.level), fragObsMean: meanAt(obsS, m.frag),
      fragEAbove: atomsAbove(ES, m.frag, st.level), fragEMean: meanAt(ES, m.frag),
      waterObsMean: meanAt(obsS, m.pocketWaters), waterEMean: meanAt(ES, m.pocketWaters) - bgE, bgObs: bgObs,
      rscc: corr(E, bound, fragIdx), rsccObs: corr(obs, bound, fragIdx),
      noiseAmp: Math.sqrt(1 + bdc * bdc / nds) / (1 - bdc)
    };
  }

  /* ── Quality checks ──────────────────────────────────────────── */
  function assess(st, r) {
    var n = MODEL.frag.length, items = [];
    var lv = st.level;
    var obsFrac = r.fragObsAbove / n;
    items.push({
      level: obsFrac >= 0.8 ? "good" : obsFrac >= 0.4 ? "warning" : "critical",
      label: obsFrac >= 0.8 ? "Fragment visible in the conventional map" : obsFrac >= 0.4 ? "Fragment only partly visible in the conventional map" : "Fragment invisible in the conventional map",
      tag: r.fragObsAbove + " of " + n + " atoms above " + lv + "σ · mean " + BF.sig(r.fragObsMean, 2) + "σ",
      detail: obsFrac >= 0.8
        ? "At this occupancy the bound state dominates the crystal and a standard map shows the ligand directly."
        : "The fragment's density is scaled by its occupancy (" + Math.round(st.occ * 100) + "%), while the pocket waters it displaces still contribute " + Math.round((1 - st.occ) * 100) + "% of theirs (mean " + BF.sig(r.waterObsMean, 2) + "σ at their sites). Lowering the contour only lets the noise in with it."
    });
    items.push({
      level: r.zmax >= 3 ? "good" : r.zmax >= 2.5 ? "warning" : "critical",
      label: r.zmax >= 3 ? "Event detected in the Z-map" : "No convincing event in the Z-map",
      tag: "peak Z = " + BF.sig(r.zmax, 2),
      detail: r.zmax >= 3
        ? "This dataset differs from the ground-state model at the pocket by more than the variation seen across the " + st.nds + " apo datasets. PanDDA would flag it as an event."
        : "The difference from the ground state is within the expected variation. At this occupancy and noise level the binding event cannot be distinguished from noise."
    });
    var eFrac = r.fragEAbove / n;
    items.push({
      level: eFrac >= 0.8 && r.rscc >= 0.8 ? "good" : eFrac >= 0.5 ? "warning" : "critical",
      label: eFrac >= 0.8 ? "Event map shows the fragment" : eFrac >= 0.5 ? "Event map shows part of the fragment" : "Event map does not resolve the fragment",
      tag: r.fragEAbove + " of " + n + " atoms above " + lv + "σ · RSCC " + BF.sig(r.rscc, 2),
      detail: "Real-space correlation with the true bound-state density at the fragment: " + BF.sig(r.rscc, 2) + " (conventional map: " + BF.sig(r.rsccObs, 2) + "). Subtracting the ground state amplifies noise about " + BF.sig(r.noiseAmp, 2) + "×, the price of the 1/(1 − BDC) scaling."
    });
    var est = 1 - r.bdc, err = est - st.occ;
    items.push({
      level: Math.abs(err) <= 0.1 ? "good" : Math.abs(err) <= 0.2 ? "warning" : "critical",
      label: st.bdcMode === "manual" ? "Background correction set by hand" : "Background correction estimated from the data",
      tag: "1 − BDC = " + BF.sig(est, 2) + " · true occupancy " + BF.sig(st.occ, 2),
      detail: "1 − BDC is only a rough guide to occupancy, in real data as here. " + (Math.abs(err) <= 0.1 ? "Here it is close to the true value." : err < 0 ? "It is too low, so the ground state is over-subtracted. In this model the correlation-based estimate runs low at high occupancy, where the conventional map already shows the ligand." : "It is too high, so part of the ground state remains.")
    });
    var w = r.waterEMean;
    items.push({
      level: Math.abs(w) < 0.6 ? "good" : Math.abs(w) < 1.2 ? "warning" : "critical",
      label: w >= 0.6 ? "Ground-state waters left in the event map" : w <= -0.6 ? "Over-subtraction holes at the water sites" : "Displaced waters cleanly removed",
      tag: BF.sig(w, 2) + "σ above the empty-pocket level at displaced-water sites",
      detail: w >= 0.6
        ? "Under-correction leaves ghost waters overlapping the ligand. Easy to mistake for ligand atoms, or to model as waters on top of it."
        : w <= -0.6 ? "Subtracting too much of the ground state digs negative holes where the waters were, and inflates noise elsewhere."
          : "The background correction cancels the waters that the fragment displaces."
    });
    var fr = r.falseRate;
    items.push({
      level: fr <= 0.01 ? "good" : fr <= 0.03 ? "warning" : "critical",
      label: fr <= 0.01 ? "Z-map is quiet away from the site" : "Spurious Z-map peaks away from the site",
      tag: (fr * 100).toFixed(1) + "% of pixels at |Z| ≥ 3 · " + st.nds + " apo datasets",
      detail: fr <= 0.01
        ? "Away from the pocket, where nothing changed, |Z| rarely reaches 3: the ground-state model, including its per-pixel variability, is well estimated."
        : "PanDDA estimates the ground-state variability of every pixel from the apo datasets. With only " + st.nds + ", that estimate is poor; where it is too small, ordinary noise scores as an event. Tens of ground-state datasets are needed for trustworthy Z-scores."
    });
    if (st.res > 2.6) items.push({
      level: "info", label: "Low resolution", tag: BF.sig(st.res, 2) + " Å",
      detail: "Atoms merge into blobs and the ring is no longer resolved. The event may still be detected, but the binding pose is ambiguous."
    });
    return items;
  }

  /* ── Rendering ───────────────────────────────────────────────── */
  function colors() {
    return {
      surface: BF.cssVar("--surface") || "#fff",
      ink: BF.cssVar("--viz-ink") || "#374151",
      dens: BF.cssVar("--viz-1") || "#257de0",
      pos: BF.cssVar("--viz-3") || "#00b894",
      neg: BF.cssVar("--viz-7") || "#6a4ce2",
      lig: BF.cssVar("--viz-2") || "#f47230",
      grid: BF.cssVar("--viz-grid") || "#e7e7e7",
      text: BF.cssVar("--viz-text-2") || "#666"
    };
  }
  function hexA(hex, a) {
    var m = /^#?([0-9a-f]{6})$/i.exec(hex.trim());
    if (!m) return hex;
    var v = parseInt(m[1], 16);
    return "rgba(" + (v >> 16 & 255) + "," + (v >> 8 & 255) + "," + (v & 255) + "," + a + ")";
  }

  // marching squares on the view window; returns segments in view coordinates (Å)
  function contour(map, level, x0, y0, n) {
    var segs = [];
    function val(i, j) { return sample(map, x0 + i * PIX, y0 + j * PIX); }
    var grid = [];
    for (var j = 0; j <= n; j++) { grid.push([]); for (var i = 0; i <= n; i++) grid[j].push(val(i, j)); }
    function lerp(a, b) { return (level - a) / (b - a); }
    for (j = 0; j < n; j++) for (i = 0; i < n; i++) {
      var a = grid[j][i], b = grid[j][i + 1], c = grid[j + 1][i + 1], d = grid[j + 1][i];
      var idx = (a >= level ? 8 : 0) | (b >= level ? 4 : 0) | (c >= level ? 2 : 0) | (d >= level ? 1 : 0);
      if (idx === 0 || idx === 15) continue;
      var T = [i + lerp(a, b), j], R = [i + 1, j + lerp(b, c)], B = [i + lerp(d, c), j + 1], L = [i, j + lerp(a, d)];
      var table = { 1: [[L, B]], 2: [[B, R]], 3: [[L, R]], 4: [[T, R]], 5: [[T, L], [B, R]], 6: [[T, B]], 7: [[T, L]],
        8: [[T, L]], 9: [[T, B]], 10: [[T, R], [L, B]], 11: [[T, R]], 12: [[L, R]], 13: [[B, R]], 14: [[L, B]] };
      table[idx].forEach(function (sg) { segs.push(sg); });
    }
    return segs;
  }

  function drawPanel(canvas, map, kind, st, res) {
    var C = colors();
    var dpr = window.devicePixelRatio || 1;
    var W = canvas.clientWidth || 300;
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(W * dpr);
    var g = canvas.getContext("2d");
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.fillStyle = C.surface; g.fillRect(0, 0, W, W);
    var x0 = CX - VIEW / 2, y0 = CY - VIEW / 2, n = Math.round(VIEW / PIX), s = W / VIEW;
    // filled regions above threshold, drawn at grid resolution then scaled
    var off = document.createElement("canvas"); off.width = n; off.height = n;
    var og = off.getContext("2d"), img = og.createImageData(n, n);
    function rgb(hex) { var v = parseInt(hex.replace("#", ""), 16); return [v >> 16 & 255, v >> 8 & 255, v & 255]; }
    var cP = rgb(kind === "z" ? C.pos : C.dens), cN = rgb(C.neg);
    var lvl = kind === "z" ? 3 : st.level;
    for (var j = 0; j < n; j++) for (var i = 0; i < n; i++) {
      var v = sample(map, x0 + (i + 0.5) * PIX, y0 + (j + 0.5) * PIX), p = (j * n + i) * 4, col = null, al = 0;
      if (v >= lvl) { col = cP; al = Math.min(0.16 + 0.07 * (v - lvl), 0.38); }
      else if (kind === "z" && v <= -lvl) { col = cN; al = Math.min(0.16 + 0.07 * (-v - lvl), 0.38); }
      if (col) { img.data[p] = col[0]; img.data[p + 1] = col[1]; img.data[p + 2] = col[2]; img.data[p + 3] = Math.round(al * 255); }
    }
    og.putImageData(img, 0, 0);
    g.imageSmoothingEnabled = true;
    g.drawImage(off, 0, 0, W, W);
    // contour lines
    function stroke(level, color, dash) {
      var segs = contour(map, level, x0, y0, n);
      g.beginPath();
      segs.forEach(function (sg) { g.moveTo(sg[0][0] * PIX * s, sg[0][1] * PIX * s); g.lineTo(sg[1][0] * PIX * s, sg[1][1] * PIX * s); });
      g.strokeStyle = color; g.lineWidth = 1.3; g.setLineDash(dash || []); g.stroke(); g.setLineDash([]);
    }
    if (kind === "z") { stroke(3, C.pos); stroke(-3, C.neg, [4, 3]); }
    else stroke(st.level, C.dens);

    // models
    if (st.showModel) {
      var m = MODEL;
      function P(a) { return [(a.x - x0) * s, (a.y - y0) * s]; }
      function bondsOf(atoms, bonds, color, width, dash) {
        g.beginPath();
        bonds.forEach(function (bd) {
          var a = atoms[bd[0]], b = atoms[bd[1]];
          if (Math.abs(a.x - b.x) > 3 || Math.abs(a.y - b.y) > 3) return;
          var pa = P(a), pb = P(b); g.moveTo(pa[0], pa[1]); g.lineTo(pb[0], pb[1]);
        });
        g.strokeStyle = color; g.lineWidth = width; g.setLineDash(dash || []); g.stroke(); g.setLineDash([]);
      }
      g.globalAlpha = 0.55;
      bondsOf(m.protein, m.bonds, C.ink, 1.6);
      var A = m.protein[m.anchor];
      bondsOf([A].concat(m.sideG), [[0, 1], [1, 2], [2, 3]], C.ink, 1.6);
      g.globalAlpha = 1;
      // waters as small crosses
      g.strokeStyle = C.ink; g.lineWidth = 1.2; g.globalAlpha = 0.6;
      m.waters.concat(m.pocketWaters).forEach(function (wt) {
        var p = P(wt); if (p[0] < -5 || p[1] < -5 || p[0] > W + 5 || p[1] > W + 5) return;
        g.beginPath(); g.moveTo(p[0] - 3.5, p[1]); g.lineTo(p[0] + 3.5, p[1]); g.moveTo(p[0], p[1] - 3.5); g.lineTo(p[0], p[1] + 3.5); g.stroke();
      });
      g.globalAlpha = 1;
      // bound state: fragment + swung-out side chain
      bondsOf([A].concat(m.sideB), [[0, 1], [1, 2], [2, 3]], C.lig, 2, [4, 3]);
      bondsOf(m.frag, m.fragBonds, C.lig, 2.2);
    }
    // scale bar: 2 Å
    g.fillStyle = C.text; g.strokeStyle = C.text; g.lineWidth = 2;
    g.beginPath(); g.moveTo(10, W - 12); g.lineTo(10 + 2 * s, W - 12); g.stroke();
    g.font = "11px system-ui, sans-serif"; g.fillText("2 Å", 10, W - 17);
  }

  /* ── Scenarios ───────────────────────────────────────────────── */
  var BASE = { occ: 0.25, res: 1.6, noise: 0.12, nds: 40, level: 1.0, bdcMode: "auto", occEst: 0.25, showModel: true, seed: 1 };
  var SCENARIOS = [
    { id: "typical", name: "Typical fragment hit (25%)", set: {},
      note: "A fragment bound in a quarter of the unit cells, at 1.6 Å. In the conventional map the pocket still looks like the unbound crystal: water peaks where the ring should be. The Z-map flags a clear event, and the event map, with the ground state subtracted, shows the chlorobenzamide and the side chain that swings out of its way." },
    { id: "full", name: "Fully occupied site (90%)", set: { occ: 0.9 },
      note: "When nearly every unit cell has the ligand, the conventional map is enough. This is the familiar co-crystal picture, and the reason it is a poor guide to fragment soaks." },
    { id: "weak", name: "Very weak binder (10%)", set: { occ: 0.1, noise: 0.08, nds: 80 },
      note: "At 10% occupancy the fragment contributes a tenth of its density, and nothing is visible in the conventional map at any sensible contour. With a well-sampled ground state (80 apo datasets) the event is still detected, but the 1/(1 − BDC) scaling amplifies noise six- to tenfold. The event map shows the fragment's outline, but only part of it clears the contour." },
    { id: "lowres", name: "Low resolution (3 Å)", set: { occ: 0.3, res: 3.0 },
      note: "The same 30% event at 3 Å. The Z-map still finds something, but in the event map the ring and its substituents merge into one blob. The pose, including which way round the amide points, is ambiguous." },
    { id: "fewapo", name: "Too few apo datasets (N = 4)", set: { nds: 4 },
      note: "PanDDA learns both the mean and the variability of every pixel from the apo datasets. With only four, the variability estimate is erratic: wherever it comes out too small, ordinary noise scores |Z| ≥ 3 and the Z-map fills with false events across the whole protein. Slide the apo datasets up to 30–40 and the spurious peaks disappear." },
    { id: "overcorrect", name: "Over-subtracted background", set: { bdcMode: "manual", occEst: 0.08 },
      note: "Here the background correction is forced to 1 − BDC = 0.08 for a 25% event. Too much ground state is removed: holes appear where the pocket waters were, and noise is amplified 12×. Drag the estimate up past the true occupancy to see the opposite error, ghost waters sitting on the ligand." }
  ];

  /* ── UI ──────────────────────────────────────────────────────── */
  function mount(root, opts) {
    opts = opts || {};
    init();
    var st = Object.assign({}, BASE);
    root.innerHTML = "";
    root.classList.add("tool");

    var chips = h("div", { class: "scenario-row", role: "group", "aria-label": "Demo scenarios" });
    var note = h("div", { class: "scenario-note" });
    var controls = h("div", { class: "panel" });
    var statRow = h("div", { class: "stat-row" });
    var panels = [
      { kind: "obs", title: "Conventional map", sub: "Observed density, contoured at the level set below" },
      { kind: "z", title: "PanDDA Z-map", sub: "Observed − ground state, ±3 (dashed: negative)" },
      { kind: "e", title: "Event map", sub: "(ρobs − BDC·ρground) / (1 − BDC)" }
    ];
    var grid = h("div", { class: "pandda-maps" });
    panels.forEach(function (p) {
      p.canvas = h("canvas", { class: "pandda-canvas", role: "img", "aria-label": p.title });
      p.readout = h("div", { class: "pandda-readout" });
      grid.appendChild(h("figure", { class: "pandda-fig" }, [
        h("figcaption", null, [h("strong", { text: p.title }), h("span", { text: p.sub })]),
        h("div", { class: "pandda-canvas-wrap" }, [p.canvas, p.readout])
      ]));
    });
    var legend = h("div", { class: "bf-legend", html:
      '<span><i style="width:18px;border-top:2px solid var(--viz-1)"></i>Density contour</span>' +
      '<span><i style="width:18px;border-top:2px solid var(--viz-3)"></i>Z ≥ +3</span>' +
      '<span><i style="width:18px;border-top:2px dashed var(--viz-7)"></i>Z ≤ −3</span>' +
      '<span><i style="width:18px;border-top:2px solid var(--viz-ink);opacity:.55"></i>Ground-state model, + waters</span>' +
      '<span><i style="width:18px;border-top:2px solid var(--viz-2)"></i>Bound-state model (fragment, side chain)</span>' });
    var qcEl = h("div");
    var mapPanel = h("div", { class: "panel" }, [h("p", { class: "plot-title", text: "The same crystal, three ways" }), h("p", { class: "plot-sub", text: "2D slice through the binding pocket. Hover a map to read the density at the cursor." }), statRow, legend, grid]);
    var qcPanel = h("div", { class: "panel" }, [h("h3", { text: "What each map can tell you" }), qcEl]);
    root.appendChild(chips);
    root.appendChild(note);
    root.appendChild(h("div", { class: "tool-grid" }, [h("div", null, [controls]), h("div", null, [mapPanel, qcPanel])]));
    root.appendChild(h("p", { class: "muted", style: "margin-top:1rem", html: "Teaching model: a 2D slice with idealised atoms, Fourier synthesis to the chosen resolution and Gaussian noise. Real PanDDA works in 3D, aligns datasets, and models per-voxel variability across the ground-state datasets; the arithmetic of mixtures and background correction is the same." }));

    var last = null;
    function render() {
      if (!last) return;
      panels.forEach(function (p) {
        var map = p.kind === "obs" ? last.obs : p.kind === "z" ? last.Z : last.E;
        drawPanel(p.canvas, map, p.kind, st, last);
      });
    }
    var timer = null, sliders = [];
    function update() {
      if (timer) clearTimeout(timer);
      timer = setTimeout(function () {
        last = compute(st);
        render();
        statRow.innerHTML = "";
        [["Fragment in conventional map", last.fragObsAbove + "/" + MODEL.frag.length, "atoms above " + st.level + "σ"],
          ["Z-map peak", BF.sig(last.zmax, 2), "events flagged at Z ≥ 3"],
          ["Fragment in event map", last.fragEAbove + "/" + MODEL.frag.length, "RSCC " + BF.sig(last.rscc, 2)],
          ["1 − BDC", BF.sig(1 - last.bdc, 2), "true occupancy " + BF.sig(st.occ, 2)]].forEach(function (s) {
          statRow.appendChild(h("div", { class: "stat" }, [h("div", { class: "k", text: s[0] }), h("div", { class: "v", text: s[1] }), h("div", { class: "s", text: s[2] })]));
        });
        BF.renderQC(qcEl, assess(st, last));
        bdcSlider.style.opacity = st.bdcMode === "manual" ? "1" : "0.45";
      }, 30);
    }
    function add(el) { sliders.push(el); controls.appendChild(el); return el; }
    function sec(t) { controls.appendChild(h("h3", { text: t })); }
    sec("The crystal");
    add(BF.slider({ label: "Fragment occupancy", min: 0.02, max: 1, step: 0.01, get: function () { return st.occ; }, set: function (v) { st.occ = v; }, fmt: function (v) { return Math.round(v * 100) + "%"; }, onChange: update, hint: "Fraction of unit cells with the fragment bound." }));
    add(BF.slider({ label: "Resolution", min: DMIN, max: 3.5, step: 0.05, get: function () { return st.res; }, set: function (v) { st.res = v; }, fmt: function (v) { return v.toFixed(2) + " Å"; }, onChange: update }));
    add(BF.slider({ label: "Map noise", min: 0.05, max: 0.8, step: 0.01, get: function () { return st.noise; }, set: function (v) { st.noise = v; }, fmt: function (v) { return v.toFixed(2) + " σ"; }, onChange: update, hint: "Noise per dataset, relative to the map's own σ." }));
    sec("PanDDA");
    add(BF.slider({ label: "Ground-state (apo) datasets", min: 2, max: 200, log: true, round: Math.round, get: function () { return st.nds; }, set: function (v) { st.nds = Math.round(v); }, fmt: function (v) { return String(Math.round(v)); }, onChange: update }));
    var modeSel = h("select", { "aria-label": "Background correction" }, [h("option", { value: "auto", text: "Estimate BDC from the data (PanDDA)" }), h("option", { value: "manual", text: "Set 1 − BDC by hand" })]);
    modeSel.addEventListener("change", function () { st.bdcMode = modeSel.value; update(); });
    controls.appendChild(h("div", { class: "ctrl" }, [h("div", { class: "ctrl-head" }, [h("label", { text: "Background correction (BDC)" })]), modeSel]));
    var bdcSlider = add(BF.slider({ label: "1 − BDC (manual)", min: 0.03, max: 1, step: 0.01, get: function () { return st.occEst; }, set: function (v) { st.occEst = v; if (st.bdcMode !== "manual") { st.bdcMode = "manual"; modeSel.value = "manual"; } }, fmt: function (v) { return v.toFixed(2); }, onChange: update, hint: "Moving this switches to manual mode." }));
    sec("Display");
    add(BF.slider({ label: "Contour level", min: 0.6, max: 2.5, step: 0.1, get: function () { return st.level; }, set: function (v) { st.level = v; }, fmt: function (v) { return v.toFixed(1) + " σ"; }, onChange: update }));
    add(BF.checkbox({ label: "Show the models", get: function () { return st.showModel; }, set: function (v) { st.showModel = v; }, onChange: update }));
    controls.appendChild(h("div", { class: "btn-row" }, [h("button", { class: "btn ghost", type: "button", text: "New noise", onclick: function () { st.seed++; update(); } })]));

    // hover readout
    panels.forEach(function (p) {
      function move(e) {
        if (!last) return;
        var r = p.canvas.getBoundingClientRect();
        var fx = (e.clientX - r.left) / r.width, fy = (e.clientY - r.top) / r.height;
        if (fx < 0 || fy < 0 || fx > 1 || fy > 1) { p.readout.hidden = true; return; }
        var x = CX - VIEW / 2 + fx * VIEW, y = CY - VIEW / 2 + fy * VIEW;
        var map = p.kind === "obs" ? last.obs : p.kind === "z" ? last.Z : last.E;
        var v = sample(map, x, y);
        p.readout.textContent = p.kind === "z" ? "Z = " + v.toFixed(1) : v.toFixed(2) + " σ";
        p.readout.hidden = false;
      }
      p.canvas.addEventListener("mousemove", move);
      p.canvas.addEventListener("mouseleave", function () { p.readout.hidden = true; });
      p.readout.hidden = true;
    });
    if (window.ResizeObserver) {
      var lastW = 0;
      new ResizeObserver(function () { var w = grid.clientWidth; if (Math.abs(w - lastW) > 2) { lastW = w; render(); } }).observe(grid);
    }
    document.addEventListener("bf-theme", render);

    function loadScenario(id) {
      var sc = SCENARIOS.filter(function (s) { return s.id === id; })[0] || SCENARIOS[0];
      st = Object.assign({}, BASE, sc.set);
      sliders.forEach(function (s) { if (s.refresh) s.refresh(); });
      modeSel.value = st.bdcMode;
      note.innerHTML = "<strong>" + BF.esc(sc.name) + "</strong>" + BF.esc(sc.note);
      chips.querySelectorAll(".chip").forEach(function (c) { c.setAttribute("aria-pressed", c.dataset.id === sc.id ? "true" : "false"); });
      update();
    }
    SCENARIOS.forEach(function (sc) {
      var b = h("button", { class: "chip", type: "button", "data-id": sc.id, text: sc.name, "aria-pressed": "false" });
      b.addEventListener("click", function () { loadScenario(sc.id); });
      chips.appendChild(b);
    });
    loadScenario(opts.scenario || "typical");
  }

  BF.PanDDA = { mount: mount, compute: compute, assess: assess, SCENARIOS: SCENARIOS, BASE: BASE, model: function () { init(); return MODEL; } };
})();
