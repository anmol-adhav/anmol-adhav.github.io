/* BioFit plot: a small dependency-free SVG chart for scientific data.
   Features: linear/log x axis, scatter with error bars, lines, an optional
   residual panel sharing the x axis, legend, hover tooltip (nearest point
   or vertical crosshair), theme-aware colours via CSS custom properties.
   Usage: var p = new BF.Plot(el, {height: 300, residuals: true});
          p.set(spec); */
(function () {
  "use strict";
  var BF = (window.BF = window.BF || {});
  var NS = "http://www.w3.org/2000/svg";
  var clipId = 0;

  function niceStep(span, count) {
    var raw = span / Math.max(count, 1);
    var mag = Math.pow(10, Math.floor(Math.log10(raw)));
    var f = raw / mag;
    var nf = f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10;
    return nf * mag;
  }
  function linTicks(min, max, count) {
    if (!(max > min)) { max = min + 1; }
    var step = niceStep(max - min, count);
    var start = Math.ceil(min / step - 1e-9) * step;
    var out = [];
    for (var v = start; v <= max + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    return out;
  }
  function fmtLin(v, step) {
    var d = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    return v.toFixed(Math.min(d, 6)).replace("-", "−");
  }

  function Plot(el, opts) {
    this.el = el;
    this.opts = opts || {};
    el.classList.add("bf-plot");
    this.legend = BF.h("div", { class: "bf-legend" });
    this.svgWrap = BF.h("div", { style: "position:relative" });
    this.tip = BF.h("div", { class: "bf-tip", role: "status" });
    el.appendChild(this.legend);
    el.appendChild(this.svgWrap);
    this.svgWrap.appendChild(this.tip);
    this.spec = null;
    var self = this;
    if (window.ResizeObserver) {
      var lastW = 0;
      new ResizeObserver(function () {
        var w = el.clientWidth;
        if (Math.abs(w - lastW) > 2) { lastW = w; self.render(); }
      }).observe(el);
    }
    document.addEventListener("bf-theme", function () { self.render(); });
  }

  Plot.prototype.set = function (spec) { this.spec = spec; this.render(); };

  Plot.prototype.render = function () {
    var spec = this.spec;
    if (!spec) return;
    var self = this;
    var W = Math.max(this.el.clientWidth || 600, 260);
    var hasRes = !!(spec.residuals && spec.residuals.series && spec.residuals.series.length);
    var H = this.opts.height || 300;
    var HR = hasRes ? (this.opts.residualHeight || 125) : 0;
    var gap = hasRes ? 14 : 0;
    var m = { l: 58, r: 14, t: 10, b: 42 };
    var total = H;
    var pw = W - m.l - m.r;
    // main panel height: with a residual panel the x labels live below it instead
    var ph = hasRes ? H - m.t - 6 : H - m.t - m.b;

    // ── domains
    var xs = [], ys = [];
    spec.series.forEach(function (s) {
      s.data.forEach(function (d) {
        if (spec.xLog && !(d[0] > 0)) return;
        if (!isFinite(d[0]) || !isFinite(d[1])) return;
        xs.push(d[0]);
        ys.push(d[1]);
        if (d[2] && isFinite(d[2])) { ys.push(d[1] - d[2]); ys.push(d[1] + d[2]); }
      });
    });
    if (!xs.length) { xs = [1, 10]; ys = [0, 1]; }
    var xmin = Math.min.apply(null, xs), xmax = Math.max.apply(null, xs);
    if (spec.xDomain) { xmin = spec.xDomain[0]; xmax = spec.xDomain[1]; }
    else if (spec.xLog) { xmin /= 1.5; xmax *= 1.5; }
    else if (xmax === xmin) { xmax = xmin + 1; }
    var ymin = Math.min.apply(null, ys), ymax = Math.max.apply(null, ys);
    if (spec.yDomain) { ymin = spec.yDomain[0]; ymax = spec.yDomain[1]; }
    else {
      var pad = (ymax - ymin) * 0.08 || Math.abs(ymax) * 0.05 || 1;
      ymin -= pad; ymax += pad;
      if (spec.yIncludeZero) { ymin = Math.min(ymin, 0); ymax = Math.max(ymax, 0); }
    }
    var lx0 = spec.xLog ? Math.log10(xmin) : xmin, lx1 = spec.xLog ? Math.log10(xmax) : xmax;
    function X(x) { var v = spec.xLog ? Math.log10(x) : x; return m.l + ((v - lx0) / (lx1 - lx0)) * pw; }
    function Y(y) { return m.t + (1 - (y - ymin) / (ymax - ymin)) * ph; }
    function Xinv(px) { var v = lx0 + ((px - m.l) / pw) * (lx1 - lx0); return spec.xLog ? Math.pow(10, v) : v; }

    // residual panel domain
    var ry0 = 0, ry1 = 0, RY = null, resTop = m.t + ph + gap;
    if (hasRes) {
      var rs = [];
      spec.residuals.series.forEach(function (s) { s.data.forEach(function (d) { if (isFinite(d[1])) rs.push(Math.abs(d[1])); }); });
      var rmax = Math.max.apply(null, rs.concat([1e-12])) * 1.15;
      ry0 = -rmax; ry1 = rmax;
      RY = function (y) { return resTop + (1 - (y - ry0) / (ry1 - ry0)) * (HR - m.b + 0); };
    }
    var resPh = HR - m.b;
    if (hasRes) total = m.t + ph + gap + HR;

    var cid = "bfclip" + ++clipId;
    var parts = [];
    parts.push('<svg xmlns="' + NS + '" viewBox="0 0 ' + W + " " + total + '" height="' + total + '" role="img" aria-label="' + BF.esc(spec.ariaLabel || spec.yLabel || "chart") + '">');
    parts.push('<defs><clipPath id="' + cid + '"><rect x="' + m.l + '" y="' + m.t + '" width="' + pw + '" height="' + ph + '"/></clipPath>');
    if (hasRes) parts.push('<clipPath id="' + cid + 'r"><rect x="' + m.l + '" y="' + resTop + '" width="' + pw + '" height="' + resPh + '"/></clipPath>');
    parts.push("</defs>");

    var gridStyle = 'style="stroke:var(--viz-grid)" stroke-width="1"';
    var axisStyle = 'style="stroke:var(--viz-axis)" stroke-width="1"';
    var textStyle = 'style="fill:var(--viz-text-2)" font-size="11"';

    // ── y grid + labels (main)
    var yt = linTicks(ymin, ymax, Math.max(3, Math.round(ph / 55)));
    var ystep = yt.length > 1 ? yt[1] - yt[0] : 1;
    yt.forEach(function (v) {
      var y = Y(v);
      parts.push('<line x1="' + m.l + '" x2="' + (m.l + pw) + '" y1="' + y + '" y2="' + y + '" ' + gridStyle + "/>");
      parts.push('<text x="' + (m.l - 6) + '" y="' + (y + 3.5) + '" text-anchor="end" ' + textStyle + ">" + BF.esc(spec.yFmt ? spec.yFmt(v) : fmtLin(v, ystep)) + "</text>");
    });

    // ── x ticks
    var xTickY = hasRes ? resTop + resPh : m.t + ph;
    function xTickLabel(v, step) {
      return spec.xFmt ? spec.xFmt(v) : fmtLin(v, step);
    }
    if (spec.xLog) {
      var d0 = Math.floor(lx0), d1 = Math.ceil(lx1);
      var every = Math.max(1, Math.ceil((d1 - d0) / Math.max(2, Math.floor(pw / 70))));
      for (var d = d0; d <= d1; d++) {
        for (var k = 1; k <= 9; k++) {
          var xv = k * Math.pow(10, d);
          if (xv < xmin || xv > xmax) continue;
          var px = X(xv);
          if (k === 1) {
            parts.push('<line x1="' + px + '" x2="' + px + '" y1="' + m.t + '" y2="' + (m.t + ph) + '" ' + gridStyle + "/>");
            if (hasRes) parts.push('<line x1="' + px + '" x2="' + px + '" y1="' + resTop + '" y2="' + (resTop + resPh) + '" ' + gridStyle + "/>");
            parts.push('<line x1="' + px + '" x2="' + px + '" y1="' + xTickY + '" y2="' + (xTickY + 5) + '" ' + axisStyle + "/>");
            if ((d - d0) % every === 0) parts.push('<text x="' + px + '" y="' + (xTickY + 17) + '" text-anchor="middle" ' + textStyle + ">" + BF.esc(xTickLabel(xv)) + "</text>");
          } else {
            parts.push('<line x1="' + px + '" x2="' + px + '" y1="' + xTickY + '" y2="' + (xTickY + 3) + '" ' + axisStyle + "/>");
          }
        }
      }
    } else {
      var xt = linTicks(xmin, xmax, Math.max(3, Math.round(pw / 80)));
      var xstep = xt.length > 1 ? xt[1] - xt[0] : 1;
      xt.forEach(function (v) {
        var px = X(v);
        parts.push('<line x1="' + px + '" x2="' + px + '" y1="' + m.t + '" y2="' + (m.t + ph) + '" ' + gridStyle + "/>");
        if (hasRes) parts.push('<line x1="' + px + '" x2="' + px + '" y1="' + resTop + '" y2="' + (resTop + resPh) + '" ' + gridStyle + "/>");
        parts.push('<line x1="' + px + '" x2="' + px + '" y1="' + xTickY + '" y2="' + (xTickY + 5) + '" ' + axisStyle + "/>");
        parts.push('<text x="' + px + '" y="' + (xTickY + 17) + '" text-anchor="middle" ' + textStyle + ">" + BF.esc(xTickLabel(v, xstep)) + "</text>");
      });
    }

    // baselines
    parts.push('<line x1="' + m.l + '" x2="' + (m.l + pw) + '" y1="' + (m.t + ph) + '" y2="' + (m.t + ph) + '" ' + axisStyle + "/>");
    parts.push('<line x1="' + m.l + '" x2="' + m.l + '" y1="' + m.t + '" y2="' + (m.t + ph) + '" ' + axisStyle + "/>");

    // bands & vertical markers (behind data)
    (spec.vbands || []).forEach(function (b) {
      var a = X(Math.max(b[0], xmin)), c = X(Math.min(b[1], xmax));
      if (c > a) parts.push('<rect x="' + a + '" y="' + m.t + '" width="' + (c - a) + '" height="' + ph + '" style="fill:var(--accent-soft)"/>');
    });
    (spec.hbands || []).forEach(function (b) {
      var top = Y(Math.min(b.y1, ymax)), bot = Y(Math.max(b.y0, ymin));
      if (bot > top) parts.push('<rect x="' + m.l + '" y="' + top + '" width="' + pw + '" height="' + (bot - top) + '" style="fill:var(--accent-soft)"/>');
    });
    (spec.vlines || []).forEach(function (v) {
      if (!(v.x >= xmin && v.x <= xmax)) return;
      var px = X(v.x);
      parts.push('<line x1="' + px + '" x2="' + px + '" y1="' + m.t + '" y2="' + (m.t + ph) + '" style="stroke:var(' + (v.color || "--viz-axis") + ')" stroke-width="1.5" stroke-dasharray="4 3"/>');
      if (v.label) parts.push('<text x="' + (px + 4) + '" y="' + (m.t + 12) + '" ' + textStyle + ">" + BF.esc(v.label) + "</text>");
    });

    // ── data
    var hoverPts = [];
    function drawSeries(list, Yf, clip, isRes) {
      list.forEach(function (s, si) {
        var col = "var(" + (s.color || "--viz-ink") + ")";
        var pts = s.data.filter(function (d) { return (!spec.xLog || d[0] > 0) && isFinite(d[1]); });
        if (s.kind === "line" || s.kind === "step") {
          if (!pts.length) return;
          var dstr = "";
          pts.forEach(function (d, i) { dstr += (i ? "L" : "M") + X(d[0]).toFixed(1) + " " + Yf(d[1]).toFixed(1); });
          parts.push('<path d="' + dstr + '" fill="none" style="stroke:' + col + '" stroke-width="' + (s.width || 2) + '" stroke-linejoin="round" stroke-linecap="round"' + (s.dash ? ' stroke-dasharray="' + (s.dash === true ? "6 4" : s.dash) + '"' : "") + (s.opacity ? ' opacity="' + s.opacity + '"' : "") + ' clip-path="url(#' + clip + ')"/>');
        } else {
          var r = s.r || 4;
          pts.forEach(function (d) {
            var px = X(d[0]), py = Yf(d[1]);
            if (d[2] && isFinite(d[2])) {
              var y1 = Yf(d[1] - d[2]), y2 = Yf(d[1] + d[2]);
              parts.push('<line x1="' + px + '" x2="' + px + '" y1="' + y1 + '" y2="' + y2 + '" style="stroke:' + col + '" stroke-width="1.2" clip-path="url(#' + clip + ')"/>');
              parts.push('<line x1="' + (px - 3) + '" x2="' + (px + 3) + '" y1="' + y1 + '" y2="' + y1 + '" style="stroke:' + col + '" stroke-width="1.2" clip-path="url(#' + clip + ')"/>');
              parts.push('<line x1="' + (px - 3) + '" x2="' + (px + 3) + '" y1="' + y2 + '" y2="' + y2 + '" style="stroke:' + col + '" stroke-width="1.2" clip-path="url(#' + clip + ')"/>');
            }
            if (s.hollow) parts.push('<circle cx="' + px + '" cy="' + py + '" r="' + r + '" style="fill:var(--surface);stroke:' + col + '" stroke-width="1.6" clip-path="url(#' + clip + ')"/>');
            else parts.push('<circle cx="' + px + '" cy="' + py + '" r="' + r + '" style="fill:' + col + ';stroke:var(--surface)" stroke-width="1.5" clip-path="url(#' + clip + ')"/>');
          });
        }
        if (s.hover !== false && !isRes) {
          pts.forEach(function (d) { hoverPts.push({ px: X(d[0]), py: Yf(d[1]), d: d, s: s }); });
        }
      });
    }
    drawSeries(spec.series, Y, cid, false);

    // ── residual panel
    if (hasRes) {
      var rt = linTicks(ry0, ry1, 3);
      var rstep = rt.length > 1 ? rt[1] - rt[0] : 1;
      rt.forEach(function (v) {
        var y = RY(v);
        parts.push('<line x1="' + m.l + '" x2="' + (m.l + pw) + '" y1="' + y + '" y2="' + y + '" ' + (v === 0 ? axisStyle : gridStyle) + "/>");
        parts.push('<text x="' + (m.l - 6) + '" y="' + (y + 3.5) + '" text-anchor="end" ' + textStyle + ">" + BF.esc(fmtLin(v, rstep)) + "</text>");
      });
      parts.push('<line x1="' + m.l + '" x2="' + (m.l + pw) + '" y1="' + (resTop + resPh) + '" y2="' + (resTop + resPh) + '" ' + axisStyle + "/>");
      parts.push('<line x1="' + m.l + '" x2="' + m.l + '" y1="' + resTop + '" y2="' + (resTop + resPh) + '" ' + axisStyle + "/>");
      drawSeries(spec.residuals.series, RY, cid + "r", true);
      parts.push('<text transform="translate(14,' + (resTop + resPh / 2) + ') rotate(-90)" text-anchor="middle" ' + textStyle + ">" + BF.esc(spec.residuals.yLabel || "Residual") + "</text>");
    }

    // axis titles
    parts.push('<text x="' + (m.l + pw / 2) + '" y="' + (xTickY + 34) + '" text-anchor="middle" ' + textStyle + ">" + BF.esc(spec.xLabel || "") + "</text>");
    parts.push('<text transform="translate(14,' + (m.t + ph / 2) + ') rotate(-90)" text-anchor="middle" ' + textStyle + ">" + BF.esc(spec.yLabel || "") + "</text>");

    // crosshair element + hit area
    parts.push('<line class="bf-cross" x1="0" x2="0" y1="' + m.t + '" y2="' + (m.t + ph) + '" style="stroke:var(--viz-axis);display:none" stroke-width="1"/>');
    parts.push('<rect class="bf-hit" x="' + m.l + '" y="' + m.t + '" width="' + pw + '" height="' + ph + '" fill="transparent"/>');
    parts.push("</svg>");

    // swap in
    var old = this.svgWrap.querySelector("svg");
    if (old) old.remove();
    this.svgWrap.insertAdjacentHTML("afterbegin", parts.join(""));

    // legend
    this.legend.innerHTML = "";
    var legendItems = spec.series.filter(function (s) { return s.label && s.legend !== false; });
    if (legendItems.length >= 2 || spec.forceLegend) {
      legendItems.forEach(function (s) {
        var col = "var(" + (s.color || "--viz-ink") + ")";
        var sw = s.kind === "line"
          ? '<i style="width:18px;height:0;border-top:' + (s.width || 2) + "px " + (s.dash ? "dashed" : "solid") + " " + col + '"></i>'
          : '<i style="width:9px;height:9px;border-radius:50%;' + (s.hollow ? "border:1.6px solid " + col : "background:" + col) + '"></i>';
        self.legend.insertAdjacentHTML("beforeend", "<span>" + sw + BF.esc(s.label) + "</span>");
      });
    }

    // hover
    var svg = this.svgWrap.querySelector("svg");
    var hit = svg.querySelector(".bf-hit");
    var cross = svg.querySelector(".bf-cross");
    var tip = this.tip;
    var mode = spec.hoverMode || "nearest";
    function scale() { var r = svg.getBoundingClientRect(); return { r: r, k: W / r.width }; }
    function hide() { tip.style.display = "none"; cross.style.display = "none"; }
    function show(evt) {
      var sc = scale();
      var cx = (evt.clientX - sc.r.left) * sc.k, cy = (evt.clientY - sc.r.top) * sc.k;
      var html = "";
      var anchorX = cx, anchorY = cy;
      if (mode === "x") {
        var xv = Xinv(cx);
        cross.setAttribute("x1", cx); cross.setAttribute("x2", cx); cross.style.display = "";
        var rows = [];
        spec.series.forEach(function (s) {
          if (s.hover === false || !s.data.length) return;
          var best = null, bd = Infinity;
          for (var i = 0; i < s.data.length; i++) {
            var dd = Math.abs(s.data[i][0] - xv);
            if (dd < bd) { bd = dd; best = s.data[i]; }
          }
          if (best) rows.push({ s: s, d: best });
        });
        if (!rows.length) return hide();
        html = '<div><strong>' + BF.esc(spec.tipX ? spec.tipX(rows[0].d[0]) : BF.sig(rows[0].d[0])) + "</strong></div>";
        rows.forEach(function (rw) {
          html += '<div><span class="sw" style="background:var(' + (rw.s.color || "--viz-ink") + ')"></span>' + BF.esc(rw.s.label || "") + ": " + BF.esc(spec.tipY ? spec.tipY(rw.d[1]) : BF.sig(rw.d[1])) + "</div>";
        });
      } else {
        var best2 = null, bd2 = Infinity;
        hoverPts.forEach(function (h) {
          var dx = h.px - cx, dy = h.py - cy, dist = dx * dx + dy * dy;
          if (dist < bd2) { bd2 = dist; best2 = h; }
        });
        if (!best2 || bd2 > 28 * 28) return hide();
        anchorX = best2.px; anchorY = best2.py;
        html = spec.tip ? spec.tip(best2.d, best2.s) : BF.esc((best2.s.label || "") + " " + BF.sig(best2.d[0]) + ", " + BF.sig(best2.d[1]));
      }
      tip.innerHTML = html;
      tip.style.display = "block";
      var tw = tip.offsetWidth, th = tip.offsetHeight;
      var left = anchorX / sc.k + 12, top = anchorY / sc.k - th - 10;
      if (left + tw > sc.r.width) left = anchorX / sc.k - tw - 12;
      if (top < 0) top = anchorY / sc.k + 12;
      tip.style.left = Math.max(0, left) + "px";
      tip.style.top = top + "px";
    }
    hit.addEventListener("mousemove", show);
    hit.addEventListener("mouseleave", hide);
    hit.addEventListener("touchstart", function (e) { if (e.touches[0]) show(e.touches[0]); }, { passive: true });
    hit.addEventListener("touchmove", function (e) { if (e.touches[0]) show(e.touches[0]); }, { passive: true });
  };

  BF.Plot = Plot;
  BF.linTicks = linTicks;

  /* SVG export (inlines resolved colours so the file stands alone). */
  BF.exportSVG = function (plot, filename) {
    var svg = plot.svgWrap.querySelector("svg");
    if (!svg) return;
    var clone = svg.cloneNode(true);
    clone.querySelectorAll("[style]").forEach(function (n) {
      n.setAttribute("style", n.getAttribute("style").replace(/var\((--[\w-]+)\)/g, function (_, v) { return BF.cssVar(v) || "#000"; }));
    });
    clone.querySelectorAll(".bf-hit,.bf-cross").forEach(function (n) { n.remove(); });
    clone.insertAdjacentHTML("afterbegin", '<rect width="100%" height="100%" fill="' + BF.cssVar("--surface") + '"/>');
    clone.setAttribute("font-family", "system-ui, sans-serif");
    BF.download(filename, new XMLSerializer().serializeToString(clone), "image/svg+xml");
  };
})();
