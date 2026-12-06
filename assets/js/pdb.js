/* PDB structures section for index.html.
   To add or remove a structure, edit the data-ids attribute on
   <div id="pdb-structures">. Metadata is fetched live from the RCSB PDB
   Data API in the visitor's browser and grouped by primary publication.
   Entries without a journal publication are hidden unless named in
   data-keep (comma-separated PDB IDs or compound names, e.g. "QUI-SV-383");
   they appear automatically once RCSB records the paper.
   The Mol* 3D viewer is loaded only when someone clicks "3D view". */
(function () {
  "use strict";
  var MOLSTAR = "https://cdn.jsdelivr.net/npm/molstar@5.13.1/build/viewer/";
  // Common crystallisation additives, ions and buffers: not worth listing as "ligands".
  var ADDITIVES = ("HOH,DOD,SO4,PO4,GOL,EDO,PEG,PGE,PG4,1PE,P6G,2PE,MPD,ACT,ACY,FMT,CL,NA,K,MG,CA,ZN,MN,NI,CO,CU,FE,CD,IOD,BR," +
    "NO3,TRS,EPE,MES,IMD,CIT,FLC,TAR,MLI,BME,DTT,DMS,SCN,NH4,AZI,BU3,PEG,PE4,PE5,MRD,IPA,EOH,MOH,UNX,UNL,CAC,BCT,HEZ,SIN").split(",");

  function el(tag, attrs, html) {
    var e = document.createElement(tag);
    if (attrs) Object.keys(attrs).forEach(function (k) { e.setAttribute(k, attrs[k]); });
    if (html != null) e.innerHTML = html;
    return e;
  }
  function esc(s) {
    return String(s == null ? "" : s).replace(/[&<>"]/g, function (c) { return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]; });
  }
  function sentence(t) {
    if (!t) return "";
    if (t !== t.toUpperCase()) return t;
    var out = t.toLowerCase().split(" ").map(function (w, i) {
      var orig = t.split(" ")[i];
      return /\d/.test(orig) ? orig : w;
    }).join(" ");
    return out.charAt(0).toUpperCase() + out.slice(1);
  }
  /* Candidate thumbnail URLs, tried in order until one loads (image paths on
     the PDB CDNs have changed over the years). */
  function thumbs(id) {
    var l = id.toLowerCase(), mid = l.substring(1, 3);
    return [
      "https://cdn.rcsb.org/images/structures/" + l + "_assembly-1.jpeg",
      "https://cdn.rcsb.org/images/structures/" + mid + "/" + l + "/" + l + "_assembly-1.jpeg",
      "https://www.ebi.ac.uk/pdbe/static/entry/" + l + "_deposited_chain_front_image-400x400.png",
      "https://www.ebi.ac.uk/pdbe/static/entry/" + l + "_deposited_chain_front_image-200x200.png"
    ];
  }
  // On error, advance to the next candidate; after the last, show a placeholder.
  function nextThumb(img) {
    var list = (img.getAttribute("data-srcs") || "").split("|").filter(Boolean);
    if (list.length) {
      img.setAttribute("data-srcs", list.slice(1).join("|"));
      img.src = list[0];
    } else {
      var btn = img.parentNode;
      img.remove();
      btn.classList.add("pdb-thumb-empty");
      btn.textContent = btn.getAttribute("data-pdb");
    }
  }

  /* Publication status from the RCSB primary citation. Entries without a
     journal publication (no DOI and no year, or "To be published") count as
     unpublished. */
  function isPublished(e) {
    var c = e.rcsb_primary_citation;
    if (!c) return false;
    if (c.pdbx_database_id_DOI) return true;
    return !!c.year && !/to be published|unpublished/i.test(c.journal_abbrev || "");
  }
  function norm(s) { return String(s || "").toLowerCase().replace(/[^a-z0-9]/g, ""); }
  /* Unpublished entries are shown only if listed in data-keep, by PDB ID or by a
     compound name that appears in the title or a ligand name. */
  function isKept(e, keep) {
    if (!keep.length) return false;
    var hay = [e.rcsb_id, e.struct && e.struct.title];
    (e.nonpolymer_entities || []).forEach(function (n) {
      var c = n.nonpolymer_comp && n.nonpolymer_comp.chem_comp;
      if (c) { hay.push(c.id); hay.push(c.name); }
    });
    var text = norm(hay.join(" "));
    return keep.some(function (k) { return k && text.indexOf(norm(k)) >= 0; });
  }
  function method(m) {
    if (!m) return "";
    if (/X-RAY/i.test(m)) return "X-ray";
    if (/ELECTRON MICROSCOPY/i.test(m)) return "Cryo-EM";
    if (/NMR/i.test(m)) return "NMR";
    return m.charAt(0) + m.slice(1).toLowerCase();
  }

  var QUERY = "{entries(entry_ids:IDS){rcsb_id struct{title} exptl{method} rcsb_entry_info{resolution_combined}" +
    " rcsb_accession_info{initial_release_date} rcsb_primary_citation{title journal_abbrev year pdbx_database_id_DOI}" +
    " polymer_entities{rcsb_polymer_entity{pdbx_description} rcsb_entity_source_organism{scientific_name}}" +
    " nonpolymer_entities{nonpolymer_comp{chem_comp{id name}}}}}";

  function card(e) {
    var id = e.rcsb_id;
    var res = e.rcsb_entry_info && e.rcsb_entry_info.resolution_combined && e.rcsb_entry_info.resolution_combined[0];
    var year = e.rcsb_accession_info && e.rcsb_accession_info.initial_release_date ? e.rcsb_accession_info.initial_release_date.slice(0, 4) : "";
    var meth = method(e.exptl && e.exptl[0] && e.exptl[0].method);
    var poly = (e.polymer_entities || []).map(function (p) { return p.rcsb_polymer_entity && p.rcsb_polymer_entity.pdbx_description; }).filter(Boolean);
    var orgs = [];
    (e.polymer_entities || []).forEach(function (p) {
      (p.rcsb_entity_source_organism || []).forEach(function (o) { if (o.scientific_name && orgs.indexOf(o.scientific_name) < 0) orgs.push(o.scientific_name); });
    });
    var ligs = [];
    (e.nonpolymer_entities || []).forEach(function (n) {
      var c = n.nonpolymer_comp && n.nonpolymer_comp.chem_comp;
      if (c && ADDITIVES.indexOf(c.id) < 0 && !ligs.some(function (x) { return x.id === c.id; })) ligs.push(c);
    });
    var meta = [meth, res ? res.toFixed(2) + " Å" : "", year].filter(Boolean).join(" · ");
    var a = el("article", { class: "pdb-card" });
    a.innerHTML =
      '<button type="button" class="pdb-thumb" data-pdb="' + id + '" aria-label="Open ' + id + ' in the 3D viewer">' +
      '<img loading="lazy" src="' + thumbs(id)[0] + '" data-srcs="' + thumbs(id).slice(1).join("|") + '" alt="Biological assembly of PDB ' + id + '" width="300" height="300"></button>' +
      '<div class="pdb-body">' +
      '<div class="pdb-id">' + id + "</div>" +
      '<h4 class="pdb-title">' + esc(sentence(e.struct && e.struct.title)) + "</h4>" +
      '<div class="pdb-meta">' + esc(meta) + "</div>" +
      (poly.length ? '<div class="pdb-meta">' + esc(sentence(poly.slice(0, 2).join(", "))) + (orgs.length ? " · <em>" + esc(orgs[0]) + "</em>" : "") + "</div>" : "") +
      (ligs.length ? '<div class="pdb-meta">Ligands: ' + ligs.slice(0, 4).map(function (l) { return '<abbr title="' + esc(sentence(l.name)) + '">' + esc(l.id) + "</abbr>"; }).join(", ") + (ligs.length > 4 ? " …" : "") + "</div>" : "") +
      '<div class="pdb-links"><button type="button" class="link-btn" data-pdb="' + id + '">3D view</button>' +
      '<a href="https://www.rcsb.org/structure/' + id + '" target="_blank" rel="noopener noreferrer">RCSB</a>' +
      '<a href="https://www.ebi.ac.uk/pdbe/entry/pdb/' + id.toLowerCase() + '" target="_blank" rel="noopener noreferrer">PDBe</a></div>' +
      "</div>";
    return a;
  }

  function render(root, entries, order, keep) {
    root.innerHTML = "";
    var groups = {};
    entries.forEach(function (e) {
      var pub = isPublished(e);
      if (!pub && !isKept(e, keep)) return; // unpublished and not whitelisted: hidden
      var c = pub ? e.rcsb_primary_citation : {};
      var key = pub ? c.title : "~unpublished";
      (groups[key] = groups[key] || { cit: c, items: [] }).items.push(e);
    });
    if (!Object.keys(groups).length) {
      root.innerHTML = '<p class="muted">No published structures to show yet.</p>';
      return;
    }
    Object.keys(groups).sort(function (a, b) {
      if (a === "~unpublished") return 1;
      if (b === "~unpublished") return -1;
      var ya = groups[a].cit.year || 0, yb = groups[b].cit.year || 0;
      return yb - ya;
    }).forEach(function (k) {
      var g = groups[k];
      var head = el("div", { class: "pdb-group" });
      if (k === "~unpublished") {
        head.innerHTML = '<h3 class="pdb-group-title">Released, publication in preparation</h3>' +
          '<p class="muted">' + g.items.length + " structure" + (g.items.length > 1 ? "s" : "") + "</p>";
      } else if (g.cit.title) {
        var doi = g.cit.pdbx_database_id_DOI;
        head.innerHTML = '<h3 class="pdb-group-title">' + (doi ? '<a href="https://doi.org/' + esc(doi) + '" target="_blank" rel="noopener noreferrer">' + esc(sentence(g.cit.title)) + "</a>" : esc(sentence(g.cit.title))) + "</h3>" +
          '<p class="muted">' + esc([g.cit.journal_abbrev, g.cit.year].filter(Boolean).join(" · ")) + " · " + g.items.length + " structure" + (g.items.length > 1 ? "s" : "") + "</p>";
      } else {
        head.innerHTML = '<h3 class="pdb-group-title">Other deposited structures</h3>';
      }
      root.appendChild(head);
      var grid = el("div", { class: "pdb-grid" });
      g.items.sort(function (a, b) { return order.indexOf(a.rcsb_id) - order.indexOf(b.rcsb_id); }).forEach(function (e) { grid.appendChild(card(e)); });
      root.appendChild(grid);
    });
  }

  // Without RCSB metadata the publication status is unknown, so show no cards
  // rather than risk listing unpublished entries.
  function fallback(root) {
    root.innerHTML = '<p class="muted">Structure details could not be loaded from the RCSB PDB right now. Please try again later.</p>';
  }

  /* ── Mol* viewer in a dialog ── */
  var molstarReady = null, viewer = null;
  function loadMolstar() {
    if (molstarReady) return molstarReady;
    molstarReady = new Promise(function (resolve, reject) {
      var css = el("link", { rel: "stylesheet", href: MOLSTAR + "molstar.css" });
      document.head.appendChild(css);
      var s = el("script", { src: MOLSTAR + "molstar.js" });
      s.onload = function () { resolve(window.molstar); };
      s.onerror = function () { molstarReady = null; reject(new Error("Mol* failed to load")); };
      document.head.appendChild(s);
    });
    return molstarReady;
  }
  function closeViewer() {
    if (viewer) { try { if (viewer.dispose) viewer.dispose(); else viewer.plugin.dispose(); } catch (e) { /* ignore */ } viewer = null; }
    var host = document.getElementById("mol-viewer");
    if (host) host.innerHTML = "";
  }
  function open3D(id) {
    var dlg = document.getElementById("mol-dialog");
    var host = document.getElementById("mol-viewer");
    var status = document.getElementById("mol-status");
    document.getElementById("mol-title").textContent = "PDB " + id;
    document.getElementById("mol-rcsb").href = "https://www.rcsb.org/3d-view/" + id;
    closeViewer();
    status.textContent = "Loading the Mol* viewer…";
    status.hidden = false;
    if (dlg.showModal) dlg.showModal(); else dlg.setAttribute("open", "");
    loadMolstar().then(function (molstar) {
      return molstar.Viewer.create(host, {
        layoutIsExpanded: false,
        layoutShowControls: false,
        layoutShowRemoteState: false,
        layoutShowSequence: true,
        layoutShowLog: false,
        layoutShowLeftPanel: false,
        viewportShowExpand: false,
        viewportShowSelectionMode: false,
        viewportShowAnimation: false,
        pdbProvider: "rcsb"
      });
    }).then(function (v) {
      viewer = v;
      status.textContent = "Loading " + id + "…";
      return v.loadPdb(id.toLowerCase());
    }).then(function () {
      // Mol* reports download failures in its own log rather than rejecting, so confirm a model loaded.
      var h = viewer && viewer.plugin && viewer.plugin.managers.structure.hierarchy.current;
      if (h && h.structures && h.structures.length === 0) throw new Error("no structure");
      status.hidden = true;
    }).catch(function () {
      status.innerHTML = 'The 3D viewer could not load here. <a href="https://www.rcsb.org/3d-view/' + id + '" target="_blank" rel="noopener noreferrer">Open ' + id + " on RCSB</a> instead.";
    });
  }

  document.addEventListener("DOMContentLoaded", function () {
    var root = document.getElementById("pdb-structures");
    if (!root) return;
    var ids = (root.getAttribute("data-ids") || "").split(/[\s,]+/).filter(Boolean).map(function (s) { return s.toUpperCase(); });
    if (!ids.length) return;

    var keep = (root.getAttribute("data-keep") || "").split(",").map(function (s) { return s.trim(); }).filter(Boolean);

    root.addEventListener("click", function (ev) {
      var b = ev.target.closest("[data-pdb]");
      if (b) open3D(b.getAttribute("data-pdb"));
    });
    // image errors don't bubble, so listen in the capture phase
    root.addEventListener("error", function (ev) {
      if (ev.target && ev.target.tagName === "IMG") nextThumb(ev.target);
    }, true);
    var dlg = document.getElementById("mol-dialog");
    if (dlg) {
      document.getElementById("mol-close").addEventListener("click", function () { dlg.close ? dlg.close() : dlg.removeAttribute("open"); });
      dlg.addEventListener("close", closeViewer);
    }

    var q = QUERY.replace("IDS", JSON.stringify(ids));
    fetch("https://data.rcsb.org/graphql?query=" + encodeURIComponent(q))
      .then(function (r) { return r.ok ? r.json() : Promise.reject(r.status); })
      .then(function (j) {
        var entries = j && j.data && j.data.entries ? j.data.entries.filter(Boolean) : [];
        if (!entries.length) throw new Error("empty");
        render(root, entries, ids, keep);
      })
      .catch(function () { fallback(root); });
  });
})();
