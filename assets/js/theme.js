/* Theme handling shared by sub-pages. Uses the same localStorage key as
   index.html so the chosen theme follows the visitor across the site.
   Load in <head> (not deferred) so the theme is applied before paint. */
(function () {
  var saved = null;
  try { saved = localStorage.getItem("theme"); } catch (e) { /* storage blocked */ }
  var prefersDark = window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches;
  var theme = saved || (prefersDark ? "dark" : "light");
  document.documentElement.setAttribute("data-theme", theme);

  function label(btn) {
    var dark = document.documentElement.getAttribute("data-theme") === "dark";
    btn.textContent = dark ? "☀️" : "🌙";
    btn.setAttribute("aria-label", dark ? "Switch to light mode" : "Switch to dark mode");
  }

  window.toggleTheme = function () {
    var dark = document.documentElement.getAttribute("data-theme") === "dark";
    var next = dark ? "light" : "dark";
    document.documentElement.setAttribute("data-theme", next);
    try { localStorage.setItem("theme", next); } catch (e) { /* ignore */ }
    document.querySelectorAll(".theme-btn").forEach(label);
    document.dispatchEvent(new CustomEvent("bf-theme"));
  };

  document.addEventListener("DOMContentLoaded", function () {
    document.querySelectorAll(".theme-btn").forEach(function (b) {
      label(b);
      b.addEventListener("click", window.toggleTheme);
    });
  });
})();
