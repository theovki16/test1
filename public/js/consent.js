/* ATLab cookie consent banner.
   The site itself sets no cookies. The only third-party content is the Google Maps map on the Contact page.
   - "Accept": external content (Google Maps) loads automatically.
   - "Deny" or the X: nothing third-party is loaded; the map can still be opened once with its own button.
   The choice is stored in the browser (localStorage, technical storage exempt from consent) for 6 months,
   as recommended by the Italian Garante (cookie guidelines, 10 June 2021), and can be changed from the footer. */
(function () {
  var KEY = "atlab-consent", MAX_AGE = 1000 * 60 * 60 * 24 * 182;
  var policy = document.documentElement.getAttribute("data-cookie-policy") || "cookie-policy/";
  var privacy = document.documentElement.getAttribute("data-privacy") || "privacy/";

  function load() {
    try { var c = JSON.parse(localStorage.getItem(KEY)); if (c && Date.now() - c.ts < MAX_AGE) return c; } catch (e) {}
    return null;
  }
  function save(external) {
    var c = { external: !!external, ts: Date.now() };
    try { localStorage.setItem(KEY, JSON.stringify(c)); } catch (e) {}
    apply(c);
  }
  function loadMaps() {
    document.querySelectorAll(".map-consent[data-src]").forEach(function (box) {
      var f = document.createElement("iframe");
      f.src = box.getAttribute("data-src"); f.title = "Map"; f.loading = "lazy";
      f.referrerPolicy = "no-referrer-when-downgrade"; f.allowFullscreen = true;
      box.innerHTML = ""; box.appendChild(f); box.classList.remove("map-consent");
    });
  }
  function apply(c) { if (c && c.external) loadMaps(); }

  var el;
  function build() {
    el = document.createElement("div");
    el.className = "cc-wrap"; el.hidden = true;
    el.innerHTML =
      '<div class="cc" role="dialog" aria-modal="false" aria-labelledby="cc-title">' +
        '<button type="button" class="cc-x" aria-label="Close and deny">&times;</button>' +
        '<h2 id="cc-title">Manage cookie consent</h2>' +
        '<p class="cc-text">This website does not use cookies for tracking or advertising. Some pages show content from third parties, ' +
        'such as the Google Maps map on the Contact page, which may set cookies and receive data such as your IP address. ' +
        'You can accept this content now, deny it, or choose in the preferences. Denying does not affect the rest of the website.</p>' +
        '<div class="cc-prefs" hidden>' +
          '<label class="cc-cat"><input type="checkbox" checked disabled><span><strong>Technical (always active)</strong>' +
          'Stores only your choice on this banner, in your browser. No cookies are set by this website.</span></label>' +
          '<label class="cc-cat"><input type="checkbox" class="cc-ext"><span><strong>External content</strong>' +
          'Google Maps on the Contact page. When active, Google may set cookies and process your data under its own privacy policy.</span></label>' +
        '</div>' +
        '<div class="cc-btns">' +
          '<button type="button" class="cc-btn cc-accept">Accept</button>' +
          '<button type="button" class="cc-btn cc-deny">Deny</button>' +
          '<button type="button" class="cc-btn cc-more">View preferences</button>' +
          '<button type="button" class="cc-btn cc-save" hidden>Save preferences</button>' +
        '</div>' +
        '<p class="cc-links"><a href="' + policy + '">Cookie Policy</a><a href="' + privacy + '">Privacy Policy</a></p>' +
      '</div>';
    document.body.appendChild(el);
    var q = function (s) { return el.querySelector(s); };
    q(".cc-accept").onclick = function () { save(true); close(); };
    q(".cc-deny").onclick = function () { save(false); close(); };
    q(".cc-x").onclick = function () { save(false); close(); };
    q(".cc-more").onclick = function () { q(".cc-prefs").hidden = false; q(".cc-more").hidden = true; q(".cc-save").hidden = false; };
    q(".cc-save").onclick = function () { save(q(".cc-ext").checked); close(); };
    el.querySelectorAll(".cc-links a").forEach(function (a) { a.addEventListener("click", close); });
  }
  function open(prefs) {
    if (!el) build();
    var c = load();
    el.querySelector(".cc-ext").checked = !!(c && c.external);
    el.querySelector(".cc-prefs").hidden = !prefs;
    el.querySelector(".cc-more").hidden = !!prefs;
    el.querySelector(".cc-save").hidden = !prefs;
    el.hidden = false;
  }
  function close() { if (el) el.hidden = true; }

  function init() {
    var c = load();
    if (c) apply(c); else open(false);
    document.querySelectorAll("[data-cookie-settings]").forEach(function (b) {
      b.addEventListener("click", function (e) { e.preventDefault(); open(true); });
    });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
})();
