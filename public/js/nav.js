// Mobile menu toggle
document.addEventListener("DOMContentLoaded", function () {
  var btn = document.querySelector(".nav-toggle");
  var nav = document.getElementById("main-nav");
  if (!btn || !nav) return;
  btn.addEventListener("click", function () {
    var open = nav.classList.toggle("open");
    btn.setAttribute("aria-expanded", open ? "true" : "false");
  });
});

// Back-to-top button: appears after scrolling down, smooth scroll to the top
(function () {
  var b = document.querySelector(".to-top");
  if (!b) return;
  function upd() { b.classList.toggle("show", window.scrollY > 400); }
  window.addEventListener("scroll", upd, { passive: true }); upd();
  b.addEventListener("click", function () { window.scrollTo({ top: 0, behavior: "smooth" }); });
})();

// Google Maps loads only after a click (third-party content, see cookie policy)
(function () {
  document.querySelectorAll(".map-consent").forEach(function (box) {
    var b = box.querySelector(".btn-map");
    if (!b) return;
    b.addEventListener("click", function () {
      var f = document.createElement("iframe");
      f.src = box.dataset.src; f.title = "Map"; f.loading = "lazy";
      f.referrerPolicy = "no-referrer-when-downgrade"; f.allowFullscreen = true;
      box.innerHTML = ""; box.appendChild(f); box.classList.remove("map-consent");
    });
  });
})();
