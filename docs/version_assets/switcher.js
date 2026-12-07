// Preserve a fragment only when the destination actually contains it.
"use strict";
document.querySelectorAll("[data-version-anchors]").forEach(function (link) {
  link.addEventListener("click", function () {
    const target = new URL(link.href);
    target.search = location.search;
    let fragment;
    try { fragment = decodeURIComponent(location.hash.slice(1)); }
    catch (_) { fragment = ""; }
    const anchors = JSON.parse(link.dataset.versionAnchors);
    target.hash = anchors.includes(fragment) ? location.hash : "";
    link.href = target.href;
  });
});
