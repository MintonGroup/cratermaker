/**
 * Platform-aware desktop installer selector for the Cratermaker documentation landing page.
 *
 * - Detects visitor OS and CPU architecture (`navigator.userAgentData` + `navigator.userAgent`).
 * - Configures the primary split download button and the `▾` alternate-platform dropdown menu.
 * - Optionally enriches version badges from `release-manifest.json` when reachable, while keeping
 *   deterministic `/releases/latest/download/<filename>` links active immediately offline or before fetch.
 */
(function () {
  "use strict";

  var REPO_LATEST_BASE =
    "https://github.com/MintonGroup/cratermaker/releases/latest/download/";
  var MANIFEST_URL = REPO_LATEST_BASE + "release-manifest.json";

  var PLATFORMS = [
    {
      key: "macos-aarch64",
      buttonLabel: "Download for macOS (Apple Silicon)",
      menuLabel: "macOS 14+ — Apple Silicon (arm64)",
      badge: ".pkg",
      filename: "Cratermaker-macos-arm64.pkg",
    },
    {
      key: "windows-x86_64",
      buttonLabel: "Download for Windows (64-bit)",
      menuLabel: "Windows 10 / 11 — 64-bit (x86_64)",
      badge: ".msi",
      filename: "Cratermaker-windows-x64.msi",
    },
    {
      key: "linux-deb-x86_64",
      buttonLabel: "Download for Ubuntu / Debian (x86_64)",
      menuLabel: "Ubuntu 22.04+ / Debian 12+ (amd64)",
      badge: ".deb",
      filename: "cratermaker_amd64.deb",
    },
    {
      key: "linux-deb-aarch64",
      buttonLabel: "Download for Ubuntu / Debian (ARM64)",
      menuLabel: "Ubuntu 22.04+ / Debian 12+ (arm64)",
      badge: ".deb",
      filename: "cratermaker_arm64.deb",
    },
    {
      key: "linux-rpm-x86_64",
      buttonLabel: "Download for RHEL / Rocky / Fedora (x86_64)",
      menuLabel: "RHEL / Rocky 9+ / Fedora (x86_64)",
      badge: ".rpm",
      filename: "cratermaker.x86_64.rpm",
    },
    {
      key: "linux-rpm-aarch64",
      buttonLabel: "Download for RHEL / Rocky / Fedora (ARM64)",
      menuLabel: "RHEL / Rocky 9+ / Fedora (aarch64)",
      badge: ".rpm",
      filename: "cratermaker.aarch64.rpm",
    },
  ];

  function findPlatform(key) {
    for (var i = 0; i < PLATFORMS.length; i++) {
      if (PLATFORMS[i].key === key) {
        return PLATFORMS[i];
      }
    }
    return null;
  }

  function detectFromUserAgent(ua, platformHint, archHint) {
    var s = (ua || "") + " " + (platformHint || "");
    var arch = (archHint || "").toLowerCase();
    var isArm =
      arch.indexOf("arm") !== -1 ||
      arch.indexOf("aarch64") !== -1 ||
      /aarch64|arm64/i.test(s);

    if (/Win/i.test(s)) {
      return "windows-x86_64";
    }
    if (/Mac|Darwin/i.test(s) && !/iPhone|iPad|iPod/i.test(s)) {
      if (arch === "x86" || arch === "x86_64") {
        // Intel Mac: no x86_64 macOS installer built; route primary CTA to explicit downloads page
        return "macos-intel-unsupported";
      }
      return "macos-aarch64";
    }
    if (/Linux|X11|Wayland/i.test(s) && !/Android/i.test(s)) {
      var prefersRpm = /Fedora|Red Hat|RHEL|Rocky|AlmaLinux|CentOS|openSUSE/i.test(
        ua || ""
      );
      if (prefersRpm) {
        return isArm ? "linux-rpm-aarch64" : "linux-rpm-x86_64";
      }
      return isArm ? "linux-deb-aarch64" : "linux-deb-x86_64";
    }
    return null;
  }

  function initLandingDownloader() {
    var hero = document.getElementById("cm-download-hero");
    if (!hero) {
      return;
    }

    var primaryBtn = document.getElementById("cm-download-primary");
    var primaryLabel = document.getElementById("cm-download-primary-label");
    var primarySub = document.getElementById("cm-download-primary-sub");
    var toggleBtn = document.getElementById("cm-download-menu-toggle");
    var menu = document.getElementById("cm-download-menu");
    var versionBadge = document.getElementById("cm-download-version");
    var fallbackHref = primaryBtn ? primaryBtn.getAttribute("data-downloads-page") || "download.html" : "download.html";

    var assetUrls = {};
    for (var i = 0; i < PLATFORMS.length; i++) {
      assetUrls[PLATFORMS[i].key] = REPO_LATEST_BASE + PLATFORMS[i].filename;
    }

    function populateMenu(activeKey) {
      if (!menu) {
        return;
      }
      var listEl = menu.querySelector(".cm-download-menu-items");
      if (!listEl) {
        return;
      }
      listEl.innerHTML = "";
      for (var j = 0; j < PLATFORMS.length; j++) {
        var item = PLATFORMS[j];
        var a = document.createElement("a");
        a.className =
          "cm-download-menu-item" + (item.key === activeKey ? " is-active" : "");
        a.href = assetUrls[item.key];
        a.setAttribute("role", "menuitem");

        var leftSpan = document.createElement("span");
        leftSpan.className = "cm-download-menu-label";
        leftSpan.textContent = item.menuLabel;

        var badgeSpan = document.createElement("span");
        badgeSpan.className = "cm-download-menu-badge";
        badgeSpan.textContent = item.badge;

        a.appendChild(leftSpan);
        a.appendChild(badgeSpan);
        listEl.appendChild(a);
      }
    }

    function applyPlatformSelection(detectedKey) {
      if (!primaryBtn || !primaryLabel) {
        return;
      }
      if (detectedKey === "macos-intel-unsupported") {
        primaryBtn.href = fallbackHref;
        primaryLabel.textContent = "Download Cratermaker Desktop";
        if (primarySub) {
          primarySub.textContent = "macOS Apple Silicon, Windows x64 & Linux packages";
        }
        populateMenu(null);
        return;
      }
      var plat = detectedKey ? findPlatform(detectedKey) : null;
      if (plat) {
        primaryBtn.href = assetUrls[plat.key];
        primaryLabel.textContent = plat.buttonLabel;
        if (primarySub) {
          primarySub.textContent = plat.filename;
        }
        populateMenu(plat.key);
      } else {
        primaryBtn.href = fallbackHref;
        primaryLabel.textContent = "Download Cratermaker Desktop";
        if (primarySub) {
          primarySub.textContent = "Select macOS, Windows, Ubuntu/Debian, or RHEL/Fedora";
        }
        populateMenu(null);
      }
    }

    var currentKey = detectFromUserAgent(
      navigator.userAgent,
      navigator.platform || "",
      ""
    );
    applyPlatformSelection(currentKey);

    // Refine CPU architecture via User-Agent Client Hints when supported (Chromium / Edge / Opera)
    if (
      navigator.userAgentData &&
      typeof navigator.userAgentData.getHighEntropyValues === "function"
    ) {
      navigator.userAgentData
        .getHighEntropyValues(["architecture", "platform"])
        .then(function (hints) {
          var refined = detectFromUserAgent(
            navigator.userAgent,
            hints.platform || navigator.platform || "",
            hints.architecture || ""
          );
          if (refined && refined !== currentKey) {
            currentKey = refined;
            applyPlatformSelection(currentKey);
          }
        })
        .catch(function () {
          // Ignore denied client-hints permission
        });
    }

    // Wire split-button dropdown toggle
    function closeMenu() {
      if (menu && toggleBtn) {
        menu.hidden = true;
        toggleBtn.setAttribute("aria-expanded", "false");
      }
    }

    if (toggleBtn && menu) {
      toggleBtn.addEventListener("click", function (ev) {
        ev.preventDefault();
        ev.stopPropagation();
        var willOpen = menu.hidden;
        menu.hidden = !willOpen;
        toggleBtn.setAttribute("aria-expanded", willOpen ? "true" : "false");
      });

      document.addEventListener("click", function (ev) {
        if (!hero.contains(ev.target)) {
          closeMenu();
        }
      });

      document.addEventListener("keydown", function (ev) {
        if (ev.key === "Escape") {
          closeMenu();
        }
      });
    }

    // Optionally enrich version label & exact URLs from `release-manifest.json`
    if (typeof window.fetch === "function") {
      window
        .fetch(MANIFEST_URL, { method: "GET", mode: "cors", credentials: "omit" })
        .then(function (resp) {
          if (!resp.ok) {
            return null;
          }
          return resp.json();
        })
        .then(function (manifest) {
          if (!manifest || typeof manifest !== "object") {
            return;
          }
          if (manifest.version && versionBadge) {
            versionBadge.textContent = "Latest release: v" + manifest.version;
            versionBadge.hidden = false;
          }
          if (manifest.assets && typeof manifest.assets === "object") {
            for (var k = 0; k < PLATFORMS.length; k++) {
              var pk = PLATFORMS[k].key;
              if (manifest.assets[pk] && manifest.assets[pk].url) {
                assetUrls[pk] = manifest.assets[pk].url;
              }
            }
            applyPlatformSelection(currentKey);
          }
        })
        .catch(function () {
          // Keep static `/releases/latest/download/<filename>` links when offline or blocked by CORS
        });
    }
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initLandingDownloader);
  } else {
    initLandingDownloader();
  }
})();
