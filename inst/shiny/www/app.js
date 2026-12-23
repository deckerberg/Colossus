(function () {
  // Table fields and list buttons report through data attributes
  function send(el, value) {
    Shiny.setInputValue(el.dataset.target, {
      row: el.dataset.row, field: el.dataset.field, k: el.dataset.k, value: value
    }, { priority: "event" });
  }

  document.addEventListener("change", function (e) {
    var el = e.target;
    if (!el.dataset || !el.dataset.field) return;
    send(el, el.type === "checkbox" ? el.checked : el.value);
  });

  document.addEventListener("click", function (e) {
    var el = e.target.closest("[data-pick], button[data-field], [data-copy]");
    if (!el) return;
    if (el.dataset.copy) {
      copy(document.getElementById(el.dataset.copy).innerText, el);
    } else if (el.dataset.pick) {
      Shiny.setInputValue(el.dataset.target, el.dataset.pick, { priority: "event" });
    } else {
      send(el, true);
    }
  });

  function copy(text, button) {
    function done() {
      button.textContent = "Copied";
      setTimeout(function () { button.textContent = "Copy"; }, 1500);
    }
    function fallback() {
      var area = document.createElement("textarea");
      area.value = text;
      button.parentNode.appendChild(area);
      area.select();
      document.execCommand("copy");
      area.remove();
      done();
    }
    if (navigator.clipboard) navigator.clipboard.writeText(text).then(done, fallback);
    else fallback();
  }

  // Keep the keyboard focus when the model table is redrawn
  var focus = null;
  function key(el) {
    return el && el.dataset && el.dataset.field
      ? '[data-row="' + el.dataset.row + '"][data-field="' + el.dataset.field + '"][data-k="' + el.dataset.k + '"]'
      : null;
  }
  $(document).on("shiny:value", function (e) {
    if (!/-table$/.test(e.name)) return;
    focus = key(document.activeElement);
    if (!focus) return;
    setTimeout(function () {
      var el = document.querySelector(focus);
      if (el) el.focus();
    }, 0);
  });

  $(document).on("shiny:connected", function () {
    Shiny.addCustomMessageHandler("closed", function (message) {
      document.body.innerHTML = '<div class="empty"><h2>Colossus has closed</h2><p>You can close this window.</p></div>';
    });
  });
})();
