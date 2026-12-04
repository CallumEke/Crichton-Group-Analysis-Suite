$(document).on('dragover', '.shiny-input-container .input-group', function(e) {
  e.preventDefault(); $(this).addClass('drag-over');
});
$(document).on('dragleave drop', '.shiny-input-container .input-group', function(e) {
  $(this).removeClass('drag-over');
});

// Copy-to-clipboard for cg_copy_button(): the text travels on the button, so
// the write happens inside the click, which browsers require.
window.cgCopy = function (btn) {
  var text = btn.getAttribute('data-copy') || '';
  var done = function () { var t = btn.textContent; btn.textContent = 'Copied'; setTimeout(function () { btn.textContent = t; }, 1200); };
  var fallback = function () {
    var ta = document.createElement('textarea'); ta.value = text; ta.style.position = 'fixed'; ta.style.opacity = '0';
    document.body.appendChild(ta); ta.select();
    try { document.execCommand('copy'); done(); } catch (e) {} document.body.removeChild(ta);
  };
  if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(text).then(done, fallback);
  else fallback();
};

// Shiny doesn't notice a <details> opening, so outputs inside a settings group
// that starts closed would stay empty. Tell it.
document.addEventListener('toggle', function (e) {
  if (e.target.tagName === 'DETAILS' && window.jQuery) $(e.target).trigger(e.target.open ? 'shown' : 'hidden');
}, true);

// Bootstrap leaves a navbar menu open when one of its tools is opened from
// somewhere else (the start page), covering the tool's toolbar. Close it.
$(document).on('shown.bs.tab', function (e) {
  var m = $(e.target).closest('.navbar .dropdown-menu');
  if (m.length) setTimeout(function () { m.removeClass('show').siblings('.dropdown-toggle').removeClass('show').attr('aria-expanded', 'false'); }, 0);
});
