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
